"""Small cell suppression of condition and pair counts written to engine metadata (engine_meta.json, scenario_meta.json).

Round 3g: polygon AOIs release only the allowlisted files tools/release_polygon.py builds (no engine metadata at all),
checked by tools/release_check.py. The suppression below is kept (harmless there) and governs attribute AOI releases.

A count of 1 to min_n - 1 conditions or pairs in a released breakdown (per FVS variant, per owner regime, per half and
class) is written as "<min_n" before the file is written, so tools/release_check.py, which blocks such counts in a
variants or counts_* block, releases the gate output instead of holding it on every rerun.

Every released total is a linear equation in the cells it sums (a scope). suppress_table takes the cells and the
scopes whose totals are released and suppresses until no hidden cell is determined by the released numbers (the
visible cells and the released totals in any linear combination; a rank test, so a hidden cell is protected not only
from the single unknown of one equation but from every combination of equations). Each step looks at the released
scopes that hold an exposed cell; for each it tries hiding its smallest visible nonzero cell (written as "suppressed")
or, with none left, writing its total as "suppressed", and takes the action that leaves the fewest exposed cells
(scopes with fewer hidden cells first on ties). A total of 1 to min_n - 1 is written as "<min_n" and is not an
equation. suppress_counts is the per-breakdown form: the total of each group (the cells sharing a prefix before ':') and
of the whole breakdown is taken as released.
"""
import numpy as np

RULE = ("counts of 1 to {0} conditions or pairs per cell are written as '<{1}'; further cells and totals are written as "
        "'suppressed' until no hidden cell can be solved from the released cells and totals")


def by_prefix(k):
    """group key of 'ST:variant' or 'half:class' cells"""
    return str(k).split(":")[0]


def fmt(n, min_n=30):
    """one count for a message: '<min_n' when it is 1 to min_n - 1"""
    n = int(n)
    return f"<{min_n}" if 0 < n < min_n else str(n)


def determined(hidden, equations):
    """hidden cells fixed by the equations (each a set of cells whose sum is known once the visible cells are
    subtracted): cell k is determined when its unit vector lies in the row space of the equations over the hidden cells"""
    hidden = sorted(hidden)
    if not hidden or not equations:
        return []
    ix = {k: i for i, k in enumerate(hidden)}
    A = np.array([[1.0 if k in e else 0.0 for k in hidden] for e in equations])
    r = np.linalg.matrix_rank(A)
    out = []
    for k in hidden:
        e = np.zeros((1, len(hidden))); e[0, ix[k]] = 1.0
        if np.linalg.matrix_rank(np.vstack([A, e])) == r:
            out.append(k)
    return out


def suppress_table(counts, min_n=30, scopes=None):
    """counts {cell: n}; scopes {name: [cells]} whose totals are released. Returns (cells, totals): each cell its count,
    '<min_n' or 'suppressed'; each total its sum, '<min_n' or 'suppressed'. Zero counts stay."""
    c = {str(k): int(v) for k, v in counts.items()}
    sc = {str(n): [str(k) for k in ks] for n, ks in (scopes or {}).items()}
    tot = {n: sum(c[k] for k in ks) for n, ks in sc.items()}
    small = {k for k, v in c.items() if 0 < v < min_n}
    hidden = set(small); tsup = set()

    def live(ts):                                # released totals that are equations
        return [n for n in sc if n not in ts and not 0 < tot[n] < min_n]

    def exposed(hd, ts):
        return determined(hd, [set(sc[n]) & hd for n in live(ts)])
    det = exposed(hidden, tsup)
    while det:
        # one action per released scope that holds an exposed cell (scopes with fewer hidden cells first): hide its
        # smallest visible nonzero cell, or, with none left, suppress its total; the action that leaves the fewest
        # exposed cells is taken (ties: the first)
        best = None
        for _, _, m in sorted((sum(1 for x in sc[m] if x in hidden), len(sc[m]), m) for m in live(tsup) if set(sc[m]) & set(det)):
            vis = sorted((c[x], x) for x in sc[m] if x not in hidden and c[x] > 0)
            hd, ts = (hidden | {vis[0][1]}, tsup) if vis else (hidden, tsup | {m})
            d = exposed(hd, ts)
            if best is None or len(d) < len(best[2]):
                best = (hd, ts, d)
        hidden, tsup, det = best
    cells = {k: (f"<{min_n}" if k in small else "suppressed" if k in hidden else v) for k, v in c.items()}
    totals = {n: (f"<{min_n}" if 0 < tot[n] < min_n else "suppressed" if n in tsup else tot[n]) for n in sc}
    return cells, totals


def group_scopes(keys, group=None):
    """the whole breakdown ('all') and, with group, each group ('group:<g>')"""
    keys = [str(k) for k in keys]
    sc = {"all": keys}
    if group:
        for k in keys:
            sc.setdefault(f"group:{group(k)}", []).append(k)
    return sc


def suppress_counts(counts, min_n=30, group=None):
    """{cell: count} -> {cell: count, '<min_n' or 'suppressed'}; the group and breakdown totals are taken as released"""
    return suppress_table(counts, min_n, group_scopes(counts, group))[0]


def gate_release(vc, bins, min_n=30, polygon=False):
    """released per-variant cells and totals of an FVS gate run. vc {'ST:variant': conditions}; bins the variants with
    a binary. Totals: 'all' (stands_<arm>.frame without sampling), 'group:ST', 'binary' (runs = arms x binary,
    stands_<arm>.run_ok and n_units when no run fails) and 'no_binary' (the skipped-variant count). For a polygon AOI the
    binary and no_binary totals are two more scopes of the suppression; for an attribute AOI (public attribute counts)
    they are written as before (no_binary through fmt, binary as is)."""
    vc = {str(k): int(v) for k, v in vc.items()}
    nb = sorted(k for k in vc if k.split(":", 1)[1] in bins)
    sc = group_scopes(vc, by_prefix)
    if polygon:
        sc["binary"] = nb; sc["no_binary"] = sorted(set(vc) - set(nb))
    cells, tot = suppress_table(vc, min_n, sc)
    if not polygon:
        tot["binary"] = sum(vc[k] for k in nb)
        s = sum(v for k, v in vc.items() if k not in nb)
        tot["no_binary"] = f"<{min_n}" if 0 < s < min_n else s
    return cells, tot


def released_or(total, value):
    """value when the scope total is released as a number, else the total's text ('<min_n' or 'suppressed')"""
    return value if isinstance(total, int) else total


def small(n, min_n=30):
    """a count as a JSON value: the integer, or '<min_n' when it is 1 to min_n - 1"""
    n = int(n)
    return f"<{min_n}" if 0 < n < min_n else n
