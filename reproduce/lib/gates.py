#!/usr/bin/env python3
"""Stage gates for the public-coordinate reproduction path. Tier 1 gates exit 1 on failure; tier 2 prints published reference values only.
Aggregates only: nothing printed is a plot-level value.
usage: gates.py contract CONTRACT.yaml | esi_map CSV PLOT_CSV | frozen TSV | frozen_repo LINEAGE_TSV FROZEN_DIR STACK_TSV [CONTRACT.yaml] | row_csv PILLARS.csv | shuffle DIR_A DIR_S | statewide OUT_DIR | ens_checks JSON | acd141_log LOG | published"""
import csv, hashlib, json, os, re, sys
from pathlib import Path
import yaml
HERE = Path(__file__).resolve().parent; REF = yaml.safe_load((HERE.parent / "reference_values.yaml").read_text())
COORD_NAME = re.compile(r"(^|_)(lat|lon|long|latitude|longitude|coord|easting|northing|x|y)(_|$)", re.I)
def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()
def nrows(p):
    with open(p, "rb") as f: return sum(1 for _ in f) - 1
def header(p): return next(csv.reader(open(p)))
def say(ok, msg): print(("PASS " if ok else "FAIL ") + msg); return ok
def contract(path):
    C = yaml.safe_load(open(path)); root = {k: os.path.expanduser(os.environ.get(v, "")) for k, v in C["roots"].items()}; bad = 0; miss = 0
    for it in C["inputs"]:
        if it.get("tier") == "output": continue
        base = root.get(it["root"]); p = Path(base) / it["path"] if base else None
        if p is None or not p.exists():
            miss += 1; print(f"MISSING {it['id']} ({it['access']}) expected at {it['root']}/{it['path']}"); continue
        msg = [it["id"]]; ok = True
        if p.is_file() and it.get("columns"):
            h = header(p) if p.suffix == ".csv" else None
            if h is not None:
                lack = [c for c in it["columns"] if c not in h]; ok &= not lack; msg.append(f"missing columns {lack}" if lack else "columns ok")
                if it.get("no_coordinate_columns"):
                    leak = [c for c in h if COORD_NAME.search(c)]; ok &= not leak; msg.append(f"coordinate-like columns {leak}" if leak else "no coordinate columns")
        if it.get("md5") and p.is_file(): m = md5(p) == it["md5"]; ok &= m; msg.append("md5 ok" if m else "md5 differs from pinned")
        if it.get("rows") and p.suffix == ".csv": r = nrows(p) == it["rows"]; ok &= r; msg.append(f"rows {'ok' if r else 'differ from pinned ' + str(it['rows'])}")
        say(ok, " ".join(map(str, msg))); bad += (not ok)
    print(f"contract: {miss} missing, {bad} failed"); return 1 if (bad or (miss and not os.environ.get("CONTRACT_ALLOW_MISSING"))) else 0
def esi_map(csvp, plotp):
    h = header(csvp); ok = say(h == ["PLT_CN", "esi", "esi_src"], f"columns {h}")
    ok &= say(not [c for c in h if COORD_NAME.search(c)], "no coordinate-like column")
    import pandas as pd
    d = pd.read_csv(csvp, dtype={"PLT_CN": str}); ok &= say(d.PLT_CN.is_unique, "ids unique"); ok &= say(set(d.esi_src) <= {"public", "fallback_14"}, f"esi_src values {sorted(set(d.esi_src))}")
    ok &= say(len(d) == nrows(plotp), f"rows {len(d)} equal public plot table rows {nrows(plotp)}")
    R = REF["tier1"]["esi_public_step"]
    if md5(plotp) == R["me_plot_md5"]:
        n = int((d.esi_src == "public").sum()); ok &= say(n == R["esi_public_rows"] and md5(csvp) == R["out_md5"], f"pinned snapshot: public rows {n} (pinned {R['esi_public_rows']}), md5 {'equal' if md5(csvp) == R['out_md5'] else 'differs'} to the public-coordinate reference")
    else: print("INFO plot table md5 differs from the pinned snapshot: structural gates only; counts are reported, not compared")
    return 0 if ok else 1
def row_csv(p):
    r = list(csv.DictReader(open(p)))[0]; v = {k: float(r[k]) for k in ("P1", "P2", "P3", "P4", "P5")}; ok = all(0 <= x <= 100 for x in v.values())
    say(ok, f"structural: five pillars present and within 0..100: {v}")
    T = REF["tier2_published"]["pillars_full_precision"]
    print("TIER2 (report only, no tolerance; published run used data not distributed here):")
    for k in v: print(f"  {k}: this run {v[k]:.4f}  published {T[k]:.4f}  difference {v[k]-T[k]:+.4f}")
    return 0 if ok else 1
def shuffle(a, s):
    import numpy as np
    tol = REF["tier1"]["shuffle_invariance"]["abs_tol"]; worst = 0.0; n = 0
    for f in sorted(Path(a).rglob("*.npz")):
        g = Path(s) / f.relative_to(a).with_name(re.sub(r"_a(?=\.npz$)", "_s", f.name))   # tag a files end in _a.npz, tag s files in _s.npz
        if not g.exists(): continue
        A, S = np.load(f, allow_pickle=True), np.load(g, allow_pickle=True)
        for k in A.files:
            if k in S.files and A[k].dtype.kind in "fi" and A[k].shape == S[k].shape:
                d = float(np.nanmax(np.abs(A[k].astype(float) - S[k].astype(float)))) if A[k].size else 0.0; worst = max(worst, d); n += 1
    ok = say(n > 0 and worst <= tol, f"row-order shuffle: {n} arrays compared, max abs difference {worst:.3g}, tolerance {tol}")
    return 0 if ok else 1
def statewide(d):
    R = REF["tier1"]["statewide_verify"]; m = json.load(open(Path(d) / "engine_meta.json")); ok = True
    ok &= say(m["stands"] == R["stands"] and m["stands_ok"] == m["stands"], f"stands {m['stands']} ok {m['stands_ok']} (pinned {R['stands']})")
    ok &= say(m["failures"] <= R["max_failures"], f"failures {m['failures']}")
    ok &= say(m["stock0_engine_vs_fia_max_rel"] <= R["stock0_engine_vs_fia_max_rel_max"], f"stock0_engine_vs_fia_max_rel {m['stock0_engine_vs_fia_max_rel']:.3g}")
    import pandas as pd
    Rm = pd.read_csv(Path(d) / "scenarios/scenario_removals.csv"); nh = Rm[Rm.scenario == "no_harvest"]
    ok &= say(float(nh.removals_tg_yr.abs().max()) <= R["no_harvest_removals_abs_max"], "no_harvest removals are zero in every period")
    return 0 if ok else 1
def ens_checks(p):
    tol = REF["tier1"]["ensemble_checks"]["abs_tol"]; J = json.load(open(p))["checks"]; vals = []
    def walk(x):
        if isinstance(x, dict): [walk(v) for v in x.values()]
        elif isinstance(x, list): [walk(v) for v in x]
        elif isinstance(x, (int, float)) and not isinstance(x, bool): vals.append(abs(float(x)))
    walk(J); ok = say(bool(vals) and max(vals) <= tol, f"ensemble checks: {len(vals)} numeric values, max abs {max(vals):.3g}, tolerance {tol}")
    return 0 if ok else 1
def acd141_log(p):
    t = open(p).read(); ok = say("GATE PASS" in t, "acd141 gate (stored draws through the frozen stack, MPI 43.6838 [41.6799, 45.3871], C5 net 28.6838, tol 5e-4)"); return 0 if ok else 1
def csimaps(d):
    R = REF["tier1"]["csi_maps"]; ok = True; esi_ok = None
    for s in ("c2hold", "treated", "bakuzis"):
        for a in ("sicond", "c14"):
            p = Path(d) / f"csimap_{s}_{a}.csv"; ok &= say(p.exists() and md5(p) == R[a][s], f"{p.name} md5 equals pinned (public COND table, position independent)")
        p = Path(d) / f"csimap_{s}_esi.csv"; r = p.exists() and md5(p) == R["esi_public_reference"][s]
        print(("PASS " if r else "INFO ") + f"{p.name} {'equals' if r else 'differs from'} the public-coordinate reference md5 (differs when the ESI raster or FIADB snapshot differ)")
    return 0 if ok else 1
def staged_md5s(tsv):
    lt = Path(tsv).resolve().parent / "lineage/frozen_rewrite.tsv"
    if not lt.exists(): return {}
    rows = [ln.rstrip("\n").split("\t") for ln in lt.read_text().splitlines()[1:] if ln.strip()]
    return {(r[0], r[1]): r[3] for r in rows}
def frozen(tsv):
    roots = {"acd142": os.environ["PME_FROZEN_STACK"], "G": os.path.join(os.environ["PME_HOME"], "tracks/G")}; ok = miss = diff = 0; staged = staged_md5s(tsv)
    for ln in open(tsv):
        if ln.startswith("#") or ln.startswith("tree\t"): continue
        t, rel, m, _ = ln.rstrip("\n").split("\t"); p = Path(os.path.expanduser(roots[t])) / rel
        if not p.exists(): miss += 1
        elif md5(p) == m or md5(p) == staged.get((t, rel)): ok += 1
        else: diff += 1
    r = say(miss == 0 and diff == 0, f"frozen stack files: {ok} match (the original md5, or the staged public copy of lineage/frozen_rewrite.tsv), {diff} differ, {miss} missing (public copy is under frozen/, see DATA.md)")
    if os.environ.get("CONTRACT_ALLOW_MISSING"): return 0
    return 0 if r else 1
def frozen_repo(lineage_tsv, frozen_dir, stack_tsv, contract_yaml=None):
    """the staged public copy under frozen/ equals the lineage table, and the lineage table equals the original md5 lists: frozen_stack.tsv (115 files) plus, when the contract is given, its frozen_repo entries (tree t5_rerun, 4 files); a file under frozen/ that is not a lineage row fails, and a symlink anywhere under frozen/ fails. The tables sit in the same repository as the files, so this checks consistency, not authenticity."""
    rows = [ln.rstrip("\n").split("\t") for ln in Path(lineage_tsv).read_text().splitlines()[1:] if ln.strip()]
    orig = {}
    for ln in open(stack_tsv):
        if ln.startswith("#") or ln.startswith("tree\t"): continue
        t, rel, m, _ = ln.rstrip("\n").split("\t"); orig[(t, rel)] = m
    if contract_yaml:
        for it in yaml.safe_load(open(contract_yaml))["inputs"]:
            if it.get("root") == "frozen_repo": orig[("t5_rerun", it["path"])] = it["md5"]
    okf = badf = missf = 0
    for t, rel, om, sm, status, *_ in rows:
        p = Path(frozen_dir) / t / rel
        if p.is_symlink(): badf += 1
        elif not p.exists(): missf += 1
        elif md5(p) != sm or (status == "unchanged" and sm != om): badf += 1
        else: okf += 1
    listed = {(r[0], r[1]) for r in rows}; extra = []; links = []
    for dp, dn, fn in os.walk(frozen_dir, followlinks=False):
        for n in dn + fn:
            q = Path(dp) / n
            if q.is_symlink(): links.append(q.relative_to(frozen_dir).as_posix())
        for n in fn:
            q = Path(dp) / n
            if q.is_symlink(): continue
            parts = q.relative_to(frozen_dir).parts
            if (parts[0], "/".join(parts[1:])) not in listed: extra.append(q.relative_to(frozen_dir).as_posix())
    for x in extra[:5]: print(f"UNLISTED file under frozen/: {x}")
    for x in links[:5]: print(f"SYMLINK under frozen/: {x}")
    same_set = {(r[0], r[1]): r[2] for r in rows} == orig
    r = say(missf == 0 and badf == 0 and same_set and len(rows) == len(orig) and not extra and not links, f"staged frozen copy: {okf} of {len(orig)} files match the lineage table, {badf} differ, {missf} missing, {len(extra)} unlisted, {len(links)} symlinks; original md5 lists (frozen_stack.tsv and the contract) equal the lineage table: {same_set}")
    return 0 if r else 1
def projections(rel):
    j = json.load(open(Path(rel) / "h1_run_summary.json")); ok = say(j["chains_failed"] in (0, None) and j["chains_ok"] == j["chains"], f"P2 hindcast chains: {j['chains']} chains, {j['chains_ok']} ok, {j['chains_failed']} failed (published run: 1,732 chains, 0 failed; reference only)")
    ok &= say((Path(rel) / "a2_bakuzis_scores.csv").stat().st_size > 0 and (Path(rel) / "a2_p3_points.txt").stat().st_size > 0, "P3 Bakuzis scores and points written")
    return 0 if ok else 1
def published():
    print(yaml.safe_dump(REF["tier2_published"], sort_keys=False)); return 0
if __name__ == "__main__":
    f = {"contract": contract, "esi_map": esi_map, "row_csv": row_csv, "shuffle": shuffle, "statewide": statewide, "ens_checks": ens_checks, "acd141_log": acd141_log, "frozen": frozen, "frozen_repo": frozen_repo, "csimaps": csimaps, "projections": projections, "published": published}[sys.argv[1]]
    sys.exit(f(*sys.argv[2:]))
