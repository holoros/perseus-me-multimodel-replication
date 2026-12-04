#!/usr/bin/env python3
"""Derive reproduce/public/r0_maps_public.py from the source-track tools/acd142/r0_maps.py (md5 8ba092de03ec65170d94a228ca0cda0d) by scripted, count-checked
substitutions: (1) roots from PME_HOME / PME_FIA_ROOT, (2) the cross-visit propagation block is removed so every visit uses the ESI read at its own
public position, (3) the ESI-versus-SICOND diagnostic uses public-position rows. usage: derive_public_maps.py SRC DST"""
import hashlib, sys
src, dst = sys.argv[1], sys.argv[2]; b = open(src, "rb").read(); t = b.decode()
assert hashlib.md5(b).hexdigest() == "8ba092de03ec65170d94a228ca0cda0d", "unexpected source md5"
def rep(old, new):
    global t
    assert t.count(old) == 1, (old[:60], t.count(old)); t = t.replace(old, new)
rep('PME = Path.home() / "perseus_me"; R = PME / "me_state/acd142"',
    'PME = Path(os.environ.get("PME_HOME", str(Path.home() / "perseus_me"))); FIA = os.environ["PME_FIA_ROOT"]; R = PME / "me_state/acd142"')
i = t.index("# D3:"); j = t.index("E = E.set_index")   # drop everything between the first comment of that block and the set_index line
t = t[:i] + "# public path: every visit keeps the ESI read at its own public (fuzzed, swapped) position, 14 m fallback; no cross-visit propagation\n" + t[j:]
rep('C = AS.cond_table("~/fia_data", "ME")', 'C = AS.cond_table(FIA, "ME")')
rep('both = D[(D.esi_src == "true") & (D.sicond_src == "sicond_x_0.3048")]', 'both = D[(D.esi_src == "public") & (D.sicond_src == "sicond_x_0.3048")]')
rep('arm="esi_vs_sicond_true_only"', 'arm="esi_vs_sicond_public_only"')
hdr = (f"# lineage: derived from tools/acd142/r0_maps.py (source md5 8ba092de03ec65170d94a228ca0cda0d) by reproduce/lineage/derive_public_maps.py\n"
       f"# public-coordinate path: reads esi_by_pltcn.csv built by reproduce/public/r0_esi_public.R; env PME_HOME, PME_FIA_ROOT\n")
first, rest = t.split("\n", 1); t = first + "\n" + hdr + rest if first.startswith('"""') is False else hdr + t
open(dst, "w").write(t); print("wrote", dst, hashlib.md5(t.encode()).hexdigest())
