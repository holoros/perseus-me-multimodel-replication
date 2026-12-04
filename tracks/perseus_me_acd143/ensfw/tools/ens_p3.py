# lineage: file as published in PR 2 or 3, original md5 caf3dd7b6250a6c8d24ec1a03d18df45
# path roots replaced by PME_* environment variables or expanduser forms: 2 literal path(s) now resolve through the home directory (~/perseus_me); logic otherwise unchanged; see reproduce/lineage/withheld_rewrite.tsv
"""P3 of the ensembles with 14.3 in place of the FVS-ACD member: p3_a2.py semantics (a2defs ensembles first, then tools/mpi23/p3_23.main unchanged)
on a COPY of the registered Bakuzis work folder (rc_a3 overlay, read only) with the 14.3 group lines added, plus E3_a143 and E8f_a143.
usage: ens_p3.py SRC OUT [seed]"""
import sys
from pathlib import Path
REPO = Path(__import__("os").path.expanduser("~/perseus_me/me_state/v26_W/rc_a3/code/repo")); ASM = Path(__import__("os").path.expanduser("~/perseus_me/tracks/acd143/tools/a2_asm"))
for p in (str(ASM), str(REPO / "tools/mpi23"), str(REPO / "tools/v25_K6")):
    sys.path.insert(0, p)
import ext23x  # noqa: E402
sys.modules["ext23"] = ext23x
import a2defs  # noqa: E402,F401
ext23x.ENS["E3_a143"] = ["osm", "fvsd", "a143"]; ext23x.ENS["E8f_a143"] = ["osm", "fvsd", "a143", "cem", "landis", "cbmg", "cbma"]
ext23x.P3MEM.add("a143")
import p3_23  # noqa: E402
p3_23.BKA["a143"] = ("acd143", "acd_v143_A0")
p3_23.main(*sys.argv[1:])
