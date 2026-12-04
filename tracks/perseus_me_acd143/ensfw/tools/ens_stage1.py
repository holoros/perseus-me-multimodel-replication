# lineage: file as published in PR 2 or 3, original md5 3573dc6855d469252239f7ff930165c9
# path roots replaced by PME_* environment variables or expanduser forms: 3 literal path(s) now resolve through the home directory (~/perseus_me); logic otherwise unchanged; see reproduce/lineage/withheld_rewrite.tsv
"""Stage 1 of the K6 stack (tools/v25_K6/run_score_a2.py semantics) from the rc_a3 code copy (read only) with the v2.3 hook replaced IN PROCESS
by ext23x (ext23.py + the 14.3 variant row) and two added ensembles with 14.3 in place of the FVS-ACD member. usage: ens_stage1.py TAG [--draws N]"""
import sys, time
from pathlib import Path
REPO = Path(__import__("os").path.expanduser("~/perseus_me/me_state/v26_W/rc_a3/code/repo")); ASM = Path(__import__("os").path.expanduser("~/perseus_me/tracks/acd143/tools/a2_asm"))
RE = Path(__import__("os").path.expanduser("~/perseus_me/me_state/acd143/work/ensfw/s1"))
tag = sys.argv[1]; extra = sys.argv[2:]; T = RE / tag
for p in (str(ASM), str(REPO / "tools/mpi23"), str(REPO / "tools/score"), str(REPO / "tools/v25_K6")):
    sys.path.insert(0, p)
import ext23x  # noqa: E402
sys.modules["ext23"] = ext23x
import a2defs  # noqa: E402,F401  (appends E4f ... E9f, as run_score_a2.py)
assert "E4f" in ext23x.ENS and "a143" in ext23x.VAR
ext23x.ENS["E3_a143"] = ["osm", "fvsd", "a143"]
ext23x.ENS["E8f_a143"] = ["osm", "fvsd", "a143", "cem", "landis", "cbmg", "cbma"]
import score  # noqa: E402
args = ["--out", str(T / "t4_a"), "--dump-draws", str(T / "draws_a.npz"), "--mpi2-ext", str(T / "ext_cfg.json"),
        "--complete-ext", str(T / "complete_cfg_a.json"), "--mpi23-ext", str(T / "mpi23_cfg_a.json")] + extra
t0 = time.time(); score.main(args); print("ens_stage1", tag, "wall_s", round(time.time() - t0, 1), "ENS", list(ext23x.ENS))
