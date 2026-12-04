#!/usr/bin/env python3
"""A2/A3 assembly shim, step 3: the registered stage 1 of the v2.3 stack (tools/score/score.py with the v2.1, track J and v2.3 hooks, as
tracks/K3/run/stage1_23.sh) with the v2.3 hook replaced IN PROCESS by ext23x (frozen ext23.py plus the acd143 variant row, mk_ext23x.py).
No frozen file is edited. usage: a2_score_run.py TAG(a|s|test) [--draws N]; writes only under me_state/acd143/work/a2asm/<tag>"""
import sys, time
from pathlib import Path
A142 = Path.home() / "perseus_me/tracks/acd142"; HERE = Path(__file__).resolve().parent
W = Path.home() / "perseus_me/me_state/acd143/work/a2asm"
tag = sys.argv[1]; extra = sys.argv[2:]; base = "a" if tag in ("a", "test") else "s"; T = W / tag
sys.path.insert(0, str(A142 / "tools/score")); sys.path.insert(0, str(A142 / "tools/mpi23")); sys.path.insert(0, str(HERE))
import score  # noqa: E402
import ext23x  # noqa: E402
sys.modules["ext23"] = ext23x
# the registered stage 1 reads the reference draws of its own dump (T4 hook) and track J file: the dump is written here, track J npz is recomputed by the hook
args = ["--out", str(T / f"t4_{tag}"), "--dump-draws", str(T / f"draws_{base}.npz"), "--mpi2-ext", str(T / "ext_cfg.json"),
        "--complete-ext", str(T / f"complete_cfg_{base}.json"), "--mpi23-ext", str(T / f"mpi23_cfg_{base}.json")] + extra
t0 = time.time(); score.main(args); print("a2_score_run", tag, "wall_s", round(time.time() - t0, 1))
