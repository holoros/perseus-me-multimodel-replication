#!/usr/bin/env python3
"""A2/A3 assembly shim, step 2: write the work folder me_state/acd143/work/a2asm/<tag>/ with copies of the registered v2.3 hook configs
redirected to it (frozen configs and outputs of me_state/mpi23/work are never written), plus the a143 block (sources of the acd143 arm A0 row).
usage: a2_prep_cfg.py TAG(a|s|test) STAND_RESULTS PAIRS_CSV PAIRS_ARM CHAIN_PARQUET BFM_PARQUET [--shuffle-seed N] [--draws N]
The stored reference draws (draws_a.npz, complete_a.npz) of the registered run are copied, not recomputed, for the checks of the hooks."""
import argparse, json, shutil
from pathlib import Path
P = Path.home() / "perseus_me/me_state"; SRC = P / "mpi23/work"; OUT = P / "acd143/work/a2asm"
ap = argparse.ArgumentParser(); ap.add_argument("tag"); ap.add_argument("stand_results"); ap.add_argument("pairs"); ap.add_argument("pairs_arm")
ap.add_argument("chain"); ap.add_argument("bfm"); ap.add_argument("--shuffle-seed", type=int, default=None); a = ap.parse_args()
W = OUT / a.tag; (W / "restricted").mkdir(parents=True, exist_ok=True); W.chmod(0o700)
base = "a" if a.tag in ("a", "test") else "s"
sub = lambda s: s.replace(str(SRC), str(W)).replace(str(P / "mpi23/restricted"), str(W / "restricted"))
shutil.copy(SRC / "ext_cfg.json", W / "ext_cfg.json")
c = json.loads(sub((SRC / f"complete_cfg_{base}.json").read_text())); (W / f"complete_cfg_{base}.json").write_text(json.dumps(c, indent=1))
m = json.loads(sub((SRC / f"mpi23_cfg_{base}.json").read_text()))
m["a143"] = dict(stand_results=a.stand_results, pairs=a.pairs, pairs_arm=a.pairs_arm, chain=a.chain, bfm=a.bfm)
if a.shuffle_seed is not None:
    m["shuffle_seed"] = a.shuffle_seed
(W / f"mpi23_cfg_{base}.json").write_text(json.dumps(m, indent=1))
print(json.dumps(dict(work=str(W), base=base, a143=m["a143"], shuffle_seed=m.get("shuffle_seed"), out=m["out"])))
