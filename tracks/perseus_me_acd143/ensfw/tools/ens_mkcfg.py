# lineage: file as published in PR 2 or 3, original md5 2c6d723942925a7168c2ce68837420fc
# path roots replaced by PME_* environment variables or expanduser forms: 1 literal path(s) now resolve through the home directory (~/perseus_me); logic otherwise unchanged; see reproduce/lineage/withheld_rewrite.tsv
"""Write stage 1 configs for tag a and s (copies of the rc_a3 K6 s1 configs, outputs redirected to ensfw, plus the a143 block).
usage: ens_mkcfg.py TAG [--shuffle-seed N] [--chain PARQUET]"""
import argparse, json
from pathlib import Path
ME = Path(__import__("os").path.expanduser("~/perseus_me/me_state")); SRC = ME / "v26_W/rc_a3/ovl/me_state/v25_K6/work/s1"; RE = ME / "acd143/work/ensfw/s1"
ap = argparse.ArgumentParser(); ap.add_argument("tag"); ap.add_argument("--shuffle-seed", type=int); ap.add_argument("--chain"); a = ap.parse_args()
W = RE / a.tag; (W / "r").mkdir(parents=True, exist_ok=True); W.chmod(0o700)
ext = json.loads((SRC / "ext_cfg.json").read_text()); (W / "ext_cfg.json").write_text(json.dumps(ext, indent=1))
c = json.loads((SRC / "complete_cfg_a.json").read_text()); c["out"] = str(W / "complete_a"); (W / "complete_cfg_a.json").write_text(json.dumps(c, indent=1))
m = json.loads((SRC / "mpi23_cfg_a.json").read_text())
m["out"] = str(W / "mpi23_a"); m["restricted_out"] = str(W / "r"); m["track_j_npz"] = str(W / "complete_a.npz")
A = ME / "acd143"
m["a143"] = dict(stand_results=str(A / "restricted/a3/acd143_c1/stand_results/stand_results__acd143__me_state_9b48fdeb_a3_acd143_c1.parquet"),
                 pairs=str(A / "restricted/runs/A0_c2hold/pair_rows.csv"), pairs_arm="acd_v143",
                 chain=a.chain or str(A / "restricted/a2/h1_full/acd143__acd143_A0__chain.parquet"),
                 bfm=str(A / "restricted/a3/acd143_c1/plot_values/acd143__acd_v143_A0__bau_fia_matched.parquet"))
if a.shuffle_seed is not None:
    m["shuffle_seed"] = a.shuffle_seed
(W / "mpi23_cfg_a.json").write_text(json.dumps(m, indent=1)); print(W)
