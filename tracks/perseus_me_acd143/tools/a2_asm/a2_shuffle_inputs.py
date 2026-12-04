#!/usr/bin/env python3
"""A3 row shuffle for stage 1 (tag s): permutes the ROW ORDER (seed N) of the four stage 1 inputs of the acd143 row (stand results C1, bau_fia_matched
plot values P5, hindcast chain P2, C2 pair rows) into me_state/acd143/work/a2asm/s/restricted/shuf and rewrites the a143 block of mpi23_cfg_s.json
to point at them. Content is unchanged, so an order independent pipeline must return the same pillars (tested to 1e-9); the script also records
that the order changed (md5 of the id sequence, first ids not printed). usage: a2_shuffle_inputs.py SEED   (after a2_prep_cfg.py s ...)"""
import hashlib, json, sys
from pathlib import Path
import numpy as np, pandas as pd
seed = int(sys.argv[1]); W = Path.home() / "perseus_me/me_state/acd143/work/a2asm/s"; D = W / "restricted/shuf"; D.mkdir(parents=True, exist_ok=True)
cfg = json.loads((W / "mpi23_cfg_s.json").read_text()); a = cfg["a143"]; rng = np.random.default_rng(seed); rep = {}
for k in ("stand_results", "chain", "bfm", "pairs"):
    p = Path(a[k]); df = pd.read_csv(p) if p.suffix == ".csv" else pd.read_parquet(p)
    perm = rng.permutation(len(df)); out = df.iloc[perm].reset_index(drop=True)
    idc = df.columns[0]; o = D / p.name; out.to_csv(o, index=False) if p.suffix == ".csv" else out.to_parquet(o, index=False)
    rep[k] = dict(rows=len(df), moved_rows=int((perm != np.arange(len(df))).sum()), first_col_seq_md5_before=hashlib.md5(df[idc].astype(str).str.cat(sep=",").encode()).hexdigest()[:10],
                  after=hashlib.md5(out[idc].astype(str).str.cat(sep=",").encode()).hexdigest()[:10], same_multiset=bool(sorted(df[idc].astype(str)) == sorted(out[idc].astype(str))))
    a[k] = str(o)
cfg["a143"] = a; cfg["row_shuffle_seed"] = seed; (W / "mpi23_cfg_s.json").write_text(json.dumps(cfg, indent=1)); print(json.dumps(rep, indent=1))
