"""R0.2: new runner with csi14 map vs registered tree outputs (max relative difference on T2, D2, H2, b2 and pair rows)."""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
PME = Path.home() / "perseus_me"; R = PME / "me_state/acd142"
cases = {"c2hold": (R / "restricted/runs/repro_c2_c14", PME / "me_state/v23_G/restricted/c2_acd"),
         "treated": (R / "restricted/runs/repro_tr_c14", PME / "me_state/v23_T/restricted/full_tr_k1")}
res = {}
for k, (new, reg) in cases.items():
    a = pd.read_parquet(new / "trees.parquet"); b = pd.read_parquet(reg / "trees.parquet")
    b = b[b.pair_id.isin(set(a.pair_id))]
    m = a.merge(b, on=["pair_id", "j"], suffixes=("_n", "_r"))
    out = dict(pairs=int(a.pair_id.nunique()), trees_new=len(a), trees_matched=len(m))
    for c in ("T1", "T2", "D2", "H2", "b2"):
        d = np.abs(m[c + "_n"] - m[c + "_r"]) / np.maximum(np.abs(m[c + "_r"]), 1e-12)
        out[f"maxrel_{c}"] = float(np.nanmax(d)) if len(d) else None
    pa = pd.read_csv(new / "pair_rows.csv", dtype={"pair_id": str}); pb = pd.read_csv(reg / "pair_rows.csv", dtype={"pair_id": str})
    pm = pa.merge(pb, on="pair_id", suffixes=("_n", "_r"))
    for c in ("fvs_surv", "fvs_mort", "eng_ingr"):
        d = np.abs(pm[c + "_n"] - pm[c + "_r"]) / np.maximum(np.abs(pm[c + "_r"]), 1e-12)
        out[f"maxrel_pair_{c}"] = float(np.nanmax(d))
    out["pass"] = bool(out["trees_matched"] == out["trees_new"] and all(v <= 1e-6 for kk, v in out.items() if kk.startswith("maxrel") and v is not None))
    res[k] = out
(R / "release/r0_repro_check.json").write_text(json.dumps(res, indent=1)); print(json.dumps(res, indent=1))
sys.exit(0 if all(v["pass"] for v in res.values()) else 3)
