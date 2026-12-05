#!/usr/bin/env python3
"""track D check 1: firebreather pair rows of the C2 holdout repro set against the registered pair_rows (per pair relative
difference of fvs_surv, fvs_mort; prints aggregates only). usage: repro_compare.py RUN_DIR REGISTERED_PAIR_ROWS [ARM_MAP a=b,..]"""
import json, sys
import numpy as np, pandas as pd
x = pd.read_csv(sys.argv[1] + "/pair_rows.csv", dtype={"pair_id": str}); r = pd.read_csv(sys.argv[2], dtype={"pair_id": str})
amap = dict(kv.split("=") for kv in sys.argv[3].split(",")) if len(sys.argv) > 3 else {}
x["arm_r"] = x.arm.map(lambda a: amap.get(a, a))
if "arm" not in r:
    r["arm"] = x.arm_r.iloc[0]
m = x.merge(r, left_on=["pair_id", "arm_r"], right_on=["pair_id", "arm"], suffixes=("", "_r"))
out = {}
for arm, g in m.groupby("arm"):
    d = {"pairs": len(g), "ok_both": int((g.ok.astype(bool) & g.ok_r.astype(bool)).sum())}
    g = g[g.ok.astype(bool) & g.ok_r.astype(bool)]
    for c in ("fvs_surv", "fvs_mort"):
        rel = np.abs(g[c] - g[c + "_r"]) / np.maximum(np.abs(g[c + "_r"]), 1e-9)
        d[c + "_max_rel"] = float(rel.max()); d[c + "_n_rel_gt_1e-6"] = int((rel > 1e-6).sum())
        d[c + "_sum_ratio"] = float(g[c].sum() / g[c + "_r"].sum())
    out[arm] = d
print(json.dumps(out, indent=1))
