#!/usr/bin/env python3
"""A3 gate: per plot ag_live of an original run_treelist.py (acd141) run on the first N stands against the registered acd141 plot values
(me_state/rerun/plot_values/acd141), each divided by its own per state stock_scale (the scale depends on the stand subset).
Prints aggregates only: plots compared, max relative difference, plots above 1e-9. usage: compare_gate.py REG_DIR NEW_DIR"""
import glob, os, sys
import numpy as np
import pandas as pd
reg, new = sys.argv[1], sys.argv[2]
tot_bad = 0
for f in sorted(glob.glob(os.path.join(new, "acd141__acd_v141__*.parquet"))):
    name = os.path.basename(f)
    g = pd.read_parquet(f); r = pd.read_parquet(os.path.join(reg, name))
    yrs = [c for c in g.columns if c.isdigit()]
    m = g.merge(r, on=["STATE", "PLT_CN"], suffixes=("_g", "_r"))
    ug = np.column_stack([m[y + "_g"] / m["stock_scale_g"] for y in yrs]); ur = np.column_stack([m[y + "_r"] / m["stock_scale_r"] for y in yrs])
    rel = np.abs(ug - ur) / np.maximum(np.abs(ur), 1e-12)
    per = rel.max(axis=1)
    print(f"{name.split('__')[-1][:-8]:18s} plots_new {len(g)} matched {len(m)} max_rel {per.max():.3e} plots_gt_1e-9 {(per > 1e-9).sum()}")
    tot_bad += int((per > 1e-9).sum())
print("GATE", "PASS" if tot_bad == 0 else f"DIFFERENCES in {tot_bad} plot-management cells")
