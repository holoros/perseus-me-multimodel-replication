#!/usr/bin/env python3
"""A3 smoke: CUT=1 run against CUT=0 run (same stands, same schedules) on per stand results, plus the thin.year log and input audit.
Aggregates only. usage: compare_cut.py STAND_RESULTS_CUT1.parquet STAND_RESULTS_CUT0.parquet AUDIT_DIR_CUT1"""
import glob, os, sys
import numpy as np
import pandas as pd
a = pd.read_parquet(sys.argv[1]).set_index("stand"); b = pd.read_parquet(sys.argv[2]).set_index("stand")
assert list(a.index) == list(b.index) or set(a.index) == set(b.index)
b = b.loc[a.index]
mg = sorted({c.split("_ag")[0] for c in a.columns if "_ag" in c})
for m in mg:
    cols = [c for c in a.columns if c.startswith(m + "_ag") or c.startswith(m + "_rm")]
    d = (a[cols] - b[cols]).abs().max(axis=1); ref = a[[c for c in cols if "_ag" in c]].abs().max(axis=1)
    rm = a[[c for c in cols if "_rm" in c]].sum(axis=1)
    print(f"{m:16s} stands {len(a)} differ_by_CUT {(d > 1e-9 * ref.clip(lower=1)).sum():3d} max_rel {(d / ref.clip(lower=1e-12)).max():.2e} stands_with_removals {(rm > 0).sum()}")
cl = pd.concat([pd.read_csv(f, dtype={"stand_id": str}) for f in sorted(glob.glob(os.path.join(sys.argv[3], "*.cutlog.csv")))])
print("cuts logged", len(cl), "thin_year == offset in all:", bool((cl.thin_year == cl.offset).all()), "managements", sorted(cl.mgmt.unique()))
au = pd.concat([pd.read_csv(f, dtype={"stand_id": str}) for f in sorted(glob.glob(os.path.join(sys.argv[3], "*.audit.csv")))])
print("audit stands", len(au), "esi finite", int(au.esi_finite.sum()), "sdib used", int(au.sdib_used.sum()), "eco set", int(au.eco_set.sum()))
fl = [pd.read_csv(f) for f in sorted(glob.glob(os.path.join(sys.argv[3], "*.fail.csv")))]
print("failed stands", int(sum(len(x) for x in fl)))
