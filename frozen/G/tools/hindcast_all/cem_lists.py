#!/usr/bin/env python3
"""CEM inputs for the H1 hindcast (docs/PERSEUS_ME_HINDCAST_ALL_ADDENDUM.md), written to the restricted folder only:
  cem_subject_plots.csv   PLT_CN of the visit 1 plot of every H1 chain (subject filter patch)
  cem_exclude_pairs.csv   T1_PLT_CN, T2_PLT_CN: every ordered pair of plot records (earlier INVYR first) at the FIA
                          location key (STATECD, COUNTYCD, PLOT; the key CEM pairs donors by) of any plot record of any H1
                          chain; a superset of the consecutive pairs CEM builds, removed by engines/cem/patches/donor_exclusion.R
Prints counts only. No coordinate column is read.
"""
import argparse, json, os
from pathlib import Path
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--restricted", required=True); ap.add_argument("--fia-root", required=True); ap.add_argument("--counts", required=True)
a = ap.parse_args()
Rd = Path(a.restricted)
if "restricted" not in str(Rd):
    raise SystemExit("refused: --restricted must be a restricted folder")
V = pd.read_parquet(Rd / "chains.parquet")
nv = V[V.valid_primary].groupby("chain_id").visit.max()
h1 = set(nv[nv >= 2].index) & set(V[V.v2_in_design].chain_id)
Vh = V[V.chain_id.isin(h1)]
pl = pd.read_csv(Path(a.fia_root, "ME_PLOT.csv"), usecols=["CN", "STATECD", "COUNTYCD", "PLOT", "INVYR"], dtype={"CN": str})
pl["loc"] = pl.STATECD.astype(str) + "_" + pl.COUNTYCD.astype(str) + "_" + pl.PLOT.astype(str)
locs = set(pl[pl.CN.isin(set(Vh.PLT_CN))]["loc"])
P = pl[pl["loc"].isin(locs)][["loc", "CN", "INVYR"]]
X = P.merge(P, on="loc", suffixes=("_1", "_2"))
X = X[X.INVYR_1 < X.INVYR_2]
pd.DataFrame({"PLT_CN": sorted(Vh[Vh.visit == 1].PLT_CN.unique())}).to_csv(Rd / "cem_subject_plots.csv", index=False)
X[["CN_1", "CN_2"]].rename(columns={"CN_1": "T1_PLT_CN", "CN_2": "T2_PLT_CN"}).to_csv(Rd / "cem_exclude_pairs.csv", index=False)
for f in ("cem_subject_plots.csv", "cem_exclude_pairs.csv"):
    os.chmod(Rd / f, 0o600)
c = dict(h1_chains=len(h1), subject_plots=int(Vh[Vh.visit == 1].PLT_CN.nunique()), chain_plot_records=int(Vh.PLT_CN.nunique()),
         locations=len(locs), plot_records_at_locations=len(P), exclude_pairs=len(X))
Path(a.counts).write_text(json.dumps(c, indent=1)); print(json.dumps(c))
