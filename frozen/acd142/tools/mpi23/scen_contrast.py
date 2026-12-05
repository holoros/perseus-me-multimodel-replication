#!/usr/bin/env python3
# lineage: source tools/mpi23/scen_contrast.py, original md5 e865a97592b3bada1e14684a490b3d14
# path roots, site names and scheduler ids replaced by PME_* variables or placeholders by reproduce/lineage/rewrite_frozen.py; logic otherwise unchanged; see reproduce/lineage/frozen_rewrite.tsv
"""MPI v2.3 scenario contrast (track K3, prereg section 4): ratio of sums 2030 to 2075 (5 yr steps) of ag_live under
perseus_rule over bau_fia_matched per engine arm; E5_all and E5_recal member mean and range. Second path: annual sums from
the same tables with numpy (checked equal for the 5 yr selection). Usage: scen_contrast.py REL"""
import json, sys
from pathlib import Path
import numpy as np
import pandas as pd

R = Path((__import__("os").environ.get("PME_HOME", __import__("os").path.expanduser("~/perseus_me")) + "/me_state")); REL = Path(sys.argv[1]); Y = list(range(2030, 2076, 5))
tr = pd.read_csv(R / "rerun/release/trajectory_all.csv")
A = pd.read_csv(R / "v23_trackA/release/fia_curves_v23a_trajectory.csv"); A = A[(A["rule"] == "level") & (A.pool == "ag_live")]
CF = float(json.loads((R / "release_perseus/carbon_factor.json").read_text())["carbon_factor"])
S = {}
for (e, a), g in tr.groupby(["engine", "arm"]):
    if e == "fia_curves":
        continue
    S[(e, a)] = {sc: g[g.scenario == sc].set_index("year").ag_live_TgC for sc in ("perseus_rule", "bau_fia_matched")}
S[("fia_curves", "hybrid_fits")] = {sc: A[A.scenario == sc].set_index("year").value for sc in ("perseus_rule", "bau_fia_matched")}
F = R / "v23_f/scen"
for arm in ("default_estab", "acd_default_estab"):
    d = {}
    for sc in ("perseus_rule", "bau_fia_matched"):
        t = pd.read_csv(F / sc / "raw/trajectory.csv"); t = t[(t.arm == arm) & (t.pool == "ag_live") & (t.scenario == sc)]
        d[sc] = t.set_index("year").value * CF
    S[("fvs", arm)] = d
for e, a in (("osm", "segmented_mortcal"), ("acd141", "acd_v141_mortcal"), ("fvs", "default_growcal")):
    S[(e, a)] = {}   # no perseus_rule run (track B mortcal scenario set: no_harvest, bau_fia_matched and the T1 set)
rows = []
for (e, a), d in S.items():
    p, b = d.get("perseus_rule"), d.get("bau_fia_matched")
    ok = p is not None and b is not None and len(p) and len(b) and all(y in p.index for y in Y) and all(y in b.index for y in Y)
    r = dict(engine=e, arm=a, years="2030 to 2075, 5 yr", n_years=len(Y))
    if ok:
        r.update(sum_perseus_rule_TgC=float(p.loc[Y].sum()), sum_bau_fia_matched_TgC=float(b.loc[Y].sum()), ratio=float(p.loc[Y].sum() / b.loc[Y].sum()),
                 ratio_2075=float(p.loc[2075] / b.loc[2075]), second_path_ratio=float(np.sum(np.asarray(p.reindex(Y), float)) / np.sum(np.asarray(b.reindex(Y), float))))
    else:
        r.update(ratio=np.nan, note="perseus_rule or bau_fia_matched trajectory missing for the 5 yr years 2030 to 2075")
    rows.append(r)
T = pd.DataFrame(rows)
MEM = {"E5_all": [("osm", "segmented"), ("fvs", "default"), ("fvs", "acd_default"), ("cem", "engine_seeded_v2"), ("acd141", "acd_v141")],
       "E5_recal": [("osm", "segmented_mortcal"), ("acd141", "acd_v141_mortcal"), ("fvs", "default_growcal"), ("fvs", "acd_default"), ("cem", "engine_seeded_v2")]}
Ti = T.set_index(["engine", "arm"])
for n, m in MEM.items():
    v = Ti.loc[m, "ratio"]; have = v.dropna()
    rows.append(dict(engine="ensemble", arm=n, ratio=float(have.mean()) if len(have) else np.nan, ratio_min=float(have.min()) if len(have) else np.nan,
                     ratio_max=float(have.max()) if len(have) else np.nan, members_with_both=",".join(f"{e}.{a}" for e, a in have.index),
                     members_without=",".join(f"{e}.{a}" for e, a in v.index if (e, a) not in have.index), note="mean and range of member ratios"))
T = pd.DataFrame(rows); T.to_csv(REL / "mpi23_scenario_contrast.csv", index=False, float_format="%.6g")
T2 = T.dropna(subset=["ratio"]); print(T.to_string(float_format=lambda v: f"{v:.4f}"))
assert np.nanmax(np.abs(T.second_path_ratio - T.ratio)) < 1e-12
