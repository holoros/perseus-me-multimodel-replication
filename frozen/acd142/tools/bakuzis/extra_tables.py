#!/usr/bin/env python3
"""Bakuzis T6 supporting tables from the release files: flags by origin (age class) for the plot engines, and the age
at which each fia_curves cell curve first declines with its drop from peak by age 150. Usage: extra_tables.py <release>"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd

D = Path(sys.argv[1])
G = pd.read_csv(D / "bakuzis_groups.csv")
G = G[G.st.isin(["PASS", "FLAG"]) & ~G.engine.isin(["cbm_gated", "cbm_af", "landis", "fia_curves"])].copy()
G["origin"] = G.group.str.split("|").str[1]
O = G.groupby(["engine", "arm", "id", "relation", "origin"]).st.agg(flagged=lambda s: int((s == "FLAG").sum()), evaluated="size").reset_index()
O.to_csv(D / "flags_by_origin.csv", index=False)
C = pd.read_csv(D / "curves.csv"); C = C[(C.engine == "fia_curves") & (C.age <= 150)]
r = []
for cv, g in C.groupby("curve"):
    g = g.sort_values("age"); i = np.where(np.diff(g.VOL.values) < -1e-6)[0]
    if len(i):
        r.append(dict(type=g.type.iloc[0], first_decline_age=g.age.values[i[0]], drop_from_peak_by_150=1 - g.VOL.values[-1] / g.VOL.max()))
R = pd.DataFrame(r)
S = R.groupby("type").agg(curves_declining=("type", "size"), min_first_decline_age=("first_decline_age", "min"),
                          median_first_decline_age=("first_decline_age", "median"), median_drop=("drop_from_peak_by_150", "median"),
                          max_drop=("drop_from_peak_by_150", "max")).round(3).reset_index()
S.to_csv(D / "fia_curves_decline.csv", index=False)
print(S.to_string()); print(int((R.first_decline_age < 100).sum()), "of", len(R), "declining curves start before age 100")
