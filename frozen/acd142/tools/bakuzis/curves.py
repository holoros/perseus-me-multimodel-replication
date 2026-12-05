#!/usr/bin/env python3
"""Bakuzis T6, aggregate curve engines (docs/PERSEUS_ME_BAKUZIS_PLAN.md section 6): volume or carbon on age curves.
cbm_gated and cbm_af: sit/growth_and_yield.csv (cbm_af THIN T0 curves); fia_curves: hybrid carbon curves of the cells
that Maine plots use (ycx_ME_hybrid_fits.csv; only the cell_key column of the membership file is read).
Output: curves.csv (engine, arm, curve, type, age, VOL, unit)."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd

R = Path(sys.argv[1]); out = Path(sys.argv[2]); fits = Path(sys.argv[3]); memb = Path(sys.argv[4])
T = {"100": "pine", "120": "spruce_fir", "800": "maple_beech_birch", "900": "aspen_birch"}
rows = []


def ages(sizes):
    return np.concatenate([[0], np.cumsum(sizes[1:])])


for eng, sit, key in (("cbm_gated", R / "engines/cbm_gated/sit", ["c1"]), ("cbm_af", R / "engines/cbm_af/build/sit", ["FTG", "STK"])):
    g = pd.read_csv(sit / "growth_and_yield.csv", dtype=str); ac = pd.read_csv(sit / "age_classes.csv")
    vc = [c for c in g.columns if c.startswith("v") and c[1:].isdigit()]
    a = ages(ac["size"].values)[:len(vc)]
    if eng == "cbm_af":
        g = g[g.THIN == "T0"]
    g = g.drop_duplicates(subset=key)                    # cbm_gated ecoregion copies are identical curves of one type
    for _, r in g.iterrows():
        cid = "|".join(r[k] for k in key); ft = r[key[0]].lstrip("FTG")
        for x, c in zip(a, vc):
            rows.append(dict(engine=eng, arm="yield_curves", curve=cid, type=T.get(ft, "other"), age=float(x), VOL=float(r[c]),
                             unit="merchantable volume (yield input)"))
F = pd.read_csv(fits); used = set(pd.read_csv(memb, usecols=["cell_key"]).cell_key)
F = F[(F.scope == "cell") & (F.response == "carbon_lbac") & F.cell_key.isin(used)]
nm = {"Spruce/fir": "spruce_fir", "White/red/jack pine": "pine", "Maple/beech/birch": "maple_beech_birch", "Aspen/birch": "aspen_birch"}
for _, r in F.iterrows():
    for x in range(0, 155, 5):
        v = r.A * (1 - np.exp(-r.k * x)) ** r.p * np.exp(-r.d * max(0.0, x - r.Astar))
        rows.append(dict(engine="fia_curves", arm="hybrid_fits", curve=r.cell_key, type=nm.get(r.ft_group, "other"), age=float(x),
                         VOL=float(v), unit="aboveground carbon lb ac-1"))
D = pd.DataFrame(rows); D.to_csv(out, index=False)
print(D.groupby(["engine", "type"]).curve.nunique().to_string())
