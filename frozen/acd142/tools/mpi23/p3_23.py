#!/usr/bin/env python3
"""MPI v2.3 P3 inputs (track K3): averaged Bakuzis lines of the v2.3 ensembles from members with scored P3 trajectories,
track G p3build arithmetic (tools/ensemble/p3build.py grid, write); recalibrated members use their Bakuzis arms
(osm continuous_mortcal, acd141 acd_v141_csi14_mortcal, fvs default_growcal). Usage: p3_23.py SRC_WORK OUT_WORK [shuffle_seed]"""
import shutil, sys
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE.parent / "ensemble"))
import p3build as PB  # noqa: E402
from ext23 import ENS, SENS, P3MEM  # noqa: E402

BKA = dict(PB.BKA); BKA.update(osm_mc=("osm", "continuous_mortcal"), acd_mc=("acd141", "acd_v141_csi14_mortcal"), fvs_gc=("fvs", "default_growcal"))


def main(src, dst, seed=None):
    src, dst = Path(src), Path(dst); dst.mkdir(parents=True, exist_ok=True)
    shutil.copy(src / "fia_percentiles.csv", dst / "fia_percentiles.csv")
    rng = np.random.default_rng(int(seed)) if seed is not None else None
    G = {}
    for k, (e, a) in BKA.items():
        x = pd.read_csv(src / f"traj__{e}__{a}.csv")
        if rng is not None:
            x = x.iloc[rng.permutation(len(x))]
        x["site"] = np.round(x.site).astype(int)
        vg = "VOL" in x and bool(np.isfinite(x.VOL).all())
        g = PB.grid(x, vg); g["VOL"] = g.VOLg if vg else g.VOLd
        G[k] = g.set_index(PB.KEY + ["age"]).sort_index()
        PB.write(g, "chk", f"{e}.{a}", dst / f"traj__chk__{e}.{a}.csv", vg)
    rows = []
    for name, mem, how in [(e, m, "mean") for e, m in ENS.items()] + [(s, ENS[b], h) for s, (b, h) in SENS.items()]:
        pm = [k for k in mem if k in P3MEM]
        idx = G[pm[0]].index
        for k in pm[1:]:
            idx = idx.intersection(G[k].index)
        idx = idx.sort_values(); d = pd.DataFrame(index=idx)
        for v in ("HT", "TPH", "BAPH", "VOL"):
            X = np.stack([G[k].loc[idx, v].values.astype(float) for k in pm], 0)
            d[v] = X.mean(0) if how == "mean" else np.median(X, 0)
        d["n_plots"] = np.min(np.stack([G[k].loc[idx, "n_plots"].values for k in pm], 0), 0)
        d = d.reset_index(); PB.write(d, "ensemble", name, dst / f"traj__ensemble__{name}.csv", True)
        rows.append(dict(ensemble=name, p3_members=",".join(f"{BKA[k][0]}.{BKA[k][1]}" for k in pm),
                         members_without_scored_p3=",".join(k for k in mem if k not in P3MEM), cells=len(idx), HT_cells_finite=int(np.isfinite(d.HT).sum())))
    pd.DataFrame(rows).to_csv(dst / "p3_coverage.csv", index=False); print(pd.DataFrame(rows).to_string())


if __name__ == "__main__":
    main(*sys.argv[1:])
