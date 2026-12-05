"""A1 regional R1 scorer: net BA growth per year RMSE and net biomass growth ratio by jurisdiction block, esi8 vs esi9na,
paired plot (SITE) cluster bootstrap, 2,000 draws, seed 20261107. Pooled block statistics only to release/.
usage: a1_regional_score.py [--shuffle-seed N] [--tag T]"""
import argparse, glob, os
from pathlib import Path
import numpy as np, pandas as pd
R = Path.home() / "perseus_me/me_state/acd142"; RG = R / "restricted/regional"; B = 2000
ap = argparse.ArgumentParser(); ap.add_argument("--shuffle-seed", type=int); ap.add_argument("--tag", default=""); a = ap.parse_args()
S = pd.read_csv(RG / "keep/a1_sample_stands.csv", dtype=str)
def load(arm):
    fs = [f for f in glob.glob(str(RG / f"out/{arm}/*/k*_SERVERONLY_results.csv")) if os.path.getsize(f) > 10]
    x = pd.concat([pd.read_csv(f, low_memory=False) for f in fs]); x["STAND"] = x.STAND.astype(str)
    return x[["STAND", "RUN_OK", "iv", "BA_t1", "BA_o", "BA_p", "BIOMASS_t1", "BIOMASS_o", "BIOMASS_p"]]
A = {arm: load(arm) for arm in ("esi8", "esi9na")}
M = S.merge(A["esi8"], on="STAND").merge(A["esi9na"][["STAND", "RUN_OK", "BA_p", "BIOMASS_p"]], on="STAND", suffixes=("_8", "_9"))
ok = (M.RUN_OK_8 == 1) & (M.RUN_OK_9 == 1); n_fail = int((~ok).sum()); M = M[ok].copy()
src = pd.concat([pd.read_csv(f, dtype=str).assign(SET=Path(f).name.replace("bench_gyr_", "").replace("_site_esi9na.csv", "")) for f in glob.glob(str(RG / "site9/*.csv"))])
M = M.merge(src[["SITE", "SET", "src"]].drop_duplicates(["SITE", "SET"]), on=["SITE", "SET"], how="left")
if a.shuffle_seed is not None: M = M.iloc[np.random.default_rng(a.shuffle_seed).permutation(len(M))]
M = M.sort_values("STAND", kind="stable") if a.shuffle_seed is None else M
rows, rng = [], np.random.default_rng(20261107)
for blk in ["ME", "NB", "NS", "QC", "ALL"]:
    d = M if blk == "ALL" else M[M.block == blk]
    y = ((d.BA_o - d.BA_t1) / d.iv).to_numpy(); p8 = ((d.BA_p_8 - d.BA_t1) / d.iv).to_numpy(); p9 = ((d.BA_p_9 - d.BA_t1) / d.iv).to_numpy()
    yb = (d.BIOMASS_o - d.BIOMASS_t1).to_numpy(); b8 = (d.BIOMASS_p_8 - d.BIOMASS_t1).to_numpy(); b9 = (d.BIOMASS_p_9 - d.BIOMASS_t1).to_numpy()
    u, inv = np.unique(d.SITE.to_numpy(), return_inverse=True)
    W = np.stack([np.bincount(rng.integers(0, len(u), len(u)), minlength=len(u))[inv] for _ in range(B)]).astype(float)
    r8 = np.sqrt(W @ (p8 - y) ** 2 / W.sum(1)); r9 = np.sqrt(W @ (p9 - y) ** 2 / W.sum(1)); dd = r9 - r8
    R8, R9 = np.sqrt(np.mean((p8 - y) ** 2)), np.sqrt(np.mean((p9 - y) ** 2))
    rows.append(dict(block=blk, stands=len(d), sites=len(u), v9na_sites_share=float((d.src.fillna("").str.startswith("v9na")).mean()),
                     obs_netBA=y.mean(), rmse_esi8=R8, rmse_esi9na=R9, diff=R9 - R8, diff_lo=np.percentile(dd, 2.5), diff_hi=np.percentile(dd, 97.5),
                     bias_esi8=np.mean(p8 - y), bias_esi9na=np.mean(p9 - y), bio_ratio_esi8=b8.sum() / yb.sum(), bio_ratio_esi9na=b9.sum() / yb.sum(),
                     pass_block=bool(np.percentile(dd, 97.5) < 0.02 * R8)))
out = pd.DataFrame(rows); out["failed_stands_excluded"] = n_fail
out.loc[out.block == "ALL", "pass_block"] = bool(out.loc[out.block == "ALL", "diff_hi"].iloc[0] < 0)
out.to_csv(R / f"release/a1_regional_r1{a.tag}.csv", index=False); print(out.round(4).to_string())
