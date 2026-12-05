"""acd142 R2a stand-level score (PREREG_R2R5 R2; A2 R2 restated): arm vs esi8 (14.1) on the A1 regional sample.
Per block: net BA growth per yr RMSE ratio (arm / 14.1) with paired SITE cluster bootstrap (2,000, seed 20261107); pass if the
upper 95% limit <= 1.02. Pooled (ALL): net BA growth ratio sum(pred)/sum(obs) closer to 1 than 14.1. Pooled metrics only.
usage: r2a_stand_score.py ARM [--shuffle-seed N]"""
import argparse, glob, os
from pathlib import Path
import numpy as np, pandas as pd
R = Path.home() / "perseus_me/me_state/acd142"; RG = R / "restricted/regional"; B = 2000
ap = argparse.ArgumentParser(); ap.add_argument("arm"); ap.add_argument("--shuffle-seed", type=int); a = ap.parse_args()
S = pd.read_csv(RG / "keep/a1_sample_stands.csv", dtype=str)
def load(arm):
    fs = [f for f in glob.glob(str(RG / f"out/{arm}/*/k*_SERVERONLY_results.csv")) if os.path.getsize(f) > 10]
    x = pd.concat([pd.read_csv(f, low_memory=False) for f in fs]); x["STAND"] = x.STAND.astype(str)
    return x[["STAND", "RUN_OK", "iv", "BA_t1", "BA_o", "BA_p", "BIOMASS_t1", "BIOMASS_o", "BIOMASS_p", "MANAGED"]]
E = load("esi8"); Q = load(a.arm)
M = S.merge(E, on="STAND").merge(Q[["STAND", "RUN_OK", "BA_p", "BIOMASS_p"]], on="STAND", suffixes=("_e", "_q"))
ok = (M.RUN_OK_e == 1) & (M.RUN_OK_q == 1); nf = int((~ok).sum()); M = M[ok].copy()
if a.shuffle_seed is not None: M = M.iloc[np.random.default_rng(a.shuffle_seed).permutation(len(M))]
else: M = M.sort_values("STAND", kind="stable")
rows, rng = [], np.random.default_rng(20261107)
rm = lambda e: np.sqrt(np.mean(e ** 2))
for blk in ["ME", "NB", "NS", "QC", "ALL"]:
    d = M if blk == "ALL" else M[M.block == blk]
    y = ((d.BA_o - d.BA_t1) / d.iv).to_numpy(); pe = ((d.BA_p_e - d.BA_t1) / d.iv).to_numpy(); pq = ((d.BA_p_q - d.BA_t1) / d.iv).to_numpy()
    sites = d.SITE.to_numpy(); us = np.unique(sites); idx = {s: np.where(sites == s)[0] for s in us}
    rr = []
    for _ in range(B):
        i = np.concatenate([idx[s] for s in rng.choice(us, len(us))]); rr.append(rm(pq[i] - y[i]) / rm(pe[i] - y[i]))
    lo, hi = np.percentile(rr, [2.5, 97.5])
    gr_e = pe.sum() / y.sum(); gr_q = pq.sum() / y.sum()
    bo = (d.BIOMASS_o - d.BIOMASS_t1).sum()
    rows.append(dict(block=blk, stands=len(d), sites=len(us), obs_netBA=y.mean(), rmse_141=rm(pe - y), rmse_arm=rm(pq - y),
                     ratio=rm(pq - y) / rm(pe - y), ratio_lo=lo, ratio_hi=hi, rmse_pass=hi <= 1.02,
                     netgrowth_ratio_141=gr_e, netgrowth_ratio_arm=gr_q, closer_to_1=abs(gr_q - 1) < abs(gr_e - 1),
                     bio_ratio_141=(d.BIOMASS_p_e - d.BIOMASS_t1).sum() / bo, bio_ratio_arm=(d.BIOMASS_p_q - d.BIOMASS_t1).sum() / bo))
O = pd.DataFrame(rows).round(4); O["failed_runs_excluded"] = nf
pd.set_option("display.width", 250); print(O.to_string(index=False))
if a.shuffle_seed is None: O.to_csv(R / f"release/r2a_stand_{a.arm}.csv", index=False)
