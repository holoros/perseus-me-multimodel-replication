"""R1 scorer (PREREG_R0R1 M1 to M3): survivor gross growth RMSE, bias, statewide ratio, paired bootstrap differences and a
bootstrap equivalence test, plot-cluster bootstrap 2,000 draws seed 20261107. Writes pooled values only to release/.
usage: r1_score.py [--shuffle-seed N] [--tag T]"""
import argparse, json, sys
from pathlib import Path
import numpy as np, pandas as pd
PME = Path.home() / "perseus_me"; R = PME / "me_state/acd142"; RR = R / "restricted"
sys.path.insert(0, str(PME / "tracks/G/tools/v23_G")); sys.path.insert(0, str(PME / "tracks/G/engines/fvs"))
import gt_common as C, pairs as PG  # noqa
K = 0.00112085; SEED = 20261107; B = 2000
ap = argparse.ArgumentParser(); ap.add_argument("--shuffle-seed", type=int); ap.add_argument("--tag", default=""); a = ap.parse_args()
PB = PG.prepare(pd.read_csv(PME / "pairs/me_state_std/pairs_built.csv", dtype={"pair_id": str, "t1_id": str}))
OBS = {"c2hold": PB[PB.half == "hold"], "treated": pd.read_csv(PME / "me_state/v23_D/restricted/build/treated_pairs.csv", dtype={"pair_id": str, "t1_id": str})}
RUNS = {"c2hold": {"csi14": PME / "me_state/v23_G/restricted/c2_acd", "sicond": RR / "runs/c2_sicond", "esi": RR / "runs/c2_esi"},
        "treated": {"csi14": PME / "me_state/v23_T/restricted/full_tr_k1", "sicond": RR / "runs/tr_sicond", "esi": RR / "runs/tr_esi"}}
out, eqv, diffs = [], [], []
for s, O in OBS.items():
    O = O.copy(); O["pid"] = O.pair_id.str.strip(); O = O.sort_values("pid").reset_index(drop=True)
    if a.shuffle_seed is not None:
        O = O.iloc[np.random.default_rng(a.shuffle_seed).permutation(len(O))].reset_index(drop=True)
    pred = {}
    for arm, d in RUNS[s].items():
        f = d / "pair_rows.csv"
        if not f.exists():
            continue
        x = pd.read_csv(f, dtype={"pair_id": str}); x["pid"] = x.pair_id.str.strip(); x = x.set_index("pid")
        assert x.ok.astype(str).str.lower().eq("true").all(), (s, arm, "failed pairs")
        x = x.loc[O.pid]; pred[arm] = (x.fvs_surv / x.cycle * K).to_numpy()
    if not pred:
        continue
    y = O.obs_surv.to_numpy(float); keys = C.plot_key(O.t1_id); W = C.cluster_weights(keys, np.random.default_rng(SEED), B)
    ws = W.sum(1)
    def rmse_w(p): return np.sqrt((W @ (p - y) ** 2) / ws)
    bs = {}
    for arm, p in pred.items():
        e = p - y; bs[arm] = rmse_w(p)
        ratio_b = (W @ p) / (W @ y)
        out.append(dict(set=s, arm=arm, pairs=len(y), plots=int(len(np.unique(keys))), obs_mean=y.mean(), pred_mean=p.mean(),
                        bias=e.mean(), rmse=float(np.sqrt((e ** 2).mean())), rmse_lo=np.percentile(bs[arm], 2.5), rmse_hi=np.percentile(bs[arm], 97.5),
                        ratio=p.sum() / y.sum(), ratio_lo=np.percentile(ratio_b, 2.5), ratio_hi=np.percentile(ratio_b, 97.5)))
        # equivalence: obs = b0 + b1 pred, weighted OLS per draw; TOST at alpha 0.05 uses the 5th and 95th percentiles
        X = np.c_[np.ones_like(p), p]
        def ols(w):
            XtW = X.T * w; return np.linalg.solve(XtW @ X, XtW @ y)
        b_pt = ols(np.ones_like(p)); bb = np.array([ols(W[i]) for i in range(B)])
        lo, hi = np.percentile(bb, 5, 0), np.percentile(bb, 95, 0); m = y.mean()
        r_b0 = max(abs(lo[0]), abs(hi[0])) / m; r_b1 = max(abs(lo[1] - 1), abs(hi[1] - 1))
        eqv.append(dict(set=s, arm=arm, b0=b_pt[0], b0_lo90=lo[0], b0_hi90=hi[0], b1=b_pt[1], b1_lo90=lo[1], b1_hi90=hi[1],
                        pass_b0_25=bool(r_b0 <= 0.25), pass_b1_25=bool(r_b1 <= 0.25), smallest_region_b0=r_b0, smallest_region_b1=r_b1,
                        smallest_region_both=max(r_b0, r_b1)))
    if "esi" in pred:
        for c in ("csi14", "sicond"):
            if c in pred:
                d = bs["esi"] - bs[c]; pt = np.sqrt(((pred["esi"] - y) ** 2).mean()) - np.sqrt(((pred[c] - y) ** 2).mean())
                diffs.append(dict(set=s, contrast=f"esi_minus_{c}", rmse_diff=pt, lo=np.percentile(d, 2.5), hi=np.percentile(d, 97.5)))
    if "sicond" in pred and "csi14" in pred:
        d = bs["sicond"] - bs["csi14"]; pt = np.sqrt(((pred["sicond"] - y) ** 2).mean()) - np.sqrt(((pred["csi14"] - y) ** 2).mean())
        diffs.append(dict(set=s, contrast="sicond_minus_csi14", rmse_diff=pt, lo=np.percentile(d, 2.5), hi=np.percentile(d, 97.5)))
t = a.tag
for nm, df in (("r1_metrics", out), ("r1_equivalence", eqv), ("r1_rmse_diffs", diffs)):
    pd.DataFrame(df).to_csv(R / f"release/{nm}{t}.csv", index=False)
print(pd.DataFrame(out).round(4).to_string()); print(pd.DataFrame(eqv).round(4).to_string()); print(pd.DataFrame(diffs).round(4).to_string())
