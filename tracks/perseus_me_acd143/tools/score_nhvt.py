#!/usr/bin/env python3
"""NH/VT statewide point scores for acd143 arms, same definitions as ncasi_rc scorer (rc_adapt.pair_rows: rate = fvs_* / cycle * 0.00112085;
obs from inputs/<ST>/restricted/a1 (C2, gate set = pair_folds set gate) and treated/treated_pairs (C5); C2 S = mean over gross, mortality, net of |ln(sum model / sum obs)|; C5 S = |ln net ratio|).
Bootstrap: location-cluster, 1,000 draws, seed 20261103 (own draws, NOT the frozen LocDraws multipliers: CIs here are secondary). Validation: reproduces
the registered fvs default NH/VT C2 S and C5 net ratio from scores/<ST>/components.csv before any acd143 value is read.
usage: score_nhvt.py OUT_DIR [--shuffle-seed N]"""
import argparse, sys, json
from pathlib import Path
import numpy as np, pandas as pd
PME = Path.home() / "perseus_me"; RC = PME / "ncasi_rc"; K = 0.00112085; QS = ("gross_growth", "mortality", "net_growth")
ap = argparse.ArgumentParser(); ap.add_argument("out"); ap.add_argument("--shuffle-seed", type=int); a = ap.parse_args()
OUT = Path(a.out); OUT.mkdir(parents=True, exist_ok=True)
rs = np.random.default_rng(a.shuffle_seed) if a.shuffle_seed is not None else None
ids_ = lambda s: pd.Series(s).astype(str).str.strip().str.replace(r"\.0$", "", regex=True).values
def rates(f, arm=None):
    x = pd.read_csv(f, dtype={"pair_id": str})
    if arm is not None and "arm" in x.columns and (x.arm == arm).any(): x = x[x.arm == arm]
    x["pair_id"] = ids_(x.pair_id); x = x[x.ok.astype(str).str.lower().isin(["true", "1"])]
    g = x.fvs_surv / x.cycle * K; m = x.fvs_mort / x.cycle * K
    return pd.DataFrame({"gross_growth": g.values, "mortality": m.values, "net_growth": (g - m).values}, index=x.pair_id.values)
def S_of(mod, obs, view="C2"):
    rr = [float(np.nansum(mod[q]) / np.nansum(obs[q])) for q in QS]
    return (float(np.mean([abs(np.log(x)) for x in rr])) if view == "C2" else abs(np.log(rr[2]))), rr   # C5 S is net only (registered)
rows = []; chk = {}
for st in ("NH", "VT"):
    I = RC / "inputs" / st / "restricted"
    pf = pd.read_csv(I / "folds/pair_folds.csv", dtype=str); pf["pair_id"] = ids_(pf.pair_id)
    g = pf[pf.set == "gate"].drop_duplicates("pair_id"); a1 = pd.read_parquet(I / "a1/a1_pairs.parquet"); a1.index = ids_(a1.pair_id)
    cid = g.pair_id.values; locs = g.t1_id.values
    OB2 = {"gross_growth": a1.obs_gg_a1.reindex(cid).values.astype(float), "mortality": a1.obs_mort.reindex(cid).values.astype(float), "net_growth": a1.obs_net_a1b.reindex(cid).values.astype(float)}
    t = pf[pf.set == "treated"].drop_duplicates("pair_id"); tp = pd.read_csv(I / "treated/treated_pairs.csv", dtype={"pair_id": str}); tp.index = ids_(tp.pair_id)
    tid = t.pair_id.values; tl = t.t1_id.values
    OB5 = {"gross_growth": tp.obs_gg_a1.reindex(tid).values.astype(float), "mortality": tp.obs_mort.reindex(tid).values.astype(float), "net_growth": tp.obs_net_a1b.reindex(tid).values.astype(float)}
    R = PME / "me_state/acd143_nhvt/restricted/runs"
    arms = {"fvs_default_REGISTERED": (RC / f"runs/fvs/{st}/restricted/pairs_all_default/pair_rows.csv", None, RC / f"runs/fvs/{st}/restricted/treated_default/pair_rows.csv", None)}
    for A, nm in (("A0", "acd_v143"), ("S1", "acd_v143_S1"), ("S2", "acd_v143_S2"), ("S3", "acd_v143_S3")):
        arms[f"acd143_{A}"] = (R / f"{A}_{st}_c2hold/pair_rows.csv", nm, R / f"{A}_{st}_treated/pair_rows.csv", nm)
    for e, (f2, a2, f5, a5) in arms.items():
        for view, f, arm, ids, OB, loc in (("C2", f2, a2, cid, OB2, locs), ("C5", f5, a5, tid, OB5, tl)):
            if not Path(f).exists(): continue
            M = rates(f, arm).reindex(ids); n_ok = int(M.notna().all(axis=1).sum())
            M = {q: M[q].values for q in QS}
            if rs is not None:
                p = rs.permutation(len(ids)); M = {q: v[p] for q, v in M.items()}
            s, rr = S_of(M, OB, view)
            rng = np.random.default_rng(20261103 if view == "C2" else np.random.SeedSequence(20261103).spawn(2)[1])
            ul, inv = np.unique(loc, return_inverse=True); Wc = rng.multinomial(len(ul), np.ones(len(ul)) / len(ul), size=1000)[:, inv]
            bs = np.array([np.mean([abs(np.log((w @ np.nan_to_num(M[q])) / (w @ np.nan_to_num(OB[q])))) for q in (QS if view == "C2" else QS[2:])]) for w in Wc])
            rows.append(dict(state=st, view=view, engine=e, n=len(ids), n_rows_ok=n_ok, S=s, S_lo95=np.percentile(bs, 2.5), S_hi95=np.percentile(bs, 97.5),
                             ratio_gross=rr[0], ratio_mort=rr[1], ratio_net=rr[2], shuffle=a.shuffle_seed))
D = pd.DataFrame(rows); D.to_csv(OUT / "nhvt_scores.csv", index=False); print(D.round(4).to_string())
for st in ("NH", "VT"):
    c = pd.read_csv(RC / f"scores/{st}/components.csv"); c = c[c.row == "fvs"]
    print(st, "registered components.csv fvs:", c[["component", "S_statewide", "ratio_gross_growth_statewide", "ratio_mortality_statewide", "ratio_net_growth_statewide"]].to_dict("records"))
