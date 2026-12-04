#!/usr/bin/env python3
"""acd143 copy of v26_V v_score.py (full frames only, no subsample): PERSEUS-ME v2.6 track V scores (PREREG.md section 3; subsample D1). Conventions of track U u_score.py: statewide ratios
model/observed of gross (A1), mortality (registered), net (A1b) on hold P* (C2) and on the v23_D cut pairs (C5);
plot-location cluster bootstrap, 1,000 draws, seed 20261103 (C5: SeedSequence(seed).spawn(2)[1]); paired |ln ratio|
differences; S = mean over the three quantities of |ln ratio|, C2 points 100 max(0, 1 - S/0.5).
usage: v_score.py OUT_DIR [--shuffle-seed N]"""
import argparse, json, os, sys
from pathlib import Path
import numpy as np, pandas as pd
PME = Path.home() / "perseus_me"; R = PME / "me_state"; V = R / "acd143"; RS = V / "restricted"; T = PME / "tracks/T"
for p in ("engines/treelist", "engines/fvs", "workflow/scripts", "tools/v23_T"):
    sys.path.insert(0, str(T / p))
import gt_common as C  # noqa: E402
import gate_pairs as GP  # noqa: E402
K = GP.K; SEED = 20261103; B = 1000; QS = ("gross_growth", "mortality", "net_growth")
ap = argparse.ArgumentParser(); ap.add_argument("out"); ap.add_argument("--shuffle-seed", type=int)
a = ap.parse_args(); OUT = Path(a.out); OUT.mkdir(parents=True, exist_ok=True)
rs = np.random.default_rng(a.shuffle_seed) if a.shuffle_seed is not None else None
shuf = (lambda d: d.iloc[rs.permutation(len(d))].reset_index(drop=True)) if rs is not None else (lambda d: d.reset_index(drop=True))
CHK = dict(shuffle_seed=a.shuffle_seed)
ids = lambda f: {x.strip() for x in Path(f).read_text().split() if x.strip()}


def pci(x):
    x = np.asarray(x, float); x = x[np.isfinite(x)]
    return float(np.percentile(x, 2.5)), float(np.percentile(x, 97.5))


def rows(f, arm):
    x = pd.read_csv(f, dtype={"pair_id": str}); x = (x[x.arm == arm] if (arm and "arm" in x.columns) else x).copy(); x["pid"] = x.pair_id.str.strip()
    assert len(x) and not x.pid.duplicated().any(), (f, arm)
    return x.set_index("pid")


def rates(x, pid, cyc):
    x = x.reindex(pid); assert x.ok.astype(str).str.lower().eq("true").all(), "missing or failed model rows"
    gg = x.fvs_surv.values / cyc * K; mr = x.fvs_mort.values / cyc * K
    return {"gross_growth": gg, "mortality": mr, "net_growth": gg - mr}


def tables(OBS, MOD, W, n, view, cmp_pairs, pts):
    out, dif, sss, bt = [], [], [], {}
    for e, m in MOD.items():
        for q in QS:
            pt = m[q].sum() / OBS[q].sum(); b = (W @ m[q]) / (W @ OBS[q]); bt[(e, q)] = b
            lo, hi = pci(b); out.append(dict(view=view, engine=e, quantity=q, ratio=pt, lo95=lo, hi95=hi, abs_ln=abs(np.log(pt)), pairs=n))
        s_pt = np.mean([abs(np.log(m[q].sum() / OBS[q].sum())) for q in QS]); s_bt = np.mean([np.abs(np.log(bt[(e, q)])) for q in QS], 0)
        lo, hi = pci(s_bt); p_bt = pts(s_bt)
        sss.append(dict(view=view, engine=e, S=s_pt, S_lo95=lo, S_hi95=hi, points=float(pts(np.array([s_pt]))[0]),
                        points_lo95=pci(p_bt)[0], points_hi95=pci(p_bt)[1], pairs=n))
        s_net = abs(np.log(m["net_growth"].sum() / OBS["net_growth"].sum())); b_net = np.abs(np.log(bt[(e, "net_growth")]))
        sss.append(dict(view=view + "_net_only", engine=e, S=s_net, S_lo95=pci(b_net)[0], S_hi95=pci(b_net)[1],
                        points=float(pts(np.array([s_net]))[0]), points_lo95=pci(pts(b_net))[0], points_hi95=pci(pts(b_net))[1], pairs=n))
    for e, r_ in cmp_pairs:
        if e not in MOD or r_ not in MOD:
            continue
        for q in QS:
            d = np.abs(np.log(bt[(e, q)])) - np.abs(np.log(bt[(r_, q)]))
            dp = abs(np.log(MOD[e][q].sum() / OBS[q].sum())) - abs(np.log(MOD[r_][q].sum() / OBS[q].sum()))
            rr = (W @ MOD[e][q]) / (W @ MOD[r_][q]); rp = MOD[e][q].sum() / MOD[r_][q].sum()
            lo, hi = pci(d); l2, h2 = pci(rr)
            dif.append(dict(view=view, engine=e, versus=r_, quantity=q, diff_abs_ln=dp, lo95=lo, hi95=hi,
                            model_ratio=rp, model_ratio_lo95=l2, model_ratio_hi95=h2, pairs=n))
    return pd.DataFrame(out), pd.DataFrame(dif), pd.DataFrame(sss)


pts_c2 = lambda s: 100 * np.maximum(0, 1 - s / 0.5)
pts_c5 = lambda s: 100 * np.maximum(0, 1 - (np.exp(s) - 1) / 0.5)      # score_c5.py points()
VA = ("acd143_A0_all", "acd143_S1_mort_only", "acd143_S2_dg_dht_only", "acd143_S3_lref_ln5")
REF = ("fvs_acd_default_FS2026.1", "acd141_v141_standalone")
CMP = [(e, r) for e in VA for r in REF] + [(e, "acd143_A0_all") for e in VA[1:]]
ARMS = {"acd143_A0_all": "A0", "acd143_S1_mort_only": "S1", "acd143_S2_dg_dht_only": "S2", "acd143_S3_lref_ln5": "S3"}
ARMNAME = {"A0": "acd_v143", "S1": "acd_v143_S1", "S2": "acd_v143_S2", "S3": "acd_v143_S3"}
H0, npst = C.c2_obs(); H0 = H0[H0.in_pstar]
REF2 = {"fvs_acd_default_FS2026.1": (PME / "pairs/me_state_acd/pair_rows.csv", "acd_default"),
        "acd141_v141_standalone": (R / "gate_t2/pairs_acd141/pair_rows.csv", "acd_v141")}
def vsrc(st):
    return {e: (RS / f"runs/{a}_{st}/pair_rows.csv", ARMNAME[a]) for e, a in ARMS.items()}
res2, res5 = [], []
arms = {k: v for k, v in {**vsrc("c2hold"), **REF2}.items() if v[0].exists()}; CHK["C2_arms"] = sorted(arms)
H = shuf(H0); pid = H.pid.values; cyc = H.REMPER.map(lambda r: max(1, int(round(r)))).values
key = C.plot_key(H.t1_id); W = C.cluster_weights(key, np.random.default_rng(SEED), B)
OBS = {"gross_growth": H.obs_gg_a1.values, "mortality": H.obs_mort.values, "net_growth": H.net_a1b.values}
MOD = {}
for e, (f, arm) in arms.items():
    try:
        MOD[e] = rates(rows(f, arm), pid, cyc)
    except AssertionError as ex:
        CHK.setdefault("C2_dropped", {})[e] = str(ex)[:120]
res2.append(tables(OBS, MOD, W, len(H), "C2_hold_Pstar_full", CMP, pts_c2)); CHK["C2_pairs"] = int(len(H))
P0 = pd.read_csv(R / "v23_D/restricted/build/treated_pairs.csv", dtype={"pair_id": str, "t1_id": str}); P0["pid"] = P0.pair_id.str.strip()
REF5 = {"fvs_acd_default_FS2026.1": (R / "v23_D/restricted/runs/fvsacd/pair_rows.csv", "acd_default"),
        "acd141_v141_standalone": (R / "v23_D/restricted/runs/acd141_managed/pair_rows.csv", "acd_v141_managed")}
arms = {k: v for k, v in {**vsrc("treated"), **REF5}.items() if v[0].exists()}; CHK["C5_arms"] = sorted(arms)
P = shuf(P0); pid = P.pid.values; cyc = P.REMPER.map(lambda r: max(1, int(round(r)))).values
key = C.plot_key(P.t1_id); W = C.cluster_weights(key, np.random.default_rng(np.random.SeedSequence(SEED).spawn(2)[1]), B)
OBS = {"gross_growth": P.obs_gg_a1.values, "mortality": P.obs_mort.values, "net_growth": P.obs_net_a1b.values}
MOD = {}
for e, (f, arm) in arms.items():
    try:
        MOD[e] = rates(rows(f, arm), pid, cyc)
    except AssertionError as ex:
        CHK.setdefault("C5_dropped", {})[e] = str(ex)[:120]
res5.append(tables(OBS, MOD, W, len(P), "C5_cut_statewide_full", CMP, pts_c5)); CHK["C5_pairs"] = int(len(P))
for nm, rr_ in (("c2", res2), ("c5", res5)):
    for i, t in enumerate(("ratios", "diffs", "S")):
        pd.concat([x[i] for x in rr_]).to_csv(OUT / f"a143_{nm}_{t}.csv", index=False)
(OUT / "a143_score_checks.json").write_text(json.dumps(CHK, indent=1))
print(json.dumps(CHK)); print(pd.concat([x[0] for x in res2 + res5]).to_string()); print(pd.concat([x[2] for x in res2 + res5]).to_string())
