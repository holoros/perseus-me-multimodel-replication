#!/usr/bin/env python3
"""PERSEUS-ME v2.3 track D (docs/PERSEUS_ME_V23_D_PREREG.md section 1 to 3): treated (partially cut) Maine FIA pairs.

The C2 pair builder (engines/fvs/pairs.py build_pairs, tie rule condid, INVYR 2000 to 2024) with only the treatment rule
changed: pairs cut between visits (TRTCD 10 or cut trees), no other treatment (TRTCD 20, 30, 50; TRTCD 40 natural regeneration allowed by amendment 1), no disturbance, no diversion, residual live
BA >= 25 percent of t1 BA, at least one t1 tree identified as cut. Writes to OUT (mode 700):
  treated_pairs.csv   pair table in the pairs_built.csv layout plus residual and observed columns
  treated_trees.csv   residual t1 tree lists (trees_built.csv layout)
  build_counts.json   counts (aggregates only)
Observed per pair (Mg ha-1 yr-1, raw TPA_UNADJ, / REMPER):
  obs_gg, obs_mort, obs_net, obs_surv, obs_ingr   registered pair rule on the residual (cut trees are STATUSCD 3, never live)
  grm_gross_r, grm_net_r, grm_mort_r              GRM (tools/mpi2/a1_grm.py arithmetic) without CUT* and DIVERSION* rows
  grm_gross_s, grm_net_s, grm_mort_s              GRM with every row (FIA standard, growth on removals to the midpoint)
Usage: build_treated.py FIA_ROOT OUT [--identity PAIRS_META_JSON]
No coordinate column is read; ids stay in OUT; only counts are printed.
"""
import argparse, json, math, os, sys
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "engines" / "fvs"))
import pairs as PG  # noqa: E402

K = PG.K / 100                          # lb/ac to Mg/ha
LBAC2MGHA = 0.45359237e-3 * 2.4710538   # a1_grm.py
BAF = 0.005454154


def rd(f, cols, dtype=None, keep=None, key=None):
    out = []
    for ch in pd.read_csv(f, usecols=cols, dtype=dtype, chunksize=2_000_000, low_memory=False):
        out.append(ch if keep is None else ch[ch[key].isin(keep)])
    return pd.concat(out, ignore_index=True)


def grm_plot(F, plots, drop_cut):
    """per t2 plot GRM net and mortality, lb ac-1 yr-1 raw: tools/mpi2/a1_grm.py grm_pairs arithmetic; drop_cut removes
    every CUT* and DIVERSION* component row first (residual basis)"""
    F = Path(F)
    pl = pd.read_csv(F / "ME_PLOT.csv", usecols=["CN", "REMPER"], dtype={"CN": str}, low_memory=False)
    pl["CN"] = pl.CN.str.strip(); pl["REMPER"] = pd.to_numeric(pl.REMPER, errors="coerce"); pl = pl[pl.CN.isin(plots)]
    s = {"TRE_CN": str, "PLT_CN": str}
    gc = rd(F / "ME_TREE_GRM_COMPONENT.csv", ["TRE_CN", "PLT_CN", "MICR_COMPONENT_AL_FOREST", "MICR_SUBPTYP_GRM_AL_FOREST",
            "MICR_TPAGROW_UNADJ_AL_FOREST", "MICR_TPAMORT_UNADJ_AL_FOREST"], dtype=s)
    gc["PLT_CN"] = gc.PLT_CN.str.strip(); gc["TRE_CN"] = gc.TRE_CN.str.strip(); gc = gc[gc.PLT_CN.isin(plots)]
    if drop_cut:
        cc = gc.MICR_COMPONENT_AL_FOREST.fillna("").astype(str)
        gc = gc[~cc.str.match("^(CUT|DIVERSION)")]
    ids = set(gc.TRE_CN)
    mi = rd(F / "ME_TREE_GRM_MIDPT.csv", ["TRE_CN", "DRYBIO_AG"], dtype={"TRE_CN": str}); mi["TRE_CN"] = mi.TRE_CN.str.strip()
    mi = mi[mi.TRE_CN.isin(ids)].rename(columns={"DRYBIO_AG": "MID_AG"})
    be = rd(F / "ME_TREE_GRM_BEGIN.csv", ["TRE_CN", "DRYBIO_AG"], dtype={"TRE_CN": str}); be["TRE_CN"] = be.TRE_CN.str.strip()
    be = be[be.TRE_CN.isin(ids)].rename(columns={"DRYBIO_AG": "BEGIN_AG"})
    tr = rd(F / "ME_TREE.csv", ["CN", "PREV_TRE_CN", "DRYBIO_AG"], dtype={"CN": str, "PREV_TRE_CN": str})
    tr["CN"] = tr.CN.str.strip(); tr["PREV_TRE_CN"] = tr.PREV_TRE_CN.str.strip()
    t2 = tr[tr.CN.isin(ids)].rename(columns={"CN": "TRE_CN", "DRYBIO_AG": "END_AG"})
    pv = tr[tr.CN.isin(set(t2.PREV_TRE_CN.dropna()))][["CN", "DRYBIO_AG"]].rename(columns={"CN": "PREV_TRE_CN", "DRYBIO_AG": "PREV_AG"})
    g = gc.merge(mi, on="TRE_CN", how="left").merge(be, on="TRE_CN", how="left").merge(t2, on="TRE_CN", how="left")
    g = g.merge(pv, on="PREV_TRE_CN", how="left").merge(pl.rename(columns={"CN": "PLT_CN"}), on="PLT_CN", how="left")
    for c in ("MICR_SUBPTYP_GRM_AL_FOREST", "MICR_TPAGROW_UNADJ_AL_FOREST", "MICR_TPAMORT_UNADJ_AL_FOREST", "MID_AG", "BEGIN_AG", "END_AG", "PREV_AG"):
        g[c] = pd.to_numeric(g[c], errors="coerce")
    comp = g.MICR_COMPONENT_AL_FOREST.fillna("").astype(str); sp = g.MICR_SUBPTYP_GRM_AL_FOREST
    gadj = np.where(sp.isin([1, 2, 3]), 1.0, 0.0)
    nz = lambda x: x.fillna(0.0)
    mort = comp.str.match("^MORTALITY") * nz(g.MICR_TPAMORT_UNADJ_AL_FOREST) * gadj * nz(g.MID_AG)
    endv = np.where(comp.isin(["SURVIVOR", "INGROWTH"]) | comp.str.match("^REVERSION"), nz(g.END_AG),
                    np.where(comp.str.match("^(CUT|DIVERSION)"), nz(g.MID_AG), 0.0))
    begv = np.where(comp.isin(["SURVIVOR", "CUT1", "DIVERSION1", "MORTALITY1"]), np.where(g.BEGIN_AG.notna(), g.BEGIN_AG, nz(g.PREV_AG)), 0.0)
    net = np.where(g.REMPER.notna() & (g.REMPER > 0), nz(g.MICR_TPAGROW_UNADJ_AL_FOREST) * gadj * (endv - begv) / g.REMPER, 0.0)
    ym = pd.Series(np.asarray(mort, float)).groupby(g.PLT_CN.values).sum(); yn = pd.Series(net).groupby(g.PLT_CN.values).sum()
    out = pd.DataFrame({"grm_mort": ym, "grm_net": yn}).fillna(0.0)
    out["grm_gross"] = out.grm_net + out.grm_mort
    out["n_grm_rows"] = g.groupby("PLT_CN").size().reindex(out.index).fillna(0).astype(int)
    return out.reindex(sorted(plots))


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("fia_root"); ap.add_argument("out"); ap.add_argument("--identity", default="")
    a = ap.parse_args()
    F = Path(a.fia_root); out = Path(a.out); out.mkdir(parents=True, exist_ok=True); os.chmod(out, 0o700)
    C = {}
    if a.identity:     # builder identity: the unchanged builder reproduces the registered pair list
        m = json.loads(Path(a.identity).read_text())
        P0, _, _, cnt0 = PG.build_pairs(F, "ME", (2000, 2024), tie_rule="condid"); P0 = PG.prepare(P0)
        C["identity"] = dict(all=PG.pair_key_hash(P0) == m["pair_key_sha256"]["all"], hold=PG.pair_key_hash(P0[P0.half == "hold"]) == m["pair_key_sha256"]["hold"],
                             counts_equal=all(cnt0[k] == m["build_counts"][k] for k in ("pairs_all", "pairs_undisturbed", "pairs_gate", "t1_trees")))
    pl = pd.read_csv(F / "ME_PLOT.csv", usecols=["CN", "PREV_PLT_CN", "INVYR", "REMPER", "ELEV", "COUNTYCD", "STATECD", "PLOT"],
                     dtype={"CN": str, "PREV_PLT_CN": str}, low_memory=False)
    pl = pl[(pl.INVYR >= 2000) & (pl.INVYR <= 2024)]
    cd = pd.read_csv(F / "ME_COND.csv", usecols=["PLT_CN", "CONDID", "COND_STATUS_CD", "CONDPROP_UNADJ", "STDAGE", "SICOND_FVS", "SIBASE_FVS",
                     "SISP_FVS", "SLOPE", "ASPECT", "FORTYPCD", "DSTRBCD1", "DSTRBCD2", "DSTRBCD3", "TRTCD1", "TRTCD2", "TRTCD3"],
                     dtype={"PLT_CN": str}, low_memory=False)
    fp = PG._fsum_by(cd[cd.COND_STATUS_CD == 1], "PLT_CN", "CONDPROP_UNADJ"); full = set(fp[fp >= 0.99].index); cns = set(pl.CN)
    pr = pl[pl.PREV_PLT_CN.notna() & pl.REMPER.notna() & (pl.REMPER > 0) & pl.CN.isin(full) & pl.PREV_PLT_CN.isin(cns) & pl.PREV_PLT_CN.isin(full)].copy()
    C["pairs_remeasured_fully_forested"] = len(pr)
    c2 = cd[cd.PLT_CN.isin(set(pr.CN))]
    trt = c2[["TRTCD1", "TRTCD2", "TRTCD3"]]; dst = c2[["DSTRBCD1", "DSTRBCD2", "DSTRBCD3"]]
    t10 = trt.eq(10).any(axis=1).groupby(c2.PLT_CN).any()
    oth = (trt.notna() & ~trt.isin([0, 10, 40])).any(axis=1).groupby(c2.PLT_CN).any()     # amendment 1: TRTCD 40 allowed
    t40 = trt.eq(40).any(axis=1).groupby(c2.PLT_CN).any()
    dis = (dst.notna() & (dst != 0)).any(axis=1).groupby(c2.PLT_CN).any()
    pr["t10"] = pr.CN.map(t10).fillna(False).astype(bool); pr["oth"] = pr.CN.map(oth).fillna(False).astype(bool)
    pr["dis"] = pr.CN.map(dis).fillna(False).astype(bool); pr["t40"] = pr.CN.map(t40).fillna(False).astype(bool)
    tr = rd(F / "ME_TREE.csv", ["CN", "PLT_CN", "PREV_TRE_CN", "STATUSCD", "SPCD", "DIA", "HT", "CR", "TPA_UNADJ", "DRYBIO_AG", "RECONCILECD"],
            dtype={"CN": str, "PLT_CN": str, "PREV_TRE_CN": str}, keep=set(pr.CN) | set(pr.PREV_PLT_CN), key="PLT_CN")
    gc = rd(F / "ME_TREE_GRM_COMPONENT.csv", ["TRE_CN", "PLT_CN", "MICR_COMPONENT_AL_FOREST"], dtype={"TRE_CN": str, "PLT_CN": str})
    gc = gc[gc.PLT_CN.isin(set(pr.CN))]
    comp = gc.MICR_COMPONENT_AL_FOREST.fillna("").astype(str)
    div = set(gc.PLT_CN[comp.str.match("^DIVERSION")])
    cut_t2_grm = set(gc.TRE_CN[comp.str.match("^CUT")])
    t2all = tr[tr.PLT_CN.isin(set(pr.CN))]
    cutrec = t2all[(t2all.STATUSCD == 3) | t2all.CN.isin(cut_t2_grm)]
    cut_t1 = set(cutrec.PREV_TRE_CN.dropna())                         # t1 tree CNs recorded as cut at t2
    pr["div"] = pr.CN.isin(div)
    pr["any_cut_rec"] = pr.CN.isin(set(cutrec.PLT_CN))
    t1 = tr[tr.PLT_CN.isin(set(pr.PREV_PLT_CN)) & (tr.STATUSCD == 1) & (tr.DIA >= 1) & tr.DRYBIO_AG.notna() & tr.TPA_UNADJ.notna()].copy()
    t1["cut"] = t1.CN.isin(cut_t1); t1["ba"] = BAF * t1.DIA ** 2 * t1.TPA_UNADJ
    g1 = t1.groupby("PLT_CN")
    s1 = pd.DataFrame({"ba1": g1.ba.sum(), "ba_res": t1[~t1.cut].groupby("PLT_CN").ba.sum(), "n_cut": g1.cut.sum(),
                       "b1_full": (t1.DRYBIO_AG * t1.TPA_UNADJ).groupby(t1.PLT_CN).sum()}).fillna(0.0)
    pr = pr.merge(s1, left_on="PREV_PLT_CN", right_index=True, how="left")
    for c in ("ba1", "ba_res", "n_cut", "b1_full"):
        pr[c] = pr[c].fillna(0.0)
    pr["res_share"] = np.where(pr.ba1 > 0, pr.ba_res / pr.ba1.where(pr.ba1 > 0, 1), np.nan)
    cand = pr[pr.t10 | pr.any_cut_rec]
    C["pairs_with_cutting"] = len(cand); C["pairs_trtcd10"] = int(cand.t10.sum()); C["pairs_cut_records"] = int(cand.any_cut_rec.sum())
    C["cutting_trtcd10_without_cut_t1_tree"] = int((cand.t10 & (cand.n_cut == 0)).sum())
    C["cutting_cut_record_without_trtcd10"] = int((~cand.t10 & cand.any_cut_rec).sum())
    s = cand[cand.n_cut > 0]; C["excl_no_cut_t1_tree"] = len(cand) - len(s)
    C["excl_other_treatment_20_30_50"] = int(s.oth.sum()); s = s[~s.oth]
    C["excl_disturbance"] = int(s.dis.sum()); s = s[~s.dis]
    C["excl_diversion"] = int(s["div"].sum()); s = s[~s["div"]]
    C["excl_residual_share_lt_025"] = int((~(s.res_share >= 0.25)).sum()); s = s[s.res_share >= 0.25]
    C["res_share_quartiles"] = [float(x) for x in s.res_share.quantile([0.25, 0.5, 0.75])]
    # observed, registered pair rule on the residual (build_pairs arithmetic; t1 = residual trees)
    t1r = t1[t1.PLT_CN.isin(set(s.PREV_PLT_CN)) & ~t1.cut]
    t1r = t1r.rename(columns={"DRYBIO_AG": "b1", "TPA_UNADJ": "tpa1", "PLT_CN": "PLT1"})[["CN", "b1", "tpa1", "PLT1", "SPCD", "DIA", "HT", "CR"]]
    B1 = pd.DataFrame({"B1": (t1r.b1 * t1r.tpa1).groupby(t1r.PLT1).sum(), "n1": t1r.groupby("PLT1").size()})
    t2 = tr[tr.PLT_CN.isin(set(s.CN))].merge(t1r[["CN", "b1", "tpa1"]].rename(columns={"CN": "T1CN"}), left_on="PREV_TRE_CN", right_on="T1CN", how="left")
    t2 = t2.merge(s[["CN", "PREV_PLT_CN", "REMPER", "INVYR"]].rename(columns={"CN": "PLT_CN"}), on="PLT_CN")
    # a cut t1 tree has STATUSCD 3 at t2 (or a GRM CUT row); its t2 record carries no b1 here because t1r excludes it
    cutlive = int(((t2.STATUSCD == 1) & t2.PREV_TRE_CN.isin(cut_t1)).sum()); C["t2_live_records_of_cut_t1_trees"] = cutlive
    live2 = t2[(t2.STATUSCD == 1) & (t2.DIA >= 1) & t2.DRYBIO_AG.notna() & t2.TPA_UNADJ.notna() & ~t2.PREV_TRE_CN.isin(cut_t1)].copy()
    sv = live2.b1.notna(); ig = live2.b1.isna() & live2.RECONCILECD.isin([1, 2])
    live2["_s"] = np.where(sv, (live2.DRYBIO_AG - live2.b1) * live2.TPA_UNADJ, 0.0)
    live2["_i"] = np.where(ig, live2.DRYBIO_AG * live2.TPA_UNADJ, 0.0); live2["_b"] = live2.DRYBIO_AG * live2.TPA_UNADJ
    gb = live2.groupby("PLT_CN")
    G = pd.DataFrame({"surv": gb._s.sum(), "ingr": gb._i.sum(), "B2": gb._b.sum()})
    dd = t2[(t2.STATUSCD == 2) & t2.b1.notna()]
    M = (dd.b1 * dd.tpa1).groupby(dd.PLT_CN).sum().rename("mort")
    S = s.set_index("CN").join(G).join(M)
    for c in ("surv", "ingr", "B2", "mort"):
        S[c] = S[c].fillna(0.0)
    S = S.reset_index().rename(columns={"CN": "PLT_CN"}).merge(B1, left_on="PREV_PLT_CN", right_index=True, how="left")
    S["B1"] = S.B1.fillna(0.0); S["n1"] = S.n1.fillna(0).astype(int)
    c1 = cd[cd.PLT_CN.isin(set(S.PREV_PLT_CN)) & (cd.COND_STATUS_CD == 1)].copy(); c1["_neg"] = -c1.CONDPROP_UNADJ
    c1 = c1.sort_values(["_neg", "CONDID"], kind="mergesort", na_position="last").groupby("PLT_CN", sort=False).head(1)
    pl1 = pl[pl.CN.isin(set(S.PREV_PLT_CN))][["CN", "INVYR", "ELEV"]].rename(columns={"CN": "PREV_PLT_CN", "INVYR": "INVYR1", "ELEV": "ELEV1"})
    S = S.merge(c1[["PLT_CN", "STDAGE", "SICOND_FVS", "SIBASE_FVS", "SISP_FVS", "SLOPE", "ASPECT", "FORTYPCD"]].rename(columns={"PLT_CN": "PREV_PLT_CN"}),
                on="PREV_PLT_CN", how="left").merge(pl1, on="PREV_PLT_CN", how="left")
    S["ELEV"] = S.ELEV1   # build_pairs takes ELEV of the t1 plot
    S = S.assign(_o=S.PREV_PLT_CN.astype("int64")).sort_values("_o", kind="mergesort").drop(columns="_o").reset_index(drop=True)
    S["pair_id"] = PG.rjust_ids(S.PLT_CN); S["t1_id"] = PG.rjust_ids(S.PREV_PLT_CN); S["state"] = "ME"; S["INVYR2"] = S.INVYR
    S["obs_surv"] = S.surv / S.REMPER * K; S["obs_ingr"] = S.ingr / S.REMPER * K; S["obs_mort"] = S.mort / S.REMPER * K
    S["B1_Mgha"] = S.B1 * K; S["B2_Mgha"] = S.B2 * K; S["B1full_Mgha"] = S.b1_full * K
    S["obs_gg"] = S.obs_surv + S.obs_ingr; S["obs_net"] = S.obs_gg - S.obs_mort
    S["ba1_m2ha"] = S.ba1 * 0.229568; S["ba_res_m2ha"] = S.ba_res * 0.229568
    plots = set(S.PLT_CN.str.strip())
    for tag, drop in (("r", True), ("s", False)):
        Gm = grm_plot(F, plots, drop)
        for q in ("gross", "net", "mort"):
            S[f"grm_{q}_{tag}"] = S.PLT_CN.str.strip().map(Gm[f"grm_{q}"]).values * LBAC2MGHA
        S[f"n_grm_rows_{tag}"] = S.PLT_CN.str.strip().map(Gm.n_grm_rows).fillna(0).astype(int).values
    S["has_grm"] = (S.n_grm_rows_r > 0) & (S.REMPER > 0)
    C["pairs_without_grm_rows"] = int((~S.has_grm).sum())
    # A1 / A1b fallback rule of the v2.1 addendum: no GRM rows -> registered pair rule value
    S["obs_gg_a1"] = np.where(S.has_grm, S.grm_gross_r, S.obs_gg); S["obs_net_a1b"] = np.where(S.has_grm, S.grm_net_r, S.obs_net)
    S["obs_gg_std"] = np.where(S.n_grm_rows_s > 0, S.grm_gross_s, S.obs_gg); S["obs_net_std"] = np.where(S.n_grm_rows_s > 0, S.grm_net_s, S.obs_net)
    S["half"] = [PG.half_of(p) for p in S.pair_id]
    cols = PG.PAIR_COLS + ["COUNTYCD", "half", "B1full_Mgha", "ba1_m2ha", "ba_res_m2ha", "res_share", "n_cut", "t10", "t40", "obs_gg_a1", "obs_net_a1b",
                           "obs_gg_std", "obs_net_std", "grm_gross_r", "grm_net_r", "grm_mort_r", "grm_gross_s", "grm_net_s", "grm_mort_s", "has_grm"]
    P = S[cols].copy()
    T = t1r.merge(S[["PREV_PLT_CN", "pair_id"]], left_on="PLT1", right_on="PREV_PLT_CN")
    T = T.assign(_o=T.PLT1.astype("int64")).sort_values("_o", kind="mergesort")
    T = pd.DataFrame({"pair_id": T.pair_id.values, "tree_cn": T.CN.values, "SPCD": T.SPCD.values, "DIA": T.DIA.values, "HT": T.HT.values,
                      "CR": T.CR.values, "TPA_UNADJ": T.tpa1.values, "DRYBIO_AG": T.b1.values})
    PG.write_ids_csv(P, out / "treated_pairs.csv"); PG.write_ids_csv(T, out / "treated_trees.csv")
    for f in ("treated_pairs.csv", "treated_trees.csv"):
        os.chmod(out / f, 0o600)
    C["treated_pairs"] = len(P); C["treated_plot_locations"] = int(S[["STATECD", "COUNTYCD", "PLOT"]].drop_duplicates().shape[0])
    C["treated_pairs_no_residual_trees"] = int((P.n1 == 0).sum()); C["residual_trees"] = len(T)
    C["treated_half_hold"] = int((P.half == "hold").sum()); C["treated_with_trtcd40"] = int(P.t40.sum())
    C["registered_sample_without_trtcd40"] = int((~P.t40).sum())
    C["means"] = {c: float(P[c].mean()) for c in ("REMPER", "B1full_Mgha", "B1_Mgha", "res_share", "obs_gg", "obs_mort", "obs_net", "obs_gg_a1",
                                                  "obs_net_a1b", "obs_gg_std", "obs_net_std")}
    (out / "build_counts.json").write_text(json.dumps(C, indent=1, default=float))
    print(json.dumps(C, indent=1, default=float))


if __name__ == "__main__":
    main()
