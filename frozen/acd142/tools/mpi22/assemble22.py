#!/usr/bin/env python3
# lineage: source tools/mpi22/assemble22.py, original md5 184f31504b64c4cfd26387b923e81d73
# path roots, site names and scheduler ids replaced by PME_* variables or placeholders by reproduce/lineage/rewrite_frozen.py; logic otherwise unchanged; see reproduce/lineage/frozen_rewrite.tsv
"""MPI v2.2 assembly (docs/PERSEUS_ME_MPI22_PREREG.md): mpi2.score_all2 with the v2.1 switches and C2 on the common pair
set (c2var a1b_common), every engine row, the ensembles, P(rank 1) views, sensitivities, switch off reproduction of MPI
v2.1, row shuffle comparison (tag s), K4 stress checks (stress_h.py arithmetic), leak scan. Aggregates only reach release/.
Usage: assemble22.py"""
import filecmp, json, sys
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
for p in ("tools/score", "tools/composite", "tools/mpi2", "tools/mpi21", "tools/mpi22"):
    sys.path.insert(0, str(ROOT / p))
import composite as C  # noqa: E402
import mpi2 as M2  # noqa: E402
import mpi21 as M21  # noqa: E402
from ext22 import ORIG, ENS, SENS, ens_rows, comb  # noqa: E402

R = C.R; G = R / "mpi22"; W = G / "work"; REL = G / "release"; PIL = list(C.PILLARS); SCEN = C.SCEN
CFG = json.loads((R / "mpi21/work/mpi21_cfg.json").read_text())
COLS = ["row_group", "engine", "arm"] + [c for p in PIL for c in (p, f"{p}_lo95", f"{p}_hi95")] + \
    ["coverage", "MPI", "MPI_lo95", "MPI_hi95", "grade", "tier", "tier_label", "rank_in_tier", "P_rank1", "rank_vs_base", "P_rank1_all_rows",
     "pillars_evaluated", "notes"]
HEAD = list(ENS)
V1 = list(C.ENG)
W0 = np.array([C.W[p] for p in PIL]); W0n = W0 / W0.sum()


def harvest(seed=None):
    rep = []; HVt, _, af = M2.harvest_v2(CFG, rep)
    if seed is not None:
        HVt = HVt.iloc[np.random.default_rng(seed).permutation(len(HVt))].reset_index(drop=True)
    h = HVt.copy(); hv0 = M2.hv_from(HVt)
    for name, mem, how in ens_rows():
        mk = [k for k in mem if np.isfinite(hv0.get((ORIG[k][0], ORIG[k][1], 2075), {}).get("rho", np.nan))]   # members with P4
        rows = {}
        for sc in SCEN:
            g = [HVt[(HVt.engine == ORIG[k][0]) & (HVt.arm == ORIG[k][1]) & (HVt.scenario == sc)] for k in mk]
            assert all(len(x) == 1 for x in g)
            rows[sc] = {o: float(comb([x[c].iloc[0] for x in g], how)) for o, c in (("ag50", "ag_live_2050_TgC"), ("ag75", "ag_live_2075_TgC"),
                                                                              ("rem50", "cum_removals_2050_TgC"), ("rem75", "cum_removals_2075_TgC"))}
        h = M2.put_rows(h, "ensemble", name, rows)
    return h, af


def opts22(c2var="a1b_common"):
    o = M21.opts(); o["c2var"] = c2var
    ex = [("ensemble", e) for e in list(ENS) + list(SENS)]
    o["bk_extra"].update({ea: ea for ea in ex}); o["rows"] = M2.BASE + M2.NEW + ex
    return o


def load(tag):
    D, _, Z = C.load_draws(W / f"draws_{tag}.npz"); B = len(next(iter(D.values()))[1])
    Dj, _, _ = C.load_draws(W / f"complete_{tag}.npz"); Dk, _, _ = C.load_draws(W / f"mpi22_{tag}.npz")
    HVt, af = harvest(None if tag == "a" else 20261104)
    i_af = af["bau_fia_matched"]["ag50"] / af["bau_fia_matched"]["ag25"]; IFp, IFb = Z["IF2050_pt"], Z["IF2050_bt"]; Kd = len(Z["domains"])
    D2 = dict(D); D2[(M21.AF[0], M21.AF[1], "C4bfm", "primary")] = (float(abs(np.log(i_af / IFp[Kd]))), np.abs(np.log(i_af / IFb[:, Kd])), False)
    D22 = dict(D2); D22.update(Dj); D22.update(Dk)
    BK21 = M2.bakuzis(R / "mpi21/bakuzis_v2/release/bakuzis_scores.csv"); BKe = M2.bakuzis(W / f"bk_{tag}/release/bakuzis_scores.csv")
    BK = dict(BK21); BK.update({k: v for k, v in BKe.items() if k[0] == "ensemble"})
    HV = M2.hv_from(HVt)
    H, det = M2.score_all2(D22, BK, HV, B, opts22())
    return dict(D2=D2, D22=D22, BK=BK, BK21=BK21, BKe=BKe, HV=HV, HVt=HVt, H=H, det=det, B=B, Z=Z)


def prank(H, rows):
    X = H[[(e, a) in set(rows) for e, a in zip(H.engine, H.arm)] & H.MPI.notna()]
    win = np.nanargmax(np.stack(X._bt.values, 1), 1)
    return {(e, a): float((win == i).mean()) for i, (e, a) in enumerate(zip(X.engine, X.arm))}


# ------------------------------------------------------------------------------------------ K4 stress (stress_h.py arithmetic)
def pil(A, ea, o):
    e, a = ea; D2, BK, HV = A["D22"], A["BK"], A["HV"]; B = A["B"]; P = {}
    c1 = D2[(e, a, "C1", o["c1var"].get(ea, "primary"))]; c2 = D2.get((e, a, "C2", o["c2var"]))
    use2 = c2 is not None and ea not in M2.INSAMPLE
    S = ((0.35 * c1[0] + 0.25 * c2[0]) / 0.60, (0.35 * c1[1] + 0.25 * c2[1]) / 0.60) if use2 else (c1[0], c1[1])
    P["P1"] = (float(M2.pts(S[0])), M2.pts(S[1]))
    c3 = D2.get((e, a, "C3", o["c3var"].get(ea, "primary")))
    P["P2"] = (float(M2.pts(c3[0])), M2.pts(c3[1])) if (c3 is not None and ea not in M2.INSAMPLE) else None
    bk = M2.BK_ARM.get(ea) or o["bk_extra"].get(ea); r = BK.get((bk[0], bk[1], "noR5")) if bk else None
    P["P3"] = (100 * r["realism"], np.full(B, 100 * r["realism"])) if (r and r["coverage"] >= C.P3_MIN_COV and np.isfinite(r["realism"])) else None
    hv = HV.get((e, a, 2075))
    P["P4"] = (100 * (1 - hv["rho"]) / 2, np.full(B, 100 * (1 - hv["rho"]) / 2)) if (hv and np.isfinite(hv["rho"])) else None
    c4 = D2.get((e, a, "C4bfm", "primary"))
    P["P5"] = (float(M2.pts(c4[0])), M2.pts(c4[1])) if (c4 is not None and (e != "fia_curves" or o.get("fia_curves_p5", False))) else None
    pt = np.array([np.nan if P[p] is None else P[p][0] for p in PIL]); bt = np.stack([np.full(B, np.nan) if P[p] is None else P[p][1] for p in PIL], 1)
    return pt, bt


def mpi(pt, w=W0):
    shp = np.broadcast_shapes(np.shape(pt), np.shape(w)); pt = np.broadcast_to(pt, shp); m = ~np.isnan(pt); w = np.broadcast_to(w, shp) * m
    return (w * np.where(m, pt, 0.0)).sum(-1) / w.sum(-1)


def stress(A, top):
    o = opts22(); H = A["H"].set_index(["engine", "arm"]); OSM = ("osm", "segmented")
    rows = [ea for ea in H.index if H.loc[ea, "tier"] == 1 and (H.loc[ea, "row_group"] == "v1 engine arm" or ea[0] == "ensemble")]
    chk = []
    for ea in rows:
        pt, bt = pil(A, ea, o); lo, hi = np.percentile(mpi(bt), [2.5, 97.5])
        chk.append(max(float(np.nanmax(np.abs(pt - H.loc[ea, PIL].values.astype(float)))), abs(mpi(pt) - H.loc[ea, "MPI"]), abs(lo - H.loc[ea, "MPI_lo95"]),
                       abs(hi - H.loc[ea, "MPI_hi95"])))
    ext_max = float(max(chk)); assert ext_max < 1e-6, ext_max
    BP = {ea: pil(A, ea, o) for ea in [OSM, ("fvs", "default"), ("fvs", "fvsmodern_bayes"), ("fvs", "study_recal"), ("fvs", "acd_default"), top]}
    gd = []
    for ea in [("fvs", "default"), ("fvs", "fvsmodern_bayes"), ("fvs", "study_recal"), ("fvs", "acd_default"), top]:
        (po, bo), (pf, bf) = BP[OSM], BP[ea]; ef = ~np.isnan(pf); eo = ~np.isnan(po)
        # contributions on the pillars both rows have, at the comparator's renormalized weights; coverage term for pillars only OSM has
        wf = W0 * ef / (W0 * ef).sum(); gap = mpi(po) - mpi(pf); gapb = mpi(bo) - mpi(bf)
        for i, p in enumerate(PIL):
            if ef[i]:
                c = wf[i] * (np.nan_to_num(po[i]) - pf[i]); cb = wf[i] * (np.nan_to_num(bo[:, i]) - bf[:, i])
                gd.append(dict(comparator=f"{ea[0]} {ea[1]}", term=p, OSM_points=po[i], comparator_points=pf[i], weight_used=wf[i], contribution=c,
                               contribution_lo95=np.percentile(cb, 2.5), contribution_hi95=np.percentile(cb, 97.5), share_of_gap=c / gap))
        if not ef.all() or not eo.all():
            c = mpi(po) - (wf * np.nan_to_num(po)).sum(); cb = mpi(bo) - (wf * np.nan_to_num(bo)).sum(1)
            gd.append(dict(comparator=f"{ea[0]} {ea[1]}", term="coverage (pillars evaluated for one row only)", contribution=c,
                           contribution_lo95=np.percentile(cb, 2.5), contribution_hi95=np.percentile(cb, 97.5), share_of_gap=c / gap))
        gd.append(dict(comparator=f"{ea[0]} {ea[1]}", term="TOTAL gap (OSM minus comparator)", contribution=gap, contribution_lo95=np.percentile(gapb, 2.5),
                       contribution_hi95=np.percentile(gapb, 97.5), share_of_gap=1.0))
    rng = np.random.default_rng(20261103)
    WS = {"flat Dirichlet(1)": rng.dirichlet(np.ones(5), 10000), "centered Dirichlet(20*w)": rng.dirichlet(20 * W0n, 10000)}
    bidx = {k: rng.integers(0, A["B"], 10000) for k in WS}; ws = []
    for k, Wd in WS.items():
        (po, bo), (pt_, bt_) = BP[OSM], BP[top]
        mo, me = mpi(po[None, :], Wd), mpi(pt_[None, :], Wd); mob, meb = mpi(bo[bidx[k]], Wd), mpi(bt_[bidx[k]], Wd)
        ws.append(dict(prior=k, comparison=f"{top[1]} vs OSM segmented", share_ensemble_gt_OSM_point=float((me > mo).mean()),
                       share_ensemble_gt_OSM_with_bootstrap=float((meb > mob).mean()), median_gap_point=float(np.median(me - mo)),
                       gap_q05_point=float(np.quantile(me - mo, .05)), gap_q95_point=float(np.quantile(me - mo, .95))))
    return pd.DataFrame(gd), pd.DataFrame(ws), ext_max


NAMEROW = lambda e, a: "ensemble" if e == "ensemble" and a in ENS else ("ensemble sensitivity" if e == "ensemble" else None)  # noqa: E731


def main():
    REL.mkdir(parents=True, exist_ok=True)
    A = load("a"); Sx = load("s"); H = A["H"].copy(); acc = {}
    # -------------------------------------------------------------------- switch off: MPI v2.1 reproduced
    za, zm = np.load(W / "draws_a.npz"), np.load(R / "mpi21/work/draws_a.npz")
    acc["draws_equal_mpi21"] = bool(set(za.files) == set(zm.files) and all(np.array_equal(za[k], zm[k], equal_nan=za[k].dtype.kind == "f") for k in za.files))
    H21, _ = M2.score_all2(A["D2"], A["BK21"], M2.hv_from(M2.harvest_v2(CFG, [])[0]), A["B"], M21.opts())
    m21 = pd.read_csv(R / "mpi21/release/mpi21_scores.csv").set_index(["engine", "arm"]); h21 = H21.set_index(["engine", "arm"]).loc[m21.index]
    num = [c for c in COLS if c in m21 and m21[c].dtype.kind == "f"]
    x, y = h21[num].values.astype(float), m21[num].values
    acc["switch_off_vs_mpi21_release"] = dict(max_rel_diff_6sig=float(np.nanmax(np.abs(x - y) / np.maximum(1e-9, np.abs(y)))), nan_pattern_equal=bool((np.isnan(x) == np.isnan(y)).all()))
    rel21 = W / "rel21_repro"; M21.build("a", CFG, W, rel21)
    acc["switch_off_mpi21_tables_byte_identical"] = {f: filecmp.cmp(rel21 / f, R / "mpi21/release" / f, shallow=False) for f in M21.TABLES}
    # also: the v2.2 table with only the new components off (no J, no K keys, c2var a1b) equals the v2.1 rows
    o = opts22("a1b"); o["rows"] = M2.BASE + M2.NEW
    H21b, _ = M2.score_all2(A["D2"], A["BK21"], A["HV"], A["B"], o); h = H21b.set_index(["engine", "arm"]).loc[m21.index]
    acc["switch_off_via_v22_options_max_abs_diff_vs_rescore"] = float(np.nanmax(np.abs(h[["MPI", "MPI_lo95", "MPI_hi95"] + PIL].values.astype(float)
                                                                                   - H21.set_index(["engine", "arm"]).loc[m21.index][["MPI", "MPI_lo95", "MPI_hi95"] + PIL].values.astype(float))))
    for f in ("mpi22_a_checks.json", "complete_a_checks.json"):
        acc[f] = json.loads((W / f).read_text())
    # -------------------------------------------------------------------- row shuffle
    ea_, es_ = np.load(W / "mpi22_a.npz"), np.load(W / "mpi22_s.npz"); ja, js = np.load(W / "complete_a.npz"), np.load(W / "complete_s.npz")
    cols_n = PIL + ["MPI", "MPI_lo95", "MPI_hi95", "coverage"]
    Hs = Sx["H"].set_index(["engine", "arm"]).loc[H.set_index(["engine", "arm"]).index]
    acc["row_shuffle"] = dict(mpi22_npz_max_abs_diff=max(float(np.nanmax(np.abs(ea_[k] - es_[k]))) for k in ea_.files if ea_[k].dtype.kind == "f"),
                              complete_npz_max_abs_diff=max(float(np.nanmax(np.abs(ja[k] - js[k]))) for k in ja.files if ja[k].dtype.kind == "f"),
                              table_max_abs_diff=float(np.nanmax(np.abs(H[cols_n].values.astype(float) - Hs[cols_n].values.astype(float)))),
                              bakuzis_equal=all(all((A["BKe"][k][t] == Sx["BKe"][k][t]) or (np.isnan(A["BKe"][k][t]) and np.isnan(Sx["BKe"][k][t])) for t in A["BKe"][k]) for k in A["BKe"]))
    acc["row_shuffle"]["passed"] = bool(acc["row_shuffle"]["table_max_abs_diff"] < 1e-9 and acc["row_shuffle"]["mpi22_npz_max_abs_diff"] < 1e-9
                                        and acc["row_shuffle"]["complete_npz_max_abs_diff"] < 1e-9 and acc["row_shuffle"]["bakuzis_equal"])
    # -------------------------------------------------------------------- P(rank 1) views
    t1 = [(e, a) for e, a, t, g in zip(H.engine, H.arm, H.tier, H.row_group) if g == "v1 engine arm" and t == 1]
    allv1 = [ea for ea in V1 if np.isfinite(H.set_index(["engine", "arm"]).loc[ea, "MPI"])]
    ensr = [("ensemble", e) for e in HEAD]
    p_all = prank(H, allv1); p_we = prank(H, t1 + ensr)
    H["P_rank1_all_engines"] = [p_all.get((e, a), np.nan) for e, a in zip(H.engine, H.arm)]
    H["P_rank1_with_ensembles"] = [p_we.get((e, a), np.nan) for e, a in zip(H.engine, H.arm)]
    H["P_rank1_alone_vs_tier1"] = [prank(H, t1 + [(e, a)])[(e, a)] if e == "ensemble" and t == 1 else np.nan for e, a, t in zip(H.engine, H.arm, H.tier)]
    H.loc[H.engine == "ensemble", "row_group"] = [NAMEROW(e, a) for e, a in zip(H.engine[H.engine == "ensemble"], H.arm[H.engine == "ensemble"])]
    mT1 = H[(H.row_group == "v1 engine arm") & (H.tier == 1)].MPI
    for i in H.index[H.engine == "ensemble"]:
        H.loc[i, "rank_vs_base"] = 1 + int((mT1 > H.loc[i, "MPI"]).sum()); H.loc[i, "P_rank1_all_rows"] = np.nan
    order = {"v1 engine arm": 0, "ensemble": 1, "ensemble sensitivity": 2, "recalibrated / variant arm": 3}
    Hs_ = H.assign(_g=H.row_group.map(order)).sort_values(["_g", "tier", "MPI"], ascending=[True, True, False])
    note = {("fia_curves", "hybrid_fits"): "pillar coverage 0.50 (P1, P2): tier 2, score on evaluable pillars"}
    Hs_["row_note"] = [note.get((e, a), M2.ROWNOTE.get((e, a), "members: " + ",".join(".".join(ORIG[k]) for k in (ENS.get(a) or ENS[SENS[a][0]])) if e == "ensemble" else ""))
                       for e, a in zip(Hs_.engine, Hs_.arm)]
    out_cols = COLS + ["P_rank1_all_engines", "P_rank1_with_ensembles", "P_rank1_alone_vs_tier1", "row_note"]
    Hs_[out_cols].to_csv(REL / "mpi22_scores.csv", index=False, float_format="%.6g")
    # -------------------------------------------------------------------- sensitivities
    S = []
    for nm, o in (("headline", opts22()), ("C2_full_support", opts22("a1b"))):
        T, _ = M2.score_all2(A["D22"], A["BK"], A["HV"], A["B"], o)
        for r in T.itertuples():
            S.append(dict(alternative=nm, engine=r.engine, arm=r.arm, MPI=r.MPI, MPI_lo95=r.MPI_lo95, MPI_hi95=r.MPI_hi95, coverage=r.coverage, tier=r.tier,
                          grade=r.grade, P1=r.P1, P2=r.P2, P3=r.P3, P4=r.P4, P5=r.P5))
    pd.DataFrame(S).to_csv(REL / "sensitivity.csv", index=False, float_format="%.6g")
    # -------------------------------------------------------------------- details, ratios, coverage
    new = set(zip(H.engine, H.arm))
    det = A["det"].assign(domain="", variant="headline"); ex = []
    for (e, a, mode), v in sorted(A["BKe"].items()):
        if e == "ensemble":
            ex.append(dict(engine=e, arm=a, pillar="P3", pillar_name="Biological realism (averaged lines of members with scored P3)", evaluated=v["coverage"] >= C.P3_MIN_COV,
                           input_value=v["realism"], input_kind="realism share passed", points=100 * v["realism"],
                           basis=f"{mode}; evaluated {v['evaluated']}, not evaluated {v['total'] - v['evaluated']}, of {v['total']}, passed {v['passed']}", source="mpi22/work/bk_a"))
    for (e, a, y), v in sorted(A["HV"].items()):
        if e == "ensemble":
            r_ = A["HVt"][(A["HVt"].engine == e) & (A["HVt"].arm == a)].set_index("scenario")
            ex.append(dict(engine=e, arm=a, pillar="P4", pillar_name=f"Harvest sensitivity {y}", evaluated=np.isfinite(v["rho"]), input_value=v["rho"], input_kind="Spearman rho",
                           points=100 * (1 - v["rho"]) / 2, basis="member mean per scenario; removals " + ", ".join(f"{s} {r_.loc[s, f'cum_removals_{y}_TgC']:.4g}" for s in SCEN),
                           source="mpi2.harvest_v2 member rows"))
    rat = pd.concat([pd.read_csv(W / "mpi22_a_ratios.csv"), pd.read_csv(W / "complete_a_ratios.csv").assign(source="track J hook")], ignore_index=True)
    for r in rat.itertuples():
        ex.append(dict(engine=r.engine, arm=r.arm, pillar="P2" if r.component == "C3" else ("P5" if r.component == "C4bfm" else "P1"), domain=r.domain,
                       pillar_name=f"component {r.component} {r.quantity} ({r.variant})", evaluated=np.isfinite(r.ratio), input_value=r.ratio, input_kind="model/FIA ratio",
                       points=np.nan, basis=f"95% {r.ratio_lo95:.4g} to {r.ratio_hi95:.4g}; units {r.units}; {r.note}", source="score.py --mpi22-ext / --complete-ext"))
    pd.concat([det, pd.DataFrame(ex).assign(variant="detail")], ignore_index=True).to_csv(REL / "pillar_details.csv", index=False, float_format="%.6g")
    rat[rat.domain == "statewide"].to_csv(REL / "component_ratios_statewide.csv", index=False, float_format="%.6g")
    rat.to_csv(REL / "component_ratios_by_domain.csv", index=False, float_format="%.6g")
    cv = pd.concat([pd.read_csv(W / "mpi22_a_coverage.csv"), pd.read_csv(W / "complete_a_coverage.csv").assign(source="track J hook")], ignore_index=True)
    p3 = pd.read_csv(W / "bk_a/p3_coverage.csv")
    cv = pd.concat([cv, pd.DataFrame([dict(component="P3", row=f"ensemble.{r.ensemble}", item=f"grid cells of P3 members ({r.p3_members}); not in P3: {r.members_without_scored_p3}",
                                           n=r.cells, of=881) for r in p3.itertuples()])], ignore_index=True)
    cv.to_csv(REL / "coverage.csv", index=False)
    # -------------------------------------------------------------------- K4 stress
    he = H[H.engine == "ensemble"]; he = he[he.arm.isin(HEAD)]; top = ("ensemble", he.sort_values("MPI", ascending=False).arm.iloc[0])
    GD, WS, ext_max = stress(A, top)
    GD.to_csv(REL / "stress_gap_decomposition.csv", index=False, float_format="%.4f"); WS.to_csv(REL / "stress_weight_space.csv", index=False, float_format="%.4f")
    acc["stress"] = dict(top_ensemble=top[1], pillar_extraction_max_diff=ext_max)
    import score
    acc["leak_scan"] = score.leak_scan(REL, R, (__import__("os").environ.get("PME_HOME", __import__("os").path.expanduser("~/perseus_me")) + "/pairs"))
    (REL / "acceptance.json").write_text(json.dumps(acc, indent=1, default=float))
    pd.set_option("display.width", 250)
    print(json.dumps({k: v for k, v in acc.items() if not k.endswith("checks.json")}, indent=1, default=float)[:3000])
    print(Hs_[["row_group", "engine", "arm", "MPI", "MPI_lo95", "MPI_hi95", "grade", "coverage", "tier", "P_rank1", "P_rank1_all_engines", "P_rank1_with_ensembles"]].to_string(float_format=lambda v: f"{v:.3g}"))
    print(GD.to_string(float_format=lambda v: f"{v:.2f}")); print(WS.to_string())


if __name__ == "__main__":
    main()
