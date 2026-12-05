#!/usr/bin/env python3
# lineage: source tools/mpi21/mpi21.py, original md5 076b0b40fdbaa9a250247048d5697453
# path roots, site names and scheduler ids replaced by PME_* variables or placeholders by reproduce/lineage/rewrite_frozen.py; logic otherwise unchanged; see reproduce/lineage/frozen_rewrite.tsv
"""PERSEUS-ME Model Performance Index v2.1 (docs/PERSEUS_ME_MPI21_ADDENDUM.md).

v2 (tools/mpi2/mpi2.py) with four switches: F1 C2 observed net by amendment A1b (GRM), F2 Bakuzis P3 for the recalibrated
arms, F3 acd_v141site per stand C1 and H1 P2, F4 seeded cbm_af gate C1. The T4 scorer with the extended hook runs twice
through mpi2.run_v2 (draws a and b), which also rewrites the v2 tables for acceptance (a); the v2.1 tables are built from
the same draws. Aggregates only leave the mode 700 work folder.
Usage: mpi21.py CONFIG_JSON
"""
import filecmp, json, os, sys, time
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
for p in ("tools/score", "tools/composite", "tools/mpi2"):
    sys.path.insert(0, str(ROOT / p))
import composite as C  # noqa: E402
import mpi2 as M2  # noqa: E402

R = C.R; PILLARS = C.PILLARS; SCEN = C.SCEN; BASE = M2.BASE
SITE, AF = ("acd141", "acd_v141site"), ("cbm_af", "papa2023")
BK_EXTRA = {("osm", "segmented_mortcal"): ("osm", "continuous_mortcal"), ("acd141", "acd_v141_mortcal"): ("acd141", "acd_v141_csi14_mortcal"),
            ("fvs", "default_growcal"): ("fvs", "default_growcal")}
WHY = {"F1": "C2 observed net by amendment A1b (GRM)", "F2": "Bakuzis projection of the recalibrated arm (score_v2)",
       "F3": "acd_v141site per stand gate (C1 by forest type) and H1 with plot site and thinning (P2)",
       "F4": "seeded cbm_af gate run (seed 20261103)"}
LBAC2MGHA = 0.45359237e-3 * 2.4710538
TABLES = ("mpi21_scores.csv", "pillar_details.csv", "sensitivity.csv", "v2_v21_changes.csv")


def opts(f1=True, f2=True, f3=True, f4=True):
    c1, c3 = {}, {}
    if f3:
        c1[SITE] = "f3"; c3[SITE] = "f3"
    if f4:
        c1[AF] = "seeded"
    return dict(c2var="a1b" if f1 else "a1", c1var=c1, c3var=c3, bk_extra=dict(BK_EXTRA) if f2 else {})


def build(tag, cfg, work, rel):
    npz = work / f"draws_{tag}.npz"
    D, E, Z = C.load_draws(npz); B = len(next(iter(D.values()))[1])
    rep = []
    HVt, HVt_un, af = M2.harvest_v2(cfg, rep); HV = M2.hv_from(HVt); HV_un = M2.hv_from(HVt_un)
    BK = M2.bakuzis(R / "mpi21/bakuzis_v2/release/bakuzis_scores.csv")
    i_af = af["bau_fia_matched"]["ag50"] / af["bau_fia_matched"]["ag25"]
    IFp, IFb = Z["IF2050_pt"], Z["IF2050_bt"]; Kd = len(Z["domains"])
    D2 = dict(D); D2[(AF[0], AF[1], "C4bfm", "primary")] = (float(abs(np.log(i_af / IFp[Kd]))), np.abs(np.log(i_af / IFb[:, Kd])), False)
    ON = opts()
    H, det = M2.score_all2(D2, BK, HV, B, ON)
    rel.mkdir(parents=True, exist_ok=True)
    cols = ["row_group", "engine", "arm"] + [c for p in PILLARS for c in (p, f"{p}_lo95", f"{p}_hi95")] + \
        ["coverage", "MPI", "MPI_lo95", "MPI_hi95", "grade", "tier", "tier_label", "rank_in_tier", "P_rank1", "rank_vs_base", "P_rank1_all_rows",
         "pillars_evaluated", "notes"]
    Hs = H.assign(_g=(H.row_group != "v1 engine arm").astype(int)).sort_values(["_g", "tier", "MPI"], ascending=[True, True, False])
    Hs = Hs.assign(row_note=[M2.ROWNOTE.get((e, a), "") for e, a in zip(Hs.engine, Hs.arm)])
    Hs[cols + ["row_note"]].to_csv(rel / "mpi21_scores.csv", index=False, float_format="%.6g")
    # ---- pillar details: headline pillars, then detail rows (aggregates)
    extra = []
    for (e, a, mode), v in sorted(BK.items()):
        extra.append(dict(engine=e, arm=a, pillar="P3", pillar_name="Biological realism (Bakuzis arm, score_v2, MPI v2.1 table)",
                          evaluated=v["coverage"] >= C.P3_MIN_COV, input_value=v["realism"], input_kind="realism share passed", points=100 * v["realism"],
                          basis=f"{mode}; evaluated {v['evaluated']} of {v['total']}, passed {v['passed']}, coverage {v['coverage']:.4f}",
                          source="mpi21/bakuzis_v2/release/bakuzis_scores.csv"))
    for (e, a, y), v in sorted(HV.items()):
        r_ = HVt[(HVt.engine == e) & (HVt.arm == a)].set_index("scenario")
        extra.append(dict(engine=e, arm=a, pillar="P4", pillar_name=f"Harvest sensitivity {y}", evaluated=np.isfinite(v["rho"]),
                          input_value=v["rho"], input_kind="Spearman rho", points=100 * (1 - v["rho"]) / 2 if np.isfinite(v["rho"]) else np.nan,
                          basis=f"dC per unit removed, bau_fia_matched vs no_harvest, {y}: {v['dc_bfm']:.4g}; removals {y} by scenario "
                                + ", ".join(f"{s} {r_.loc[s, f'cum_removals_{y}_TgC']:.4g}" for s in SCEN if s in r_.index), source=M2.SRC2["P4v2"]))
    t4 = pd.read_csv(work / f"t4_{tag}/scores_by_engine_domain.csv")
    sel = t4[((t4.component == "C2") & t4.variant.isin(["a1b", "a1", "primary"])) | ((t4.component == "C1") & t4.variant.isin(["f3", "seeded", "seeded_nofol", "primary"]))
             | ((t4.component == "C3") & (t4.variant == "f3"))]
    sel = sel[(sel.variant != "primary") | ((sel.engine == AF[0]) & (sel.component == "C1")) | ((sel.engine == SITE[0]) & (sel.arm == SITE[1]))]
    for r in sel.itertuples():
        extra.append(dict(engine=r.engine, arm=r.arm, pillar="P2" if r.component == "C3" else "P1", domain=r.domain_label,
                          pillar_name=f"component {r.component} {r.quantity} ({r.variant})", evaluated=np.isfinite(r.e), input_value=r.e,
                          input_kind="ln(model/FIA)", points=np.nan,
                          basis=f"model {r.model_value:.6g} vs FIA {r.fia_value:.6g} {r.unit}; e 95% {r.e_lo95:.4g} to {r.e_hi95:.4g}"
                                + (f"; {r.flags}" if isinstance(r.flags, str) and r.flags else ""), source=r.source))
    ex = json.loads((work / f"draws_{tag}_mpi2_extra.json").read_text())
    for r in ex.get("a1b", []):
        extra.append(dict(engine=r["engine"], arm=r["arm"], pillar="P1", pillar_name="C2 pair net growth ratio, statewide", domain="statewide",
                          evaluated=True, input_value=r["ratio"], input_kind="model/observed pair mean net", points=np.nan,
                          basis=f"{r['observed']}: model {r['model_net_mgha']:.5g}, observed {r['observed_net_mgha']:.5g} Mg/ha/yr, ratio {r['ratio']:.4f} "
                                f"(95% {r['ratio_lo95']:.4f} to {r['ratio_hi95']:.4f}), pairs {r['pairs']}", source=r["source"]))
    pd.concat([det.assign(domain="", variant="headline"), pd.DataFrame(extra).assign(variant="detail")], ignore_index=True)\
        .to_csv(rel / "pillar_details.csv", index=False, float_format="%.6g")
    # ---- sensitivities
    def o(**k):
        x = dict(ON); x.update(k); return x
    c1_unseeded = {k: v for k, v in ON["c1var"].items() if k != AF}
    alts = [("headline", ON, D2, HV), ("R5c_in_place_of_R5", o(p3mode="R5c"), D2, HV), ("registered_C2_gross", o(c2var="primary"), D2, HV),
            ("A1_only_C2", o(c2var="a1"), D2, HV), ("equal_weights", o(weights={p: 1.0 for p in PILLARS}), D2, HV),
            ("accuracy_floor_100pct", o(err_zero=1.00), D2, HV), ("graded_harvest_response", o(p4_graded=True), D2, HV)] + \
           [(f"drop_{p}", o(drop=p), D2, HV) for p in PILLARS] + \
           [("in_sample_included", o(insample=True), D2, HV), ("P4_at_2050", o(p4_year=2050), D2, HV), ("P5_frozen_bau", o(p5_frozen=True), D2, HV),
            ("acd141_sicond_P2_P3", o(acd_sicond=True), D2, HV), ("P1_no_foliage_correction", o(nofol=True), D2, HV),
            ("cbm_af_released_unseeded", o(c1var=c1_unseeded), D, HV_un),
            ("F1_off", opts(f1=False), D2, HV), ("F2_off", opts(f2=False), D2, HV), ("F3_off", opts(f3=False), D2, HV), ("F4_off", opts(f4=False), D2, HV),
            ("all_F_off_v2", opts(False, False, False, False), D2, HV)]
    S, AT = [], {}
    Hm = H.set_index(["engine", "arm"]).MPI; bidx = pd.MultiIndex.from_tuples(BASE)
    t1 = H[(H.tier == 1) & (H.row_group == "v1 engine arm")].set_index(["engine", "arm"]).index
    for nm, op, Dx, HVx in alts:
        A, _ = M2.score_all2(Dx, BK, HVx, B, op); AT[nm] = A; Am = A.set_index(["engine", "arm"]).MPI
        tb = C.kendall_tau_b(Hm.reindex(bidx).values, Am.reindex(bidx).values); ta = C.kendall_tau_b(Hm.values, Am.reindex(Hm.index).values)
        tt = C.kendall_tau_b(Hm.reindex(t1).values, Am.reindex(t1).values)
        for r in A.itertuples():
            S.append(dict(alternative=nm, row_group=r.row_group, engine=r.engine, arm=r.arm, MPI=r.MPI, MPI_lo95=r.MPI_lo95, MPI_hi95=r.MPI_hi95,
                          coverage=r.coverage, tier=r.tier, grade=r.grade, rank_in_tier=r.rank_in_tier, rank_all=r.rank_all, P_rank1=r.P_rank1,
                          rank_vs_base=r.rank_vs_base, kendall_tau_v1_rows=tb, kendall_tau_all_rows=ta, kendall_tau_tier1_v1_rows=tt))
    pd.DataFrame(S).to_csv(rel / "sensitivity.csv", index=False, float_format="%.6g")
    # ---- v2 to v2.1 changes (v2 = all four switches off on the same draws); reasons: the switches whose removal changes the pillar
    V2 = AT["all_F_off_v2"].set_index(["engine", "arm"]); HH = H.set_index(["engine", "arm"])
    offs = {f: AT[f"{f}_off"].set_index(["engine", "arm"]) for f in ("F1", "F2", "F3", "F4")}
    neq = lambda a, b: (np.isfinite(a) != np.isfinite(b)) or (np.isfinite(a) and abs(a - b) > 1e-9)  # noqa: E731
    CH = []
    for k in HH.index:
        a, b = V2.loc[k], HH.loc[k]; why = []
        for p in PILLARS:
            if neq(a[p], b[p]):
                fs = [f for f in offs if neq(offs[f].loc[k, p], b[p])]
                why.append(f"{p} {'n.s.' if not np.isfinite(a[p]) else f'{a[p]:.1f}'} to {'n.s.' if not np.isfinite(b[p]) else f'{b[p]:.1f}'}: "
                           + "; ".join(f"{f} {WHY[f]}" for f in fs))
        CH.append(dict(row_group=b.row_group, engine=k[0], arm=k[1], **{f"{p}_v2": a[p] for p in PILLARS}, **{f"{p}_v21": b[p] for p in PILLARS},
                       coverage_v2=a.coverage, coverage_v21=b.coverage, MPI_v2=a.MPI, MPI_v21=b.MPI, MPI_change=b.MPI - a.MPI,
                       MPI_lo95_v21=b.MPI_lo95, MPI_hi95_v21=b.MPI_hi95, grade_v2=a.grade, grade_v21=b.grade, tier_v2=a.tier, tier_v21=b.tier,
                       rank_in_tier_v2=a.rank_in_tier, rank_in_tier_v21=b.rank_in_tier, rank_vs_base_v2=a.rank_vs_base, rank_vs_base_v21=b.rank_vs_base,
                       P_rank1_v2=a.P_rank1, P_rank1_v21=b.P_rank1, P_rank1_all_rows_v2=a.P_rank1_all_rows, P_rank1_all_rows_v21=b.P_rank1_all_rows,
                       reasons=" | ".join(why) if why else "no pillar change"))
    pd.DataFrame(CH).to_csv(rel / "v2_v21_changes.csv", index=False, float_format="%.6g")
    return dict(H=H, V2=AT["all_F_off_v2"], rows_checks=rep, hook_repro=[x for x in ex.get("repro", []) if str(x.get("check", "")).startswith(("F3", "F4", "C3 statewide ratio, new"))])


def f1_check(R):
    A = pd.read_parquet(R / "mpi2/plotlevel/a1/a1_pairs.parquet"); A["pid"] = A.pair_id.astype(str).str.strip()
    O = pd.read_parquet(R / "gaterecon/restricted/obs_plot.parquet"); O = O[O.in_pairs]; O["pid"] = O.PLT_CN.astype(str).str.strip()
    m = O.merge(A[["pid", "grm_net", "has_grm"]], on="pid", how="left")
    dg = pd.read_csv(R / "gaterecon/release/diagnostics.csv")
    ref = float(dg[(dg.domain == "gate_pairs_in_grm") & (dg.item == "grm_net")].value.iloc[0])
    ours = float(m.grm_net.mean() * LBAC2MGHA)
    rel = ((m.grm_net - m.grm_net_r).abs() / m.grm_net_r.abs().where(m.grm_net_r != 0, 1.0)).max()
    out = dict(trackD_plots=len(O), matched=int(m.grm_net.notna().sum()), trackD_grm_net_mgha=ref, ours_grm_net_mgha=ours, abs_diff=abs(ours - ref),
               max_rel_diff_per_plot=float(rel), pairs_without_grm=int((~A.has_grm).sum()), pairs_total=len(A))
    out["passed"] = bool(out["matched"] == out["trackD_plots"] and out["abs_diff"] <= 1e-6 and out["max_rel_diff_per_plot"] <= 1e-9)
    return out


def main(cfgp):
    cfg = json.loads(Path(cfgp).read_text()); t0 = time.time()
    work = R / "mpi21/work"; rel = R / "mpi21/release"
    work.mkdir(parents=True, exist_ok=True); os.chmod(work, 0o700); rel.mkdir(parents=True, exist_ok=True)
    (work / "ext_cfg.json").write_text(json.dumps(cfg["ext"], indent=1))
    acc = dict(f1_a1b_trackD=f1_check(R))
    out = {}
    for tag in ("a", "b"):
        H2, _, _, _, a2, _ = M2.run_v2(tag, cfg, work, work / f"v2_rel_{tag}")
        out[tag] = build(tag, cfg, work, rel if tag == "a" else work / "rel21_b"); out[tag]["H2"] = H2; out[tag]["v2_acc"] = a2
    # (a) v2 reproduction
    v2f = ("mpi2_scores.csv", "pillar_details.csv", "sensitivity.csv", "a1_pairs.csv", "v1_v2_changes.csv")
    acc["a_v2_release_byte_identical"] = {f: filecmp.cmp(work / "v2_rel_a" / f, R / "mpi2/release" / f, shallow=False) for f in v2f}
    acc["a_v2_release_byte_identical"]["passed"] = all(acc["a_v2_release_byte_identical"].values())
    num = ["P1", "P2", "P3", "P4", "P5", "P1_lo95", "P1_hi95", "P2_lo95", "P5_hi95", "coverage", "MPI", "MPI_lo95", "MPI_hi95", "rank_in_tier",
           "P_rank1", "rank_vs_base", "P_rank1_all_rows"]
    x = out["a"]["V2"][num].values.astype(float); y = out["a"]["H2"][num].values.astype(float)
    st = ["engine", "arm", "grade", "tier_label", "pillars_evaluated", "notes"]
    acc["a_v21_all_off_equals_v2"] = dict(max_abs_diff=float(np.nanmax(np.abs(x - y))), nan_pattern_equal=bool((np.isnan(x) == np.isnan(y)).all()),
                                          strings_equal=bool((out["a"]["V2"][st].values == out["a"]["H2"][st].values).all()))
    acc["a_v21_all_off_equals_v2"]["passed"] = acc["a_v21_all_off_equals_v2"]["max_abs_diff"] == 0.0 and acc["a_v21_all_off_equals_v2"]["nan_pattern_equal"] \
        and acc["a_v21_all_off_equals_v2"]["strings_equal"]
    # (c) bootstrap reproducible
    za, zb = np.load(work / "draws_a.npz"), np.load(work / "draws_b.npz")
    same = set(za.files) == set(zb.files) and all(np.array_equal(za[k], zb[k], equal_nan=za[k].dtype.kind == "f") for k in za.files)
    files = {f: filecmp.cmp(rel / f, work / "rel21_b" / f, shallow=False) for f in TABLES}
    acc["c_bootstrap_reproducible"] = dict(draws_identical=bool(same), draw_arrays=len(za.files), files_identical=files, passed=bool(same and all(files.values())))
    for it in ("f2", "f3", "f4"):
        p = R / f"mpi21/checks_{it}.json"; acc[f"{it}_checks"] = json.loads(p.read_text()) if p.exists() else "missing"
    acc["hook_repro_new"] = out["a"]["hook_repro"]; acc["rows_checks"] = out["a"]["rows_checks"]
    import score
    acc["b_leak_scan"] = score.leak_scan(rel, R, (__import__("os").environ.get("PME_HOME", __import__("os").path.expanduser("~/perseus_me")) + "/pairs"))
    acc["wall_s"] = round(time.time() - t0, 1)
    (rel / "acceptance.json").write_text(json.dumps(acc, indent=1, default=float))
    print(json.dumps({k: v for k, v in acc.items() if k not in ("f2_checks", "f3_checks", "f4_checks", "rows_checks")}, indent=1, default=float)[:8000])
    pd.set_option("display.width", 250)
    print(out["a"]["H"].drop(columns=["_bt"]).to_string(float_format=lambda v: f"{v:.4g}"))


if __name__ == "__main__":
    main(sys.argv[1])
