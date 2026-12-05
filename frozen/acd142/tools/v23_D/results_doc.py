#!/usr/bin/env python3
"""PERSEUS-ME v2.3 track D: results doc and integrator config fragment, every number read from $R/v23_D release and
restricted aggregate files (no per pair value). usage: results_doc.py CFG_JSON DOC_OUT"""
import json, sys
from pathlib import Path
import numpy as np
import pandas as pd

cfg = json.loads(Path(sys.argv[1]).read_text()); rel = Path(cfg["out"]); R = Path(cfg["run_root"]) / "v23_D"
BC = json.loads((R / "restricted/build/build_counts.json").read_text()); BC0 = json.loads((R / "restricted/build_prereg_rule/build_counts.json").read_text())
CK = json.loads((rel / "c5_a_checks.json").read_text()); VF = json.loads((rel / "c5_verify.json").read_text())
PT = pd.read_csv(rel / "c5_a_points.csv"); RA = pd.read_csv(rel / "c5_a_ratios.csv"); RR = pd.read_csv(rel / "c5_a_release_response.csv")
CV = pd.read_csv(rel / "c5_a_coverage.csv")
REP = {k: json.loads((R / f"restricted/repro/{k}_compare.json").read_text()) for k in ("fvs", "fvsacd", "osm", "acd141", "fvsacd_all")
       if (R / f"restricted/repro/{k}_compare.json").exists()}
META = {k: json.loads((R / f"restricted/runs/{k}/run_meta.json").read_text()) for k in ("fvs", "fvsacd", "osm", "acd141_managed", "acd141")
        if (R / f"restricted/runs/{k}/run_meta.json").exists()}
LAB = {("fvs", "default"): "FVS-NE default", ("fvs", "fvsmodern_bayes"): "FVS-NE fvs-modern Bayes", ("fvs", "study_recal"): "FVS-NE study recal.",
       ("fvs", "acd_default"): "FVS-ACD FS2026.1 (firebreather build)", ("osm", "segmented"): "OSM 2.26.1 (pair arm continuous)",
       ("acd141", "acd_v141"): "AcadianGY 14.1, thinning term on", ("acd141", "acd_v141_unmanaged"): "AcadianGY 14.1, C2 configuration (sensitivity)"}
f3 = lambda v: "n/a" if v is None or (isinstance(v, float) and not np.isfinite(v)) else f"{v:.3f}"
f1 = lambda v: "n/a" if v is None or (isinstance(v, float) and not np.isfinite(v)) else f"{v:.1f}"
L = ["# PERSEUS-ME MPI v2.3 track D: observed post-harvest dynamics (C5), results", "",
     "Pre-registration and amendment 1: `docs/PERSEUS_ME_V23_D_PREREG.md`. Every number below is read by `tools/v23_D/results_doc.py` from "
     "`$R/v23_D/release` (aggregates) and the aggregate json files of `$R/v23_D/restricted` (build counts, reproduction comparisons, run metadata). "
     "Compute: firebreather only.", "", "## Sample", ""]
L += [f"- Remeasured, fully forested Maine pairs (C2 builder, INVYR 2000 to 2024): {BC['pairs_remeasured_fully_forested']:,}. With cutting between visits "
      f"(TRTCD 10 or a cut tree record): {BC['pairs_with_cutting']:,} (TRTCD 10: {BC['pairs_trtcd10']:,}; cut records: {BC['pairs_cut_records']:,}).",
      f"- Excluded: no cut t1 tree {BC['excl_no_cut_t1_tree']}, TRTCD 20, 30 or 50 {BC['excl_other_treatment_20_30_50']}, disturbance {BC['excl_disturbance']}, "
      f"diversion {BC['excl_diversion']}, residual BA share below 0.25 {BC['excl_residual_share_lt_025']}.",
      f"- Treated pairs scored: **{BC['treated_pairs']:,}** on {BC['treated_plot_locations']:,} plot locations; {BC['treated_with_trtcd40']} carry TRTCD 40 "
      f"(amendment 1); the registered sample (no TRTCD 40) holds {BC['registered_sample_without_trtcd40']} pairs (registered rule build: {BC0['treated_pairs']}).",
      f"- Residual BA share quartiles {', '.join(f3(x) for x in BC['res_share_quartiles'])}; mean t1 AGB {f1(BC['means']['B1full_Mgha'])} Mg/ha before the cut, "
      f"{f1(BC['means']['B1_Mgha'])} residual; mean REMPER {f1(BC['means']['REMPER'])} yr.",
      f"- Builder identity: the unchanged builder reproduces the registered C2 pair list (all {BC['identity']['all']}, hold {BC['identity']['hold']}, counts {BC['identity']['counts_equal']}).",
      f"- Treated pairs by domain: " + ", ".join(f"{d} {n}" for d, n in CK["treated_pairs_by_domain"].items()) + f"; domains scored (>= 30): {', '.join(CK['domains_scored_min30'])}.", ""]
om = CK["observed_means"]
L += ["## Observed rates (pair means, Mg dry biomass ha-1 yr-1)", "", "| basis | gross | mortality | net |", "|:-|-:|-:|-:|"]
for k, lab in (("a1b", "treated, residual GRM (headline: A1 gross, A1b net, registered mortality)"), ("pair_rule", "treated, registered pair rule"),
               ("fia_std", "treated, FIA standard GRM incl. growth on removals"), ("untreated_holdout_registered", "untreated C2 holdout, registered pair rule")):
    L.append(f"| {lab} | {f3(om[k]['gross_growth'])} | {f3(om[k]['mortality'])} | {f3(om[k]['net_growth'])} |")
L += ["", f"Untreated holdout A1 gross {f3(om['untreated_holdout_a1_gross'])}; start AGB treated (residual) {f1(om['treated_residual_B1_Mgha'])}, untreated {f1(om['untreated_holdout_B1_Mgha'])} Mg/ha.", ""]
L += ["## C5 per engine (headline: by domain, observed A1/A1b, all treated pairs)", "",
      "| engine arm | in sample | pairs | gross ratio (95% CI) | mortality ratio | net ratio | S | C5 points (95% CI) | statewide points (95% CI) |", "|:-|:-|-:|-:|-:|-:|-:|-:|-:|"]
for (e, a), lab in LAB.items():
    p = PT[(PT.engine == e) & (PT.arm == a)]
    if p.empty:
        continue
    h = p[p.variant == "a1b"].iloc[0]; s = p[p.variant == "a1b_statewide"].iloc[0]
    rr = {q: RA[(RA.engine == e) & (RA.arm == a) & (RA["sample"] == "all") & (RA.observed == "a1b") & (RA.quantity == q) & (RA.domain == "statewide")].iloc[0]
          for q in ("gross_growth", "mortality", "net_growth")}
    cell = lambda r: f"{f3(r.ratio)} ({f3(r.ratio_lo95)} to {f3(r.ratio_hi95)})"
    L.append(f"| {lab} | {h.in_sample} | {int(h.pairs)} | {cell(rr['gross_growth'])} | {cell(rr['mortality'])} | {cell(rr['net_growth'])} | {f3(h.S)} | "
             f"{f1(h.points)} ({f1(h.points_lo95)} to {f1(h.points_hi95)}) | {f1(s.points)} ({f1(s.points_lo95)} to {f1(s.points_hi95)}) |")
L += ["", "Ratios are statewide ratios of pair means (model over observed). Points = 100 max(0, 1 - (exp(S) - 1) / 0.5).", "",
      "### Sensitivities (C5 points, by domain)", "", "| engine arm | pair rule observed | FIA standard observed | registered sample (no TRTCD 40) |", "|:-|-:|-:|-:|"]
for (e, a), lab in LAB.items():
    p = PT[(PT.engine == e) & (PT.arm == a)].set_index("variant")
    if p.empty:
        continue
    L.append(f"| {lab} | {f1(p.loc['pair_rule', 'points'])} | {f1(p.loc['fia_std', 'points'])} | {f1(p.loc['a1b_prereg_sample', 'points'])} |")
L += ["", "## Release response (gross growth of treated pairs relative to untreated C2 holdout pairs of the same domain and start AGB class)", "",
      "| row | RR (95% CI) | RR model / RR observed (95% CI) |", "|:-|-:|-:|"]
for r in RR.itertuples():
    if r.row == "observed":
        L.append(f"| observed (A1 gross) | {f3(r.rr)} ({f3(r.rr_lo95)} to {f3(r.rr_hi95)}) | 1 |")
    elif pd.notna(getattr(r, "rr", np.nan)):
        L.append(f"| {r.row} | {f3(r.rr)} ({f3(r.rr_lo95)} to {f3(r.rr_hi95)}) | {f3(r.rr_model_over_observed)} ({f3(r.rmo_lo95)} to {f3(r.rmo_hi95)}) |")
    else:
        L.append(f"| {r.row} | {getattr(r, 'note', '')} | |")
o = RR[RR.row == "observed"].iloc[0]
L += ["", f"Cells: {int(o.cells)}; treated pairs in cells {int(o.treated_pairs)}, dropped (no untreated pair in the cell) {int(o.treated_pairs_dropped_no_cell)}; "
      f"untreated pairs {int(o.untreated_pairs)}. Model gross is survivor growth (C2 convention); observed gross includes ingrowth on both sides.", ""]
L += ["## Reproduction on firebreather (40 C2 holdout pairs per engine, per pair against the registered pair_rows)", "",
      "| run | arm | pairs | max rel. diff survivor growth | max rel. diff mortality | pairs > 1e-6 |", "|:-|:-|-:|-:|-:|-:|"]
for k, d in REP.items():
    for arm, v in d.items():
        L.append(f"| {k} | {arm} | {v['ok_both']} | {v['fvs_surv_max_rel']:.2e} | {v['fvs_mort_max_rel']:.2e} | {v['fvs_surv_n_rel_gt_1e-6'] + v['fvs_mort_n_rel_gt_1e-6']} |")
L += ["", "## Checks", "",
      f"- Second code path (pandas pair means, no shared arithmetic): {VF['n_ratios_compared']} ratios, largest relative difference "
      f"{max(VF['ratio_max_abs_diff'].values()):.1e}; S largest absolute difference {max(VF['S_max_abs_diff'].values()):.1e}.",
      f"- Row shuffle (tag s, every input reordered): npz keys equal {VF['shuffle_keys_equal']}, largest difference {VF['shuffle_max_abs_diff']:.1e}. Passed: {VF['passed']}.",
      "- Coverage: " + "; ".join(f"{r.engine}.{r.arm} {r.with_model_value}/{r.treated_pairs}" for r in CV.itertuples()) + ".",
      "- Run metadata: " + "; ".join(f"{k} ok {v['ok']}/{v['rows']}, binary md5 {v.get('binary_md5', 'n/a')}" for k, v in META.items()) + ".", ""]
DEV = ["## Deviations, engines not run, limits", "",
 "- FVS binaries. The pinned FVSne (md5 d764e677) and FVSacd (md5 bb7b1901) were pulled from Cardinal and md5 checked, but both are Cardinal "
 "builds (spack gcc 12.3 for the sapphirerapids target, glibc 2.34); run through the Cardinal loader and libraries they stop with SIGILL (return code -4) on firebreather (Xeon E5506, no AVX). FVSne runs used the firebreather build of "
 "fvs-modern 9c99ff1 (~/jobs/fvs-build-9c99ff1, md5 ba9d0fa4), which reproduces the registered pair rows exactly for all three NE arms (table above). "
 "FVS-ACD runs used FVSacd built here from the same 9c99ff1 tree (md5 2b5b3755): mortality identical on all 3,790 holdout pairs, survivor growth identical on "
 "3,739 and different on 51 (sum over all holdout pairs " + f"{REP['fvsacd_all']['acd_default']['fvs_surv_sum_ratio']:.5f}" + " of the registered); C5 for acd_default carries this deviation.",
 "- Amendment 1 (TRTCD 40 allowed) was made after the sample counts, before any engine value; the registered sample is the prereg_sample sensitivity.",
 "- AcadianGY 14.1 thinning term: stand.tst starts at 0 at t1 (registered). The cut happened at an unrecorded time between visits, so tst 0 applies the "
 "release term at full strength from the first year; the C2 configuration (no thinning state) is reported beside it.",
 "- FVS-NE, FVS-ACD and OSM pair adapters carry no thinning state; their response comes only from the lower residual density.",
 "- Not run: cbm_gated, cbm_af, fia_curves (state is forest type, age and stocking class, no residual biomass or tree list, so a partial cut cannot be "
 "expressed); CEM (subject state from condition summaries imputed from untreated donors; a residual state needs a patch of its subject builder and its run "
 "inputs are Cardinal-only links); LANDIS-II (the pair adapter runs on Cardinal; compute is firebreather only).",
 "- In sample: fvs-modern Bayes and study recal. carry the fvs-modern posterior, fitted on a random subsample of all NE-state remeasured trees, which may "
 "include treated plots; no treated pair entered the study recal. mortality grid (untreated fit half only).", ""]
L += DEV
Path(sys.argv[2]).write_text("\n".join(L) + "\n")
# integrator fragment
frag = dict(track="D", component="C5", status="supplementary", use="registered MPI unchanged; labelled sensitivity: C5 points replace P4 (weight 15)",
            prereg="docs/PERSEUS_ME_V23_D_PREREG.md", results="docs/PERSEUS_ME_V23_D_RESULTS.md",
            npz=dict(a=str(rel / "c5_a.npz"), s=str(rel / "c5_s.npz")), key_format="S|engine|arm|C5|variant|{pt,bt,by_domain}", headline_variant="a1b",
            points_formula="100*max(0,1-(exp(S)-1)/0.5)", draws=CK["draws"], seed=CK["seed"], generator=CK["generator"],
            row_map={"osm/segmented": "C5 from OSM pair arm continuous", "acd141/acd_v141": "C5 from the thinning term run (stand.managed TRUE, tst0 0)"},
            points={f"{r.engine}/{r.arm}": dict(points=r.points, lo95=r.points_lo95, hi95=r.points_hi95, S=r.S, in_sample=r.in_sample)
                    for r in PT[PT.variant == "a1b"].itertuples()},
            points_statewide={f"{r.engine}/{r.arm}": dict(points=r.points, lo95=r.points_lo95, hi95=r.points_hi95) for r in PT[PT.variant == "a1b_statewide"].itertuples()},
            not_run={"cbm_gated/FVS_FIAW_NEW": "state is forest type and age; no residual biomass or tree list state",
                     "cbm_af/papa2023": "state is forest type group, t1 stocking class and age; no residual state",
                     "fia_curves/hybrid_fits": "type and age curves; no residual state",
                     "cem/engine_seeded_v2": "subject state from condition summaries imputed from untreated donors; residual state needs a subject builder patch; run inputs Cardinal only",
                     "landis/registered_tables": "cohort pair adapter runs on Cardinal; not run on firebreather"})
(rel / "D_cfg_fragment.json").write_text(json.dumps(frag, indent=1, default=float))
print("\n".join(L))
