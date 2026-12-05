#!/usr/bin/env python3
"""MPI v2 results tables (docs/PERSEUS_ME_MPI2_PLAN.md section 7): renders markdown tables from the release files so that
every number in docs/PERSEUS_ME_MPI2_RESULTS.md is read from a file. Usage: results_doc.py RELEASE_DIR SCEN_DIR > tables.md"""
import json, sys
from pathlib import Path
import numpy as np
import pandas as pd

rel = Path(sys.argv[1]); scen = Path(sys.argv[2])
sys.path.insert(0, str(Path(__file__).resolve().parent)); import calib  # noqa: E402
NAME = {("fvs", "default"): "FVS-NE default", ("fvs", "fvsmodern_bayes"): "FVS-NE fvs-modern", ("fvs", "study_recal"): "FVS-NE study recal.",
        ("fvs", "acd_default"): "FVS-ACD FS2026.1", ("acd141", "acd_v141"): "AcadianGY 14.1 (csi 14 m)", ("osm", "segmented"): "OSM 2.26.1",
        ("cem", "engine_seeded_v2"): "CEM imputation", ("cbm_gated", "FVS_FIAW_NEW"): "CBM gated", ("cbm_af", "papa2023"): "CBM American Forests",
        ("landis", "registered_tables"): "LANDIS-II", ("fia_curves", "hybrid_fits"): "FIA carbon curves",
        ("osm", "segmented_mortcal"): "OSM, mortality x 0.8807", ("acd141", "acd_v141_mortcal"): "AcadianGY 14.1, mortality x 0.6368",
        ("fvs", "default_growcal"): "FVS-NE default, BAIMULT 0.8985", ("acd141", "acd_v141site"): "AcadianGY 14.1, plot site + thinning"}
nm = lambda e, a: NAME.get((e, a), f"{e} {a}")  # noqa: E731
f0 = lambda v: "not scored" if not np.isfinite(v) else f"{v:.1f}"  # noqa: E731


def md(rows, head, al):
    out = ["| " + " | ".join(head) + " |", "|" + "|".join(al) + "|"]
    out += ["| " + " | ".join(str(x) for x in r) + " |" for r in rows]
    return "\n".join(out)


T = pd.read_csv(rel / "mpi2_scores.csv")
print("### MPI v2 (headline)\n")
rows = []
for r in T.itertuples():
    pr = f"{r.P_rank1:.3f}" if np.isfinite(r.P_rank1) else (f"n/a (with all rows {r.P_rank1_all_rows:.3f})" if np.isfinite(r.P_rank1_all_rows) else "n/a")
    rk = f"{int(r.rank_in_tier)}" if np.isfinite(r.rank_in_tier) else (f"({int(r.rank_vs_base)} vs v1 rows)" if np.isfinite(r.rank_vs_base) else "")
    rows.append([nm(r.engine, r.arm), "v1" if r.row_group == "v1 engine arm" else "new", f0(r.P1), f0(r.P2), f0(r.P3), f0(r.P4), f0(r.P5),
                 (f"not scored (one pillar; computed {r.MPI:.1f})" if (r.engine, r.arm) == ("fia_curves", "hybrid_fits") else
                  f"{r.MPI:.1f} ({r.MPI_lo95:.1f} to {r.MPI_hi95:.1f})" if np.isfinite(r.MPI) else "not scored"),
                 r.grade, r.tier, rk, pr, f"{r.coverage:.2f}"])
print(md(rows, ["Row", "Group", "P1 accuracy", "P2 hindcast", "P3 realism", "P4 harvest", "P5 projection", "MPI (95% CI)", "Grade", "Tier",
                "Rank in tier", "P(rank 1)", "Coverage"], [":-"] * 2 + ["-:"] * 6 + [":-", "-:", "-:", "-:", "-:"]))
print("\nPillar notes (mpi2_scores.csv notes):\n")
for r in T.itertuples():
    if isinstance(r.notes, str) and r.notes:
        print(f"- {nm(r.engine, r.arm)}: {r.notes}.")

CH = pd.read_csv(rel / "v1_v2_changes.csv")
print("\n### v1 to v2 changes (v1_v2_changes.csv)\n")
rows = []
for r in CH.itertuples():
    if np.isfinite(r.MPI_v1):
        rows.append([nm(r.engine, r.arm), f"{r.MPI_v1:.1f}", f"{r.MPI_v2:.1f}", f"{r.MPI_change:+.1f}", f"{r.grade_v1} to {r.grade_v2}",
                     f"{int(r.tier_v1)} to {int(r.tier_v2)}", f"{int(r.rank_in_tier_v1)} to {int(r.rank_in_tier_v2)}", r.reasons])
print(md(rows, ["Row", "MPI v1", "MPI v2", "Change", "Grade", "Tier", "Rank in tier", "Reasons (pillar points v1 to v2)"],
         [":-", "-:", "-:", "-:", ":-", ":-", ":-", ":-"]))

A = pd.read_csv(rel / "a1_pairs.csv")
print("\n### Amendment A1: holdout pair gross growth ratio before and after (a1_pairs.csv)\n")
rows = []
RG, AG = "registered pair rule gross", "A1 GRM gross"
for _, d in A.iterrows():
    rows.append([nm(d.engine, d.arm), int(d.pairs), f"{d.model_gross_mgha:.3f}", f"{d['observed_gross_mgha|' + RG]:.3f}", f"{d['observed_gross_mgha|' + AG]:.3f}",
                 f"{d['ratio|' + RG]:.3f} ({d['ratio_lo95|' + RG]:.3f} to {d['ratio_hi95|' + RG]:.3f})",
                 f"{d['ratio|' + AG]:.3f} ({d['ratio_lo95|' + AG]:.3f} to {d['ratio_hi95|' + AG]:.3f})",
                 int(d.pairs_fallback), "yes (excluded from headline)" if d.in_sample else "no"])
print(md(rows, ["Row", "Pairs", "Model gross (Mg/ha/yr)", "Observed, pair rule", "Observed, A1 GRM", "Ratio, pair rule (95% CI)", "Ratio, A1 (95% CI)",
                "A1 fallbacks", "In sample"], [":-"] + ["-:"] * 7 + [":-"]))

S = pd.read_csv(rel / "sensitivity.csv")
print("\n### Sensitivity of the ranking (sensitivity.csv)\n")
rows = []
for alt, g in S.groupby("alternative", sort=False):
    t1 = g[(g.row_group == "v1 engine arm") & (g.tier == 1)].sort_values("MPI", ascending=False)
    top = t1.iloc[0] if len(t1) else None
    rows.append([alt, f"{g.kendall_tau_v1_rows.iloc[0]:.3f}", f"{g.kendall_tau_all_rows.iloc[0]:.3f}", f"{g.kendall_tau_tier1_v1_rows.iloc[0]:.3f}",
                 f"{nm(top.engine, top.arm)} {top.MPI:.1f}" if top is not None else "", ", ".join(nm(e, a) for e, a in zip(t1.engine, t1.arm))])
print(md(rows, ["Alternative", "Kendall tau, v1 rows", "Kendall tau, all rows", "Kendall tau, tier 1 v1 rows", "Top tier 1 v1 row (MPI)",
                "Tier 1 v1 order"], [":-", "-:", "-:", "-:", ":-", ":-"]))

print("\n### Calibration of the recalibrated arms' bau_fia_matched (mpi2/scen, tools/mpi2/calib.py)\n")
rows = []
for eng, arm, sub in (("fvs", "default_growcal", "raw"), ("osm", "segmented_mortcal", "scenarios"), ("acd141", "acd_v141_mortcal", "scenarios")):
    for tag in ("pilot", "first", "c1"):
        d = scen / f"{eng}_{tag}" / sub
        if (d / "scenario_removals.csv").exists():
            s = calib.share(d).get(arm)
            meta = d / "scenario_meta.json" if (d / "scenario_meta.json").exists() and eng == "fvs" else d.parent / "engine_meta.json"
            m = json.loads(meta.read_text()) if meta.exists() else {}
            fm = m.get("fia_matched") or (m.get("harvest_plan_by_regime") or {}).get("bau_fia_matched") or {}
            kr = fm.get("kr"); kr = kr.get(arm) if isinstance(kr, dict) else kr
            rows.append([nm(eng, arm), tag, f"{kr}", f"{100 * s['share']:.4f}", f"{100 * (s['share'] / calib.TARGET - 1):+.2f}",
                         "yes" if calib.LO <= s["share"] <= calib.HI else "no"])
print(md(rows, ["Row", "Run", "k_r", "Window share (%/yr)", "Off R* (%)", "Inside FIA interval"], [":-", ":-", "-:", "-:", "-:", ":-"]))

acc = json.loads((rel / "acceptance.json").read_text())
print("\n### Acceptance (acceptance.json)\n")
print(f"- (a) v1 release byte identical (composite.run on this branch): {acc['a_v1_release_byte_identical']}.")
print(f"- (a) T4 draws of every v1 component unchanged by the hook: {acc['a_v1_draws_unchanged_by_hook']['passed']} "
      f"({acc['a_v1_draws_unchanged_by_hook']['v1_keys']} arrays compared).")
print(f"- (a) v2 scorer in v1 mode equals composite.score_all for the v1 headline and its 13 alternatives: {acc['a_v2_scorer_in_v1_mode']['passed']} "
      f"(largest absolute difference {max(v['max_abs_diff'] for v in acc['a_v2_scorer_in_v1_mode']['alternatives'].values())}).")
b = acc["b_a1_trackD"]
print(f"- (b) A1 on the {b['trackD_plots']} pair plots of the 232403 GRM evaluation: mean GRM gross {b['ours_mean_grm_gross_mgha']:.6f} against track D "
      f"{b['trackD_mean_grm_gross_mgha']:.6f} Mg/ha/yr (absolute difference {b['abs_diff_mean_mgha']:.1e}); largest per plot relative difference "
      f"{b['max_rel_diff_per_plot']:.1e}; passed {b['passed']}. A1 fallbacks: {b['pairs_fallback']} of {b['pairs_total']} pairs (none of the holdout pairs: "
      f"{acc['run_a']['a1_pairs_fallback']}).")
print(f"- (c) Bootstrap reproducible (two full runs, same seed): {acc['c_bootstrap_reproducible']}.")
print(f"- (d) Leak scan: {acc['e_leak_scan']['files_scanned']} files, {acc['e_leak_scan']['identifiers']} identifiers, hits "
      f"{len(acc['e_leak_scan']['files_with_identifier'])}, coordinate columns {len(acc['e_leak_scan']['files_with_coordinate_columns'])}; passed {acc['e_leak_scan']['passed']}.")
dd = acc["d_bakuzis_v2_vs_t6"]
diffs = {k: abs(v["t6"] - v["v2"]) for k, v in dd.items() if np.isfinite(v["t6"]) and np.isfinite(v["v2"])}
print(f"- P3 inputs, score_v2 against T6 realism: largest absolute difference outside LANDIS "
      f"{max(d for k, d in diffs.items() if not k.startswith('landis')):.2e}; LANDIS " + ", ".join(f"{k} {dd[k]['t6']:.4f} to {dd[k]['v2']:.4f}" for k in dd if k.startswith("landis")) + ".")
print("- Row arithmetic checks (run a): " + "; ".join(f"{c['check']}: {c['value']:.2e}" for c in acc["run_a"]["rows_checks"]) + ".")
hr = pd.DataFrame(acc["run_a"]["hook_repro"])
if len(hr):
    hr["rel"] = (hr.ours / hr.reference - 1).abs()
    for chk, g in hr.groupby("check"):
        v = g.rel.max() if g.reference.notna().any() and not chk.startswith("C2 registered (v1 arm)") else g.ours.max()
        print(f"- Hook check, {chk}: largest {'relative difference' if not chk.startswith('C2 registered (v1 arm)') else 'absolute difference'} {v:.2e} over {len(g)} rows.")
