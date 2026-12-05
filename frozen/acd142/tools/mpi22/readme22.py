#!/usr/bin/env python3
# lineage: source tools/mpi22/readme22.py, original md5 9934be572e16fd2e60e91775bfd94394
# path roots, site names and scheduler ids replaced by PME_* variables or placeholders by reproduce/lineage/rewrite_frozen.py; logic otherwise unchanged; see reproduce/lineage/frozen_rewrite.tsv
"""MPI v2.2: writes release/README.md from the release tables and check files. Usage: readme22.py HEAD_SHA JOBS"""
import json, sys
from pathlib import Path
import numpy as np
import pandas as pd

R = Path((__import__("os").environ.get("PME_HOME", __import__("os").path.expanduser("~/perseus_me")) + "/me_state")); G = R / "mpi22"; REL = G / "release"; W = G / "work"
f = lambda v, d=1: "n.e." if not (isinstance(v, (int, float, np.floating)) and np.isfinite(v)) else f"{v:.{d}f}"  # noqa: E731


def main(sha, jobs):
    T = pd.read_csv(REL / "mpi22_scores.csv"); acc = json.loads((REL / "acceptance.json").read_text())
    ver = json.loads((REL / "verify_second_path.json").read_text()); ori = json.loads((REL / "landis_orientation.json").read_text())
    GD = pd.read_csv(REL / "stress_gap_decomposition.csv"); WS = pd.read_csv(REL / "stress_weight_space.csv"); SE = pd.read_csv(REL / "sensitivity.csv")
    RS = pd.read_csv(REL / "component_ratios_statewide.csv"); CV = pd.read_csv(REL / "coverage.csv")
    L = []; A = L.append
    A("# PERSEUS-ME MPI v2.2 (track K)\n")
    A(f"Branch feat/perseus-me-mpi22, code head {sha}, Cardinal jobs {jobs}. Pre-registration docs/PERSEUS_ME_MPI22_PREREG.md (commit 8953681, before any v2.2 result). "
      "Inputs: track I (LANDIS, feat/perseus-me-landis 1743528) and track J (feat/perseus-me-complete d6d222f) merged. Aggregates only.\n")
    A("## What was run\n")
    A("1. `tools/score/score.py --mpi2-ext work/ext_cfg.json --complete-ext work/complete_cfg_{a,s}.json --mpi22-ext work/mpi22_cfg_{a,s}.json --dump-draws ...` "
      "(MPI v2.1 hook, track J hook, new v2.2 hook tools/mpi22/ext22.py; B = 1,000, seed 20261103; tag s shuffles every member input).\n"
      "2. `tools/mpi22/p3_22.py` and `tools/bakuzis/score_v2.R` (ensemble P3 from members with scored P3).\n"
      "3. `tools/mpi22/assemble22.py` (mpi2.score_all2 with the v2.1 switches and c2var a1b_common; P(rank 1) views; sensitivities; K4 stress), "
      "`verify22.py` (second code path), `landis_orient.py`, `figure22.py` (mpi22_scorecard.png).\n")
    A("## MPI v2.2\n")
    A("| group | row | MPI (95% CI) | grade | coverage | tier | P1 | P2 | P3 | P4 | P5 | P(rank 1) in tier | all engines | tier 1 + ensembles |")
    A("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for r in T.itertuples():
        A(f"| {r.row_group} | {r.engine} {r.arm} | {f(r.MPI)} ({f(r.MPI_lo95)} to {f(r.MPI_hi95)}) | {r.grade if isinstance(r.grade, str) else ''} | {f(r.coverage, 2)} | {r.tier} | "
          f"{f(r.P1)} | {f(r.P2)} | {f(r.P3)} | {f(r.P4)} | {f(r.P5)} | {f(r.P_rank1, 3)} | {f(r.P_rank1_all_engines, 3)} | {f(r.P_rank1_with_ensembles, 3)} |")
    A("\nP(rank 1): in tier = among the original engine arms of the same tier (score_all2); all engines = among the eleven original arms regardless of tier "
      "(labelled view); tier 1 + ensembles = among tier 1 original arms and the six headline ensembles. Ensemble rows also carry P_rank1_alone_vs_tier1 in "
      "mpi22_scores.csv. Notes per row (excluded in sample components, not evaluated pillars) are in mpi22_scores.csv.\n")
    A("## LANDIS orientation (track I finding 1)\n")
    A(f"- score.py treats landis as a statewide engine: {ori['score_py_STATEWIDE_contains_landis']}; t4_hook takes the landis P5 index from trajectory_all statewide: "
      f"{ori['t4_hook_landis_from_trajectory_all_statewide']}; LANDIS domains in the v2.1 pillar_details: {ori['mpi21_pillar_details_landis_domains']}. "
      "No LANDIS C1 or P5 value of the MPI goes through a per cell join to forest type domains, so nothing was rebuilt and no amendment was needed.")
    for r in ori["statewide_bau_fia_matched"]:
        A(f"- bau_fia_matched {r['year']}: map sum as read {r['map_sum_as_read_Tg']:.6f} Tg, rows reversed {r['map_sum_rows_reversed_Tg']:.6f} Tg, "
          f"trajectory_all / carbon factor {r['trajectory_over_CF_Tg']:.6f} Tg (relative difference {r['rel_diff_read_vs_trajectory']:.2g}).")
    A(f"- P5 index from maps {ori['index_2050_2025_maps']:.6f}, from trajectory_all {ori['index_2050_2025_trajectory']:.6f}; check passed {ori['passed']}. "
      "The unreversed join affects only tools/bakuzis/cem_landis.R (LANDIS P3 lines, coverage 0.0354, never scored); v2.2 does not use them.\n")
    A("## Stress checks on the v2.2 tier 1 (K4)\n")
    A(f"Top ensemble: {acc['stress']['top_ensemble']}. Pillar extraction reproduces score_all2 (max diff {acc['stress']['pillar_extraction_max_diff']:.2g}).\n")
    A("| comparator | term | contribution (95% CI) | share of gap |"); A("|---|---|---|---|")
    for r in GD.itertuples():
        A(f"| {r.comparator} | {r.term} | {r.contribution:.2f} ({r.contribution_lo95:.2f} to {r.contribution_hi95:.2f}) | {r.share_of_gap:.2f} |")
    A("\n| prior | comparison | share top ensemble > OSM, point weights | with bootstrap | median gap (q05 to q95) |"); A("|---|---|---|---|---|")
    for r in WS.itertuples():
        A(f"| {r.prior} | {r.comparison} | {r.share_ensemble_gt_OSM_point:.4f} | {r.share_ensemble_gt_OSM_with_bootstrap:.4f} | {r.median_gap_point:.2f} ({r.gap_q05_point:.2f} to {r.gap_q95_point:.2f}) |")
    A("\n## Sensitivity: own full support C2 in place of the common pair set\n")
    s = SE.pivot_table(index=["engine", "arm"], columns="alternative", values="MPI")
    A("| row | MPI headline | MPI C2 full support |"); A("|---|---|---|")
    for (e, a), r in s.iterrows():
        A(f"| {e} {a} | {f(r.get('headline'))} | {f(r.get('C2_full_support'))} |")
    A("\n## Coverage (C2 common pairs, ensemble units)\n")
    keep = CV[CV.component.astype(str).str.startswith(("C2", "C3", "C1", "C4", "P3")) & CV.row.astype(str).str.contains("P\\*|ensemble")]
    A("| component | row | item | n | of |"); A("|---|---|---|---|---|")
    for r in keep.itertuples():
        A(f"| {r.component} | {r.row} | {r.item} | {r.n} | {r.of} |")
    A("\n## Checks\n")
    so = acc["switch_off_vs_mpi21_release"]
    A(f"- Draws of this run equal the MPI v2.1 draws: {acc['draws_equal_mpi21']}. New components off: MPI v2.1 tables rebuilt byte identical "
      f"{acc['switch_off_mpi21_tables_byte_identical']}; rescored v2.1 rows vs release max relative difference {so['max_rel_diff_6sig']:.2g} (6 significant digits), NaN pattern equal {so['nan_pattern_equal']}; "
      f"v2.2 options with the new components off vs the v2.1 rescore, max abs diff {acc['switch_off_via_v22_options_max_abs_diff_vs_rescore']}.")
    mc = acc["mpi22_a_checks.json"]
    A(f"- Member single S reproduced by the v2.2 hook against score.py, the T7 dump and track J ({len(mc['member_repro'])} rows): max abs diff {mc['max_abs_diff']:.2g}, all present {mc['all_present']}.")
    rs = acc["row_shuffle"]
    A(f"- Row shuffle: v2.2 hook draws max diff {rs['mpi22_npz_max_abs_diff']}, track J hook {rs['complete_npz_max_abs_diff']}, table {rs['table_max_abs_diff']}, Bakuzis equal {rs['bakuzis_equal']}; passed {rs['passed']}.")
    A(f"- Second code path ({ver['n_compared']} values; ratios 5e-6 relative, points 2e-3 absolute): passed {ver['passed_5e-6_rel']}. Key values:")
    for k in [k for k in ver if k.startswith(("E9_all", "landis", "C2 P* E9", "P*"))]:
        v = ver[k]; A(f"  - {k}: second path {v['second_path']:.6g}, release {v['release']:.6g}" + (f", relative difference {v['rel_diff']:.2g}" if v['rel_diff'] == v['rel_diff'] else ""))
    A(f"- Leak scan of release/: passed {acc['leak_scan']['passed']}.\n")
    (REL / "README.md").write_text("\n".join(L) + "\n"); print("\n".join(L)[:2000])


if __name__ == "__main__":
    main(*sys.argv[1:])
