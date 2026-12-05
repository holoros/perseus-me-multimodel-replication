#!/usr/bin/env python3
# lineage: source tools/mpi22/readme_r1.py, original md5 947fa87f8cdf6165423beacc7abb52a4
# path roots, site names and scheduler ids replaced by PME_* variables or placeholders by reproduce/lineage/rewrite_frozen.py; logic otherwise unchanged; see reproduce/lineage/frozen_rewrite.tsv
"""MPI v2.2 K-R1: prepends the amendment section to release/README.md (written by readme22.py). Usage: readme_r1.py HEAD_SHA JOBS"""
import json, sys
from pathlib import Path
import numpy as np
import pandas as pd

REL = Path((__import__("os").environ.get("PME_HOME", __import__("os").path.expanduser("~/perseus_me")) + "/me_state/mpi22/release"))
f = lambda v, d=1: "n.e." if not (isinstance(v, (int, float, np.floating)) and np.isfinite(v)) else f"{v:.{d}f}"  # noqa: E731


def table(T, A):
    A("| group | row | MPI (95% CI) | band | coverage | tier | P1 | P2 | P3 | P4 | P5 | P(rank 1) view | P3 note |")
    A("|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for r in T.itertuples():
        pr = r.P_rank1_view if np.isfinite(r.P_rank1_view) else r.P_rank1_alone_vs_view_singles
        note = (f"{r.p3_label}; relation coverage {r.p3_relation_coverage:.4f}; cell share {r.p3_cell_share:.3f}; member share {r.p3_member_share:.2f}"
                if isinstance(r.p3_label, str) else "")
        A(f"| {r.row_group} | {r.engine} {r.arm} | {f(r.MPI)} ({f(r.MPI_lo95)} to {f(r.MPI_hi95)}) | {r.grade if isinstance(r.grade, str) else ''} | {f(r.coverage, 2)} | {r.tier} | "
          f"{f(r.P1)} | {f(r.P2)} | {f(r.P3)} | {f(r.P4)} | {f(r.P5)} | {f(pr, 3)} | {note} |")


def main(sha, jobs):
    Tc = pd.read_csv(REL / "mpi22r1_common_basis_scores.csv"); Td = pd.read_csv(REL / "mpi22r1_by_domain_scores.csv")
    acc = json.loads((REL / "acceptance_kr1.json").read_text()); ver = json.loads((REL / "verify_second_path.json").read_text())
    GD = pd.read_csv(REL / "mpi22r1_stress_gap_decomposition.csv"); WS = pd.read_csv(REL / "mpi22r1_stress_weight_space.csv")
    DM = pd.read_csv(REL / "mpi22r1_pillar_dominance.csv"); MED = pd.read_csv(REL / "mpi22r1_medians.csv"); S3 = pd.read_csv(REL / "mpi22r1_sensitivity_p3_cells.csv")
    L = []; A = L.append
    A("# PERSEUS-ME MPI v2.2, amendment K-R1 (2026-11-04)\n")
    A(f"Code head {sha}; jobs {jobs}. Amendment docs/PERSEUS_ME_MPI22_AMENDMENT_KR1.md. The pre K-R1 v2.2 table (registered by domain scoring for every "
      "row, statewide where a row has no domains) stays below and in mpi22_scores.csv as a labelled sensitivity.\n")
    A("## Headline: common basis view (C1 and P5 statewide for every engine and ensemble)\n")
    A("P(rank 1) view: share of the 1,000 joint bootstrap draws ranked first among the eleven original engine arms and the six headline ensembles, "
      "regardless of tier; sensitivity ensembles: when added alone to the eleven engine arms; recalibrated rows not ranked.\n")
    table(Tc, A)
    e5 = Tc[(Tc.engine == "ensemble") & (Tc.arm == "E5_all")].iloc[0]
    A(f"\nE5_all statewide P5: {e5.P5:.2f} ({e5.P5_lo95:.2f} to {e5.P5_hi95:.2f}).\n")
    A("## Registered by domain view (rows with domains)\n")
    A("P(rank 1) view: among the seven original engine arms with domains and E5_all, E2_fvs, E3_fvs_osm, E4_no_osm.\n")
    table(Td, A)
    A("\n## Ensemble P3 reconciliation\n")
    A("The registered P3 threshold (0.5) is on Bakuzis relation coverage (relations evaluated / total, noR5), exactly as for single engines "
      "(cem single: 0.5724). The 397 of 881 in coverage.csv was a different quantity: grid cells (line x 5 yr age) common to all P3 members, as a share "
      "of the cells of a full member. Both are now reported per ensemble (p3_relation_coverage, p3_cell_share, p3_member_share). Under the registered "
      "rule P3 stays evaluated; E8_no_fia and E9_all carry the label \"P3 from the E5 members only\" (landis, cbm_gated, cbm_af, fia_curves have no "
      "scored P3 lines). Pillar weight coverage (the coverage column) is unchanged in definition. Sensitivity (mpi22r1_sensitivity_p3_cells.csv): P3 not "
      "evaluated for ensembles with cell share < 0.5:\n")
    A("| view | ensemble | MPI (95% CI) | coverage | tier |"); A("|---|---|---|---|---|")
    for r in S3.itertuples():
        A(f"| {r.view} | {r.arm} | {f(r.MPI)} ({f(r.MPI_lo95)} to {f(r.MPI_hi95)}) | {f(r.coverage, 2)} | {r.tier} |")
    A("\n## Medians (E5, E8, E9; both views)\n")
    A("| view | row | P1 | P2 | P3 | P4 | P5 | MPI (95% CI) |"); A("|---|---|---|---|---|---|---|---|")
    for r in MED.itertuples():
        A(f"| {r.view} | {r.arm} | {f(r.P1)} | {f(r.P2)} | {f(r.P3)} | {f(r.P4)} | {f(r.P5)} | {f(r.MPI)} ({f(r.MPI_lo95)} to {f(r.MPI_hi95)}) |")
    A("\n## Pillar dominance against OSM\n")
    if len(DM):
        for r in DM.itertuples():
            A(f"- {r.view}: {r.engine} {r.arm} is at or above OSM segmented on every pillar OSM has.")
        A("For any such pair every positive weight vector ranks the row at or above OSM, so the Dirichlet weight space share is uninformative and is not used as evidence.\n")
    else:
        A("No row is at or above OSM on every pillar.\n")
    A(f"## Gap decomposition and weight space on the common basis (top ensemble {acc['stress_common_basis']['top_ensemble']})\n")
    A("| comparator | term | contribution (95% CI) | share of gap |"); A("|---|---|---|---|")
    for r in GD.itertuples():
        A(f"| {r.comparator} | {r.term} | {r.contribution:.2f} ({r.contribution_lo95:.2f} to {r.contribution_hi95:.2f}) | {r.share_of_gap:.2f} |")
    A("\nGap = OSM minus comparator.\n")
    A("| prior | share top ensemble > OSM (point) | with bootstrap | evidence value |"); A("|---|---|---|---|")
    for r in WS.itertuples():
        A(f"| {r.prior} | {r.share_ensemble_gt_OSM_point:.4f} | {r.share_ensemble_gt_OSM_with_bootstrap:.4f} | {r.evidence_value} |")
    A("\n## K-R1 checks\n")
    A(f"- Registered view reproduces the pre K-R1 release (max relative difference {acc['registered_view_vs_pre_KR1_release_max_rel_diff']:.2g}, 6 significant digits).")
    A(f"- Row shuffle on the common basis values: max abs diff {acc['row_shuffle_common_basis_max_abs_diff']}; passed {acc['row_shuffle_common_basis_passed']}.")
    kr = {k: v for k, v in ver.items() if k.startswith("K-R1")}
    A(f"- Second code path, common basis ({len(kr)} values): " + "; ".join(f"{k.replace('K-R1 common basis ', '')} {v['second_path']:.4f} vs {v['release']:.4f}" for k, v in kr.items())
      + f". All second path comparisons passed (ratios 5e-6 relative, points 2e-3 absolute; largest points difference {ver['max_abs_diff_points']:.2g}): {ver['passed_5e-6_rel']} ({ver['n_compared']} values).")
    A(f"- Leak scan: passed {acc['leak_scan']['passed']}.\n")
    A("---\n")
    old = (REL / "README.md").read_text()
    (REL / "README.md").write_text("\n".join(L) + "\n" + old.replace("# PERSEUS-ME MPI v2.2 (track K)", "# Pre K-R1 v2.2 release (labelled sensitivity: registered by domain scoring)", 1))
    print("\n".join(L)[:1500])


if __name__ == "__main__":
    main(*sys.argv[1:])
