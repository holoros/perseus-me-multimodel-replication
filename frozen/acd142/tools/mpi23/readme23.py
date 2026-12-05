#!/usr/bin/env python3
# lineage: source tools/mpi23/readme23.py, original md5 470cbdcb8c105ccf30e87827badb7c94
# path roots, site names and scheduler ids replaced by PME_* variables or placeholders by reproduce/lineage/rewrite_frozen.py; logic otherwise unchanged; see reproduce/lineage/frozen_rewrite.tsv
"""MPI v2.3: release/README.md from the release tables and check files. Usage: readme23.py HEAD_SHA RUNS"""
import json, sys
from pathlib import Path
import numpy as np
import pandas as pd

R = Path((__import__("os").environ.get("PME_HOME", __import__("os").path.expanduser("~/perseus_me")) + "/me_state")); REL = R / "mpi23/release"; W = R / "mpi23/work"
f = lambda v, d=1: "n.e." if not (isinstance(v, (int, float, np.floating)) and np.isfinite(v)) else f"{v:.{d}f}"  # noqa: E731


def table(T, A):
    A("| group | row | MPI (95% CI) | band | coverage | tier | P1 | P2 | P3 | P4 | P5 | P(rank 1) |")
    A("|---|---|---|---|---|---|---|---|---|---|---|---|")
    for r in T.itertuples():
        pr = r.P_rank1_view if np.isfinite(r.P_rank1_view) else r.P_rank1_alone_vs_view_singles
        A(f"| {r.row_group} | {r.engine} {r.arm} | {f(r.MPI)} ({f(r.MPI_lo95)} to {f(r.MPI_hi95)}) | {r.grade if isinstance(r.grade, str) else ''} | {f(r.coverage, 2)} | "
          f"{r.tier} | {f(r.P1)} | {f(r.P2)} | {f(r.P3)} | {f(r.P4)} | {f(r.P5)} | {f(pr, 3)} |")


def main(sha, runs):
    Tc = pd.read_csv(REL / "mpi23_common_basis_scores.csv"); Td = pd.read_csv(REL / "mpi23_by_domain_scores.csv")
    acc = json.loads((REL / "acceptance_mpi23.json").read_text()); ver = json.loads((REL / "mpi23_verify_second_path.json").read_text())
    C5 = pd.read_csv(REL / "mpi23_c5_for_p4.csv"); SC = pd.read_csv(REL / "mpi23_scenario_contrast.csv"); FI = pd.read_csv(REL / "mpi23_sensitivity_fia_incr.csv")
    P3 = pd.read_csv(REL / "mpi23_ensemble_p3_members.csv"); OT = json.loads((REL / "mpi23_other_tracks.json").read_text()) if (REL / "mpi23_other_tracks.json").exists() else {}
    L = []; A = L.append
    A("# PERSEUS-ME MPI v2.3 (track K3, firebreather)\n")
    A(f"Local branch fb/v23-K3 (track C e08d7c3 + track A + track D merged), code head {sha}; runs {runs}. Pre-registration docs/PERSEUS_ME_MPI23_PREREG.md "
      "(commit 6138b0b, before any v2.3 result). Patches in me_state/mpi23/patches. Aggregates only.\n")
    A("## Common basis view (headline)\n"); table(Tc, A)
    A("\n## Registered by domain view (rows with domains)\n"); table(Td, A)
    A("\n## Ensemble P3 members\n"); A("| ensemble | P3 members | members without scored P3 | common cells |"); A("|---|---|---|---|")
    for r in P3.itertuples():
        A(f"| {r.ensemble} | {r.p3_members} | {r.members_without_scored_p3 if isinstance(r.members_without_scored_p3, str) else ''} | {r.cells} |")
    A("\n## C5 for P4 (sensitivity; registered MPI unchanged)\n")
    A("| view | row | C5 points (95% CI) | P4 registered | MPI registered | MPI with C5 for P4 (95% CI) |"); A("|---|---|---|---|---|---|")
    for r in C5.itertuples():
        A(f"| {r.view} | {r.engine} {r.arm} | {f(r.C5_points)} ({f(r.C5_lo95)} to {f(r.C5_hi95)}) | {f(r.P4_registered)} | {f(r.MPI_registered)} | {f(r.MPI_C5_for_P4)} ({f(r.MPI_C5_lo95)} to {f(r.MPI_C5_hi95)}) |")
    A("\nEnsemble C5 members and the at least half rule: work/c5ens/c5ens_members.csv (copied as mpi23_c5_ensemble_members.csv).\n")
    A("## Scenario contrast: PERSEUS rule over bau_fia_matched, ratio of sums 2030 to 2075\n"); A("| row | ratio | 2075 ratio | note |"); A("|---|---|---|---|")
    for r in SC.itertuples():
        note = (f"member range {r.ratio_min:.4f} to {r.ratio_max:.4f}; without: {r.members_without if isinstance(r.members_without, str) else 'none'}" if r.engine == "ensemble"
                else (r.note if isinstance(r.note, str) else ""))
        A(f"| {r.engine} {r.arm} | {f(r.ratio, 4)} | {f(getattr(r, 'ratio_2075', np.nan), 4)} | {note} |")
    A("\n## fia_curves increment-held rule (sensitivity)\n"); A("| view | row | P4 | P5 | MPI (95% CI) |"); A("|---|---|---|---|---|")
    for r in FI.itertuples():
        A(f"| {r.view} | {r.engine} {r.arm} | {f(r.P4)} | {f(r.P5)} | {f(r.MPI)} ({f(r.MPI_lo95)} to {f(r.MPI_hi95)}) |")
    A("\n## Other tracks\n")
    for k, v in OT.items():
        A(f"- {k}: {v}")
    A("\n## Checks\n")
    for k in ("switch_off_vs_mpi22r1_common_basis_scores.csv", "switch_off_vs_mpi22r1_by_domain_scores.csv"):
        A(f"- New inputs off, {k[14:]}: {acc[k]}")
    A(f"- v2.2 keys of this run vs the track C run: {acc['v22_keys_vs_trackC_run']}")
    A(f"- Row shuffle: common basis {acc['row_shuffle_common basis']}; by domain {acc['row_shuffle_by domain']}")
    hc = acc["hook_checks"]["rows"]
    A(f"- Hook reproduction checks ({len(hc)}), largest difference of the member S checks: {max(max(r['abs_diff_pt'], r['max_abs_diff_bt']) for r in hc if not r['check'].startswith('v2.3 establishment')):.3g}; "
      "establishment arm inputs vs base arm: " + "; ".join(f"{r['arm']} {r['component']} {r['abs_diff_pt']:.3g}" for r in hc if r["check"].startswith("v2.3 establishment")))
    A(f"- C5 sensitivity registered MPI recomputed vs table: max abs diff {acc['c5_registered_mpi_check_max_abs_diff']}")
    A(f"- Second code path ({ver['n_compared']} values; ratios 5e-6 relative, points 2e-3): passed {ver['passed']}; failed {ver['failed']}")
    A(f"- Leak scan: passed {acc['leak_scan']['passed']}")
    (REL / "README.md").write_text("\n".join(L) + "\n"); print("\n".join(L)[:1500])


if __name__ == "__main__":
    main(*sys.argv[1:])
