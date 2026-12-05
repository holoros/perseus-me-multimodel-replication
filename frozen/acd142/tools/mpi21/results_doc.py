#!/usr/bin/env python3
"""Tables of docs/PERSEUS_ME_MPI21_RESULTS.md rendered from $R/mpi21/release (aggregates only).
Usage: results_doc.py RELEASE_DIR > tables.md"""
import json, sys
from pathlib import Path
import numpy as np
import pandas as pd

rel = Path(sys.argv[1])
NAME = {("fvs", "default"): "FVS-NE default", ("fvs", "fvsmodern_bayes"): "FVS-NE fvs-modern", ("fvs", "study_recal"): "FVS-NE study recal.",
        ("fvs", "acd_default"): "FVS-ACD FS2026.1", ("acd141", "acd_v141"): "AcadianGY 14.1 (csi 14 m)", ("osm", "segmented"): "OSM 2.26.1",
        ("cem", "engine_seeded_v2"): "CEM imputation", ("cbm_gated", "FVS_FIAW_NEW"): "CBM gated", ("cbm_af", "papa2023"): "CBM American Forests",
        ("landis", "registered_tables"): "LANDIS-II", ("fia_curves", "hybrid_fits"): "FIA carbon curves",
        ("osm", "segmented_mortcal"): "OSM, mortality x 0.8807", ("acd141", "acd_v141_mortcal"): "AcadianGY 14.1, mortality x 0.6368",
        ("fvs", "default_growcal"): "FVS-NE default, BAIMULT 0.8985", ("acd141", "acd_v141site"): "AcadianGY 14.1, plot site + thinning"}
nm = lambda e, a: NAME.get((e, a), f"{e} {a}")  # noqa: E731
f1 = lambda v: "not scored" if not np.isfinite(v) else f"{v:.1f}"  # noqa: E731
T = pd.read_csv(rel / "mpi21_scores.csv")
print("### MPI v2.1 (headline, mpi21_scores.csv)\n")
print("| Row | Group | P1 accuracy | P2 hindcast | P3 realism | P4 harvest | P5 projection | MPI (95% CI) | Grade | Tier | Rank in tier | P(rank 1) | Coverage |")
print("|:-|:-|-:|-:|-:|-:|-:|-:|:-|-:|-:|-:|-:|")
for r in T.itertuples():
    base = r.row_group == "v1 engine arm"
    rk = f"{int(r.rank_in_tier)}" if base and np.isfinite(r.rank_in_tier) else (f"({int(r.rank_vs_base)} vs v1 rows)" if np.isfinite(r.rank_vs_base) else "")
    pr = f"{r.P_rank1:.3f}" if base and np.isfinite(r.P_rank1) else (f"n/a (with all rows {r.P_rank1_all_rows:.3f})" if np.isfinite(r.P_rank1_all_rows) else "n/a")
    mpi = f"{r.MPI:.1f} ({r.MPI_lo95:.1f} to {r.MPI_hi95:.1f})"
    if (r.engine, r.arm) == ("fia_curves", "hybrid_fits"):
        mpi = f"not scored (one pillar; computed {r.MPI:.1f})"
    print(f"| {nm(r.engine, r.arm)} | {'v1' if base else 'new'} | {f1(r.P1)} | {f1(r.P2)} | {f1(r.P3)} | {f1(r.P4)} | {f1(r.P5)} | {mpi} | {r.grade} | "
          f"{int(r.tier)} | {rk} | {pr} | {r.coverage:.2f} |")
print("\nPillar notes (mpi21_scores.csv notes):\n")
for r in T.itertuples():
    if isinstance(r.notes, str) and r.notes:
        print(f"- {nm(r.engine, r.arm)}: {r.notes}.")
CH = pd.read_csv(rel / "v2_v21_changes.csv")
print("\n### v2 to v2.1 changes (v2_v21_changes.csv)\n")
print("| Row | MPI v2 | MPI v2.1 | Change | Grade | Tier | Coverage | Reasons (pillar points v2 to v2.1; switch) |")
print("|:-|-:|-:|-:|:-|:-|:-|:-|")
for r in CH.itertuples():
    print(f"| {nm(r.engine, r.arm)} | {r.MPI_v2:.1f} | {r.MPI_v21:.1f} | {r.MPI_change:+.1f} | {r.grade_v2} to {r.grade_v21} | {int(r.tier_v2)} to {int(r.tier_v21)} | "
          f"{r.coverage_v2:.2f} to {r.coverage_v21:.2f} | {r.reasons} |")
S = pd.read_csv(rel / "sensitivity.csv")
print("\n### Sensitivity of the ranking (sensitivity.csv)\n")
print("| Alternative | Kendall tau, v1 rows | Kendall tau, all rows | Kendall tau, tier 1 v1 rows | Top tier 1 v1 row (MPI) |")
print("|:-|-:|-:|-:|:-|")
for a, g in S.groupby("alternative", sort=False):
    t = g[(g.row_group == "v1 engine arm") & (g.tier == 1)].sort_values("MPI", ascending=False)
    top = f"{nm(t.engine.iloc[0], t.arm.iloc[0])} {t.MPI.iloc[0]:.1f}" if len(t) else ""
    r = g.iloc[0]
    print(f"| {a} | {r.kendall_tau_v1_rows:.3f} | {r.kendall_tau_all_rows:.3f} | {r.kendall_tau_tier1_v1_rows:.3f} | {top} |")
D = pd.read_csv(rel / "pillar_details.csv")
d = D[(D.variant == "detail") & (D.pillar_name == "C2 pair net growth ratio, statewide")]
if len(d):
    print("\n### Amendment A1b: holdout pair net growth ratio (pillar_details.csv detail rows)\n")
    print("| Row | Observed | Basis |")
    print("|:-|:-|:-|")
    for r in d.itertuples():
        print(f"| {nm(r.engine, r.arm)} | {r.basis.split(':')[0]} | {r.basis.split(': ', 1)[1]} |")
A = json.loads((rel / "acceptance.json").read_text())
print("\n### Acceptance (acceptance.json)\n")
for k in ("f1_a1b_trackD", "a_v2_release_byte_identical", "a_v21_all_off_equals_v2", "c_bootstrap_reproducible"):
    print(f"- {k}: {json.dumps(A.get(k), default=float)}")
lk = A.get("b_leak_scan", {})
print(f"- b_leak_scan: files {lk.get('files_scanned')}, identifiers {lk.get('identifiers')}, files with identifier {len(lk.get('files_with_identifier', []))}, "
      f"coordinate columns {len(lk.get('files_with_coordinate_columns', []))}, passed {lk.get('passed')}")
for k in ("f2_checks", "f3_checks", "f4_checks"):
    print(f"- {k}: {json.dumps(A.get(k), default=float)}")
for x in A.get("hook_repro_new", []):
    print(f"- hook: {x.get('check')} {x.get('engine')} {x.get('arm')} {x.get('quantity')}: ours {x.get('ours')}, reference {x.get('reference')}"
          + (f", chains {x.get('chains')}" if "chains" in x else ""))
