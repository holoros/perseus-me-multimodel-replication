#!/usr/bin/env python3
"""MPI v2.2 scorecard (track K, from tools/mpi2/figure2.py): v1 rows by tier, the ensembles grouped and labelled, then
sensitivity and recalibrated rows. fia_curves is scored on its evaluable pillars (coverage label). Original docstring: MPI v2 scorecard (docs/PERSEUS_ME_MPI2_PLAN.md section 7): v1 style heat table of pillars and MPI plus dot and interval
panel; v1 rows by tier, then the recalibrated / variant arms as a separate group. Not evaluated pillars and the FIA carbon
curves MPI are shown as not scored. Reads mpi2_scores.csv; writes mpi2_scorecard.png, 300 dpi, 7.5 x 6.6 in, headless."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

rel = Path(sys.argv[1]); PFX = "mpi22r1"
T = pd.read_csv(rel / "mpi22r1_common_basis_scores.csv")
NAME = {("fvs", "default"): "FVS-NE default", ("fvs", "fvsmodern_bayes"): "FVS-NE fvs-modern", ("fvs", "study_recal"): "FVS-NE study recal.",
        ("fvs", "acd_default"): "FVS-ACD FS2026.1", ("acd141", "acd_v141"): "AcadianGY 14.1", ("osm", "segmented"): "OSM 2.26.1",
        ("cem", "engine_seeded_v2"): "CEM imputation", ("cbm_gated", "FVS_FIAW_NEW"): "CBM gated", ("cbm_af", "papa2023"): "CBM American Forests",
        ("landis", "registered_tables"): "LANDIS-II", ("fia_curves", "hybrid_fits"): "FIA carbon curves",
        ("osm", "segmented_mortcal"): "OSM, mortality x 0.88", ("acd141", "acd_v141_mortcal"): "AcadianGY 14.1, mortality x 0.64",
        ("fvs", "default_growcal"): "FVS-NE default, BAIMULT 0.90", ("acd141", "acd_v141site"): "AcadianGY 14.1, plot site + thinning"}
NOT_SCORED = set()
ENSN = {"E5_all": "Ensemble E5 (OSM, 2 FVS, CEM, AcadianGY)", "E2_fvs": "Ensemble E2 (2 FVS)", "E3_fvs_osm": "Ensemble E3 (OSM, 2 FVS)",
        "E4_no_osm": "Ensemble E4 (2 FVS, CEM, AcadianGY)", "E9_all": "Ensemble E9 (all nine engines)", "E8_no_fia": "Ensemble E8 (E9 without FIA curves)",
        "E9_all_median": "E9 median (sensitivity)", "E5_all_p5tot": "E5, track G P5 rule (sensitivity)",
        "E5_all_median": "E5 median (sensitivity)", "E8_no_fia_median": "E8 median (sensitivity)"}
NAME.update({("ensemble", k): v for k, v in ENSN.items()})
g1 = T[T.row_group == "v1 engine arm"].sort_values("MPI", ascending=False)
g2 = T.iloc[0:0]
ge = T[T.row_group == "ensemble"].sort_values("MPI", ascending=False)
g3 = pd.concat([T[T.row_group == "ensemble sensitivity"].sort_values("MPI", ascending=False),
                T[T.row_group == "recalibrated / variant arm"].sort_values(["tier", "MPI"], ascending=[True, False])])
O = pd.concat([g1, g2, ge, g3], ignore_index=True)
P = ["P1", "P2", "P3", "P4", "P5"]
HEAD = ["Accuracy\n(30)", "Hindcast\n(20)", "Realism\n(20)", "Harvest\nsens. (15)", "Projection\n(15)", "MPI"]
cmap = LinearSegmentedColormap.from_list("mpi", ["#b2182b", "#ef8a62", "#fddbc7", "#d1e5f0", "#67a9cf", "#2166ac"])
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7.5})
FH = 9.4
fig = plt.figure(figsize=(7.5, FH), dpi=300, facecolor="white")
axh = fig.add_axes([0.31, 0.09, 0.39, 0.85]); axd = fig.add_axes([0.73, 0.09, 0.19, 0.85])
n = len(O)
for i, r in O.iterrows():
    y = n - 1 - i; ns = (r.engine, r.arm) in NOT_SCORED
    for j, p in enumerate(P + ["MPI"]):
        v = r[p]
        if p == "MPI" and ns:
            axh.add_patch(plt.Rectangle((j, y), 1, 1, facecolor="white", edgecolor="#bbbbbb", lw=0.6, hatch="////"))
            axh.text(j + 0.5, y + 0.5, "not\nscored", ha="center", va="center", fontsize=5.2, color="#555555")
        elif np.isfinite(v):
            axh.add_patch(plt.Rectangle((j, y), 1, 1, facecolor=cmap(v / 100), edgecolor="white", lw=1.2))
            txt = f"{v:.0f}" if p != "MPI" else f"{v:.0f} {r['grade']}"
            axh.text(j + 0.5, y + 0.5, txt, ha="center", va="center", fontsize=7, color="white" if (v < 18 or v > 82) else "black",
                     fontweight="bold" if p == "MPI" else "normal")
        else:
            axh.add_patch(plt.Rectangle((j, y), 1, 1, facecolor="white", edgecolor="#bbbbbb", lw=0.6, hatch="////"))
            axh.text(j + 0.5, y + 0.5, "not\nscored", ha="center", va="center", fontsize=5.2, color="#555555")
axh.set_xlim(0, 6); axh.set_ylim(0, n); axh.set_xticks(np.arange(6) + 0.5); axh.set_xticklabels(HEAD, fontsize=6.5)
axh.xaxis.tick_top(); axh.tick_params(length=0)
axh.set_yticks(np.arange(n) + 0.5)
axh.set_yticklabels([NAME.get((r.engine, r.arm), f"{r.engine} {r.arm}") + ("" if r.tier == 1 else " *") + (" \u2020" if r.engine == "ensemble" and isinstance(r.p3_label, str) and "E5 members only" in r.p3_label else "") for r in O.iloc[::-1].itertuples()], fontsize=6.4)
for s in axh.spines.values():
    s.set_visible(False)
b1, b2, b3 = len(g1), len(g1) + len(g2), len(g1) + len(g2) + len(ge)
for ax in (axh, axd):
    ax.axhline(n - b1, color="black", lw=0.8); ax.axhline(n - b2, color="black", lw=1.6); ax.axhline(n - b3, color="black", lw=1.6)
for yb, lab in ((n - b1, "ensembles (equal weights)"), (n - b3, "sensitivity, recalibrated, variant")):
    axh.text(-0.02, yb - 0.08, lab, transform=axh.get_yaxis_transform(), ha="right", va="top", fontsize=6.2, fontweight="bold", color="#444444")
for i, r in O.iterrows():
    y = n - 1 - i + 0.5; base = r.row_group == "v1 engine arm"; ens = r.row_group == "ensemble"
    c = ("#2166ac" if r.tier == 1 else "#888888") if base else ("#1b7837" if ens else ("#b35806" if r.tier == 1 else "#c9a27a"))
    if (r.engine, r.arm) in NOT_SCORED:
        axd.text(50, y, "not scored (one pillar, coverage 0.30)", va="center", ha="center", fontsize=5.6, color="#555555")
        continue
    axd.plot([r.MPI_lo95, r.MPI_hi95], [y, y], color=c, lw=1.4, solid_capstyle="butt")
    axd.plot(r.MPI, y, "o" if base else ("s" if ens else "D"), color=c, ms=4 if base else 3.4, mec="white", mew=0.5)
    pr = r.P_rank1_view if (ens or base) else (r.P_rank1_alone_vs_view_singles if r.row_group == "ensemble sensitivity" else np.nan)
    axd.text(101, y, f"{pr:.2f}" if np.isfinite(pr) else "n/a", va="center", ha="left", fontsize=6.5, color=c)
axd.set_ylim(0, n); axd.set_xlim(0, 100); axd.set_yticks([])
for xg in (40, 55, 70, 85):
    axd.axvline(xg, color="#dddddd", lw=0.6, zorder=0)
axd.set_xlabel("MPI with 95% bootstrap interval", fontsize=7)
axd.text(101, n + 0.15, "P(rank 1)*", fontsize=6.5, ha="left", va="bottom")
for s in ("top", "right"):
    axd.spines[s].set_visible(False)
axd.set_facecolor("white"); axh.set_facecolor("white")
fig.text(0.02, 0.005, "MPI v2.2, amendment K-R1, common basis: accuracy totals (C1) and projection (P5) scored statewide for every engine and ensemble.\n"
         "Points 0 to 100 (100 best); hatched: pillar not evaluated. * tier 2 (pillar weight coverage below 0.65; FIA carbon curves P1 and P2 only).\n"
         "\u2020 P3 from the E5 members only (LANDIS, CBM and FIA curves have no scored P3). P(rank 1): share of 1,000 joint bootstrap draws ranked first\n"
         "among the eleven engine arms and six ensembles; sensitivity ensembles: when added alone to the engine arms; recalibrated rows n/a.\n"
         "Pair components on the common pair set (A1, A1b). Grades: A 85+, B 70, C 55, D 40, F below 40. The by domain view is in the release tables.",
         fontsize=5.4, color="#333333", va="bottom")
fig.savefig(rel / f"{PFX}_scorecard.png", dpi=300, facecolor="white")
print("wrote", rel / f"{PFX}_scorecard.png", f"7.5 x {FH} in, 300 dpi")
