#!/usr/bin/env python3
"""MPI v2 scorecard (docs/PERSEUS_ME_MPI2_PLAN.md section 7): v1 style heat table of pillars and MPI plus dot and interval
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

rel = Path(sys.argv[1]); PFX = sys.argv[2] if len(sys.argv) > 2 else "mpi2"     # MPI v2.1: figure2.py REL mpi21
T = pd.read_csv(rel / f"{PFX}_scores.csv")
NAME = {("fvs", "default"): "FVS-NE default", ("fvs", "fvsmodern_bayes"): "FVS-NE fvs-modern", ("fvs", "study_recal"): "FVS-NE study recal.",
        ("fvs", "acd_default"): "FVS-ACD FS2026.1", ("acd141", "acd_v141"): "AcadianGY 14.1", ("osm", "segmented"): "OSM 2.26.1",
        ("cem", "engine_seeded_v2"): "CEM imputation", ("cbm_gated", "FVS_FIAW_NEW"): "CBM gated", ("cbm_af", "papa2023"): "CBM American Forests",
        ("landis", "registered_tables"): "LANDIS-II", ("fia_curves", "hybrid_fits"): "FIA carbon curves",
        ("osm", "segmented_mortcal"): "OSM, mortality x 0.88", ("acd141", "acd_v141_mortcal"): "AcadianGY 14.1, mortality x 0.64",
        ("fvs", "default_growcal"): "FVS-NE default, BAIMULT 0.90", ("acd141", "acd_v141site"): "AcadianGY 14.1, plot site + thinning"}
NOT_SCORED = {("fia_curves", "hybrid_fits")}
g1 = T[(T.row_group == "v1 engine arm") & (T.tier == 1)].sort_values("MPI", ascending=False)
g2 = T[(T.row_group == "v1 engine arm") & (T.tier == 2)].sort_values("MPI", ascending=False)
g3 = T[T.row_group != "v1 engine arm"].sort_values(["tier", "MPI"], ascending=[True, False])
O = pd.concat([g1, g2, g3], ignore_index=True)
P = ["P1", "P2", "P3", "P4", "P5"]
HEAD = ["Accuracy\n(30)", "Hindcast\n(20)", "Realism\n(20)", "Harvest\nsens. (15)", "Projection\n(15)", "MPI"]
cmap = LinearSegmentedColormap.from_list("mpi", ["#b2182b", "#ef8a62", "#fddbc7", "#d1e5f0", "#67a9cf", "#2166ac"])
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7.5})
fig = plt.figure(figsize=(7.5, 6.6), dpi=300, facecolor="white")
axh = fig.add_axes([0.25, 0.13, 0.43, 0.78]); axd = fig.add_axes([0.71, 0.13, 0.21, 0.78])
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
axh.set_yticklabels([NAME.get((r.engine, r.arm), f"{r.engine} {r.arm}") + ("" if r.tier == 1 else " *") for r in O.iloc[::-1].itertuples()], fontsize=6.6)
for s in axh.spines.values():
    s.set_visible(False)
b1, b2 = len(g1), len(g1) + len(g2)
for ax in (axh, axd):
    ax.axhline(n - b1, color="black", lw=0.8); ax.axhline(n - b2, color="black", lw=1.6)
axh.text(-0.02, n - b2 - 0.08, "recalibrated / variant arms", transform=axh.get_yaxis_transform(), ha="right", va="top", fontsize=6.4,
         fontweight="bold", color="#444444")
for i, r in O.iterrows():
    y = n - 1 - i + 0.5; base = r.row_group == "v1 engine arm"
    c = ("#2166ac" if r.tier == 1 else "#888888") if base else ("#b35806" if r.tier == 1 else "#c9a27a")
    if (r.engine, r.arm) in NOT_SCORED:
        axd.text(50, y, "not scored (one pillar, coverage 0.30)", va="center", ha="center", fontsize=5.6, color="#555555")
        continue
    axd.plot([r.MPI_lo95, r.MPI_hi95], [y, y], color=c, lw=1.4, solid_capstyle="butt")
    axd.plot(r.MPI, y, "o" if base else "D", color=c, ms=4 if base else 3.4, mec="white", mew=0.5)
    pr = r.P_rank1 if base else np.nan
    axd.text(101, y, f"{pr:.2f}" if np.isfinite(pr) else "n/a", va="center", ha="left", fontsize=6.5, color=c)
axd.set_ylim(0, n); axd.set_xlim(0, 100); axd.set_yticks([])
for xg in (40, 55, 70, 85):
    axd.axvline(xg, color="#dddddd", lw=0.6, zorder=0)
axd.set_xlabel("MPI with 95% bootstrap interval", fontsize=7)
axd.text(101, n + 0.15, "P(rank 1)", fontsize=6.5, ha="left", va="bottom")
for s in ("top", "right"):
    axd.spines[s].set_visible(False)
axd.set_facecolor("white"); axh.set_facecolor("white")
fig.text(0.02, 0.01, "Points 0 to 100 (100 best). Not scored: pillar not evaluated, or (FIA carbon curves) one pillar only. * incomplete tier (pillar weight\n"
         "coverage below 0.65), ranked separately. Recalibrated / variant arms are labelled rows, not replacements; they are not ranked against the v1\n"
         "rows (P(rank 1) n/a), and their in sample pair and hindcast components are excluded. Grades: A 85+, B 70, C 55, D 40, F below 40. Projection is a\n"
         "benchmark against the FIA 2004 to 2024 trend, not truth. Accuracy pair gross by amendment A1 (FIA GRM accounting)"
         + (", pair net by A1b (MPI v2.1)." if PFX == "mpi21" else "."),
         fontsize=5.6, color="#333333", va="bottom")
fig.savefig(rel / f"{PFX}_scorecard.png", dpi=300, facecolor="white")
print("wrote", rel / f"{PFX}_scorecard.png", "7.5 x 6.6 in, 300 dpi")
