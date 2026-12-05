#!/usr/bin/env python3
# lineage: source tools/composite/figure.py, original md5 63d6bec67a42258a8ecd4d0eeae94c43
# path roots, site names and scheduler ids replaced by PME_* variables or placeholders by reproduce/lineage/rewrite_frozen.py; logic otherwise unchanged; see reproduce/lineage/frozen_rewrite.tsv
"""PERSEUS-ME composite T7: MPI scorecard figure (heat table of pillars and MPI plus dot and interval panel).
Reads $R/composite/release/mpi_scores.csv; writes mpi_scorecard.png, 300 dpi, 7.5 x 5.0 in, white background, headless."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

rel = Path(sys.argv[1] if len(sys.argv) > 1 else (__import__("os").environ.get("PME_HOME", __import__("os").path.expanduser("~/perseus_me")) + "/me_state/composite/release"))
T = pd.read_csv(rel / "mpi_scores.csv").sort_values(["tier", "MPI"], ascending=[True, False]).reset_index(drop=True)
NAME = {("fvs", "default"): "FVS-NE default", ("fvs", "fvsmodern_bayes"): "FVS-NE fvs-modern", ("fvs", "study_recal"): "FVS-NE study recal.",
        ("fvs", "acd_default"): "FVS-ACD FS2026.1", ("acd141", "acd_v141"): "AcadianGY 14.1", ("osm", "segmented"): "OSM 2.26.1",
        ("cem", "engine_seeded_v2"): "CEM imputation", ("cbm_gated", "FVS_FIAW_NEW"): "CBM gated", ("cbm_af", "papa2023"): "CBM American Forests",
        ("landis", "registered_tables"): "LANDIS-II", ("fia_curves", "hybrid_fits"): "FIA carbon curves"}
P = ["P1", "P2", "P3", "P4", "P5"]
HEAD = ["Accuracy\n(30)", "Hindcast\n(20)", "Realism\n(20)", "Harvest\nsens. (15)", "Projection\n(15)", "MPI"]
cmap = LinearSegmentedColormap.from_list("mpi", ["#b2182b", "#ef8a62", "#fddbc7", "#d1e5f0", "#67a9cf", "#2166ac"])
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7.5})
fig = plt.figure(figsize=(7.5, 5.0), dpi=300, facecolor="white")
axh = fig.add_axes([0.20, 0.15, 0.47, 0.73]); axd = fig.add_axes([0.70, 0.15, 0.23, 0.73])
n = len(T)
for i, r in T.iterrows():
    y = n - 1 - i
    for j, p in enumerate(P + ["MPI"]):
        v = r[p]
        if np.isfinite(v):
            axh.add_patch(plt.Rectangle((j, y), 1, 1, facecolor=cmap(v / 100), edgecolor="white", lw=1.2))
            txt = f"{v:.0f}" if p != "MPI" else f"{v:.0f} {r['grade']}"
            axh.text(j + 0.5, y + 0.5, txt, ha="center", va="center", fontsize=7, color="white" if (v < 18 or v > 82) else "black",
                     fontweight="bold" if p == "MPI" else "normal")
        else:
            axh.add_patch(plt.Rectangle((j, y), 1, 1, facecolor="white", edgecolor="#bbbbbb", lw=0.6, hatch="////"))
            axh.text(j + 0.5, y + 0.5, "n.e.", ha="center", va="center", fontsize=6, color="#555555")
axh.set_xlim(0, 6); axh.set_ylim(0, n); axh.set_xticks(np.arange(6) + 0.5); axh.set_xticklabels(HEAD, fontsize=6.5)
axh.xaxis.tick_top(); axh.tick_params(length=0)
axh.set_yticks(np.arange(n) + 0.5)
axh.set_yticklabels([NAME.get((r.engine, r.arm), f"{r.engine} {r.arm}") + ("" if r.tier == 1 else " *") for r in T.iloc[::-1].itertuples()])
for s in axh.spines.values():
    s.set_visible(False)
nt1 = int((T.tier == 1).sum())
axh.axhline(n - nt1, color="black", lw=0.8); axd.axhline(n - nt1, color="black", lw=0.8)
for i, r in T.iterrows():
    y = n - 1 - i + 0.5; c = "#2166ac" if r.tier == 1 else "#888888"
    axd.plot([r.MPI_lo95, r.MPI_hi95], [y, y], color=c, lw=1.4, solid_capstyle="butt")
    axd.plot(r.MPI, y, "o", color=c, ms=4, mec="white", mew=0.5)
    axd.text(101, y, f"{r.P_rank1:.2f}", va="center", ha="left", fontsize=6.5, color=c)
axd.set_ylim(0, n); axd.set_xlim(0, 100); axd.set_yticks([])
for xg in (40, 55, 70, 85):
    axd.axvline(xg, color="#dddddd", lw=0.6, zorder=0)
axd.set_xlabel("MPI with 95% bootstrap interval", fontsize=7)
axd.text(101, n + 0.15, "P(rank 1)", fontsize=6.5, ha="left", va="bottom")
for s in ("top", "right"):
    axd.spines[s].set_visible(False)
axd.set_facecolor("white"); axh.set_facecolor("white")
fig.text(0.02, 0.012, "Points 0 to 100 (100 best). n.e.: not evaluated. * incomplete tier (pillar weight coverage below 0.65), ranked separately.\n"
         "Grades: A 85+, B 70, C 55, D 40, F below 40. Projection is a benchmark against the FIA 2004 to 2024 trend, not truth.",
         fontsize=5.8, color="#333333", va="bottom")
fig.savefig(rel / "mpi_scorecard.png", dpi=300, facecolor="white")
print("wrote", rel / "mpi_scorecard.png", "7.5 x 5.0 in, 300 dpi")
