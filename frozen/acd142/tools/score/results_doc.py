#!/usr/bin/env python3
"""PERSEUS-ME score T4: tables of docs/PERSEUS_ME_SCORE_RESULTS.md from the release folder (aggregates only).
Usage: results_doc.py <release dir> <out md fragment>"""
import json, sys
from pathlib import Path
import pandas as pd

rel = Path(sys.argv[1]); out = Path(sys.argv[2])
f = lambda v, d=3: "" if pd.isna(v) else (f"{v:.{d}f}" if isinstance(v, float) else str(v))


def md(df, cols, digits=None):
    digits = digits or {}
    h = "| " + " | ".join(cols) + " |\n|" + "|".join(":-" for _ in cols) + "|\n"
    return h + "".join("| " + " | ".join(f(r[c], digits.get(c, 3)) for c in cols) + " |\n" for _, r in df.iterrows())


L = []
D = pd.read_csv(rel / "domain_summary.csv")
D["forest_area_kha"] = D.forest_area_ha / 1e3
L.append("### Domains (forest type groups, plot level rule)\n\n" + md(D, ["domain", "domain_label", "members", "plots_current_232401",
         "plots_remeasured_232403", "holdout_pairs", "forest_area_kha", "area_share", "foliage_share_phi", "fia_gross_growth_Mg_ha_yr",
         "fia_mortality_Mg_ha_yr", "fia_net_growth_Mg_ha_yr", "fia_index_2050", "fia_index_2075"], {"forest_area_kha": 1}))
C = pd.read_csv(rel / "composite_rank.csv")
for v, t in (("A", "Ranking A, all components (C2 and C3 in sample for study_recal and fvsmodern_bayes)"),
             ("B", "Ranking B, C1 and C4 only (no in sample component, every engine on the same components)")):
    x = C[(C.version == v) & (C.variant == "primary")].sort_values(["tier", "rank_in_tier"])
    L.append(f"### {t}\n\n" + md(x, ["tier", "rank_in_tier", "engine", "arm", "components", "S", "S_lo95", "S_hi95", "S_null", "skill",
                                      "skill_lo95", "skill_hi95", "coverage_component", "coverage_domain", "in_sample_components"]))
x = C[C.variant == "no_foliage_correction"]
L.append("### Foliage correction off (LANDIS and CBM), composite S\n\n" + md(x, ["version", "engine", "arm", "S", "S_lo95", "S_hi95"]))
P = pd.read_csv(rel / "rank_probabilities.csv")
pc = [c for c in P.columns if c.startswith("P_rank")]
L.append("### Rank probabilities (1,000 draws)\n\n" + md(P, ["version", "tier", "engine", "arm", "n_engines", "rank_point", "mean_rank"] + pc))
S = pd.read_csv(rel / "scores_by_engine_domain.csv")
x = S[(S.component == "C1") & (S.variant == "primary") & (S.engine != "null_model")]
pv = x.pivot_table(index=["engine", "arm", "quantity"], columns="domain", values="abs_e").reset_index()
dcols = [c for c in pv.columns if c not in ("engine", "arm", "quantity")]
L.append("### C1 per domain |e| = |ln(model / FIA)|, 10 year no harvest gate, per hectare rates\n\n" + md(pv, ["engine", "arm", "quantity"] + dcols))
x = S[(S.component == "C1") & (S.engine == "null_model")]
pv = x.pivot_table(index=["quantity"], columns="domain", values="abs_e").reset_index()
L.append("Null model (statewide FIA rate in every domain), C1 |e|:\n\n" + md(pv, ["quantity"] + [c for c in pv.columns if c != "quantity"]))
CS = pd.read_csv(rel / "component_scores.csv")
L.append("### Component scores S_c (area weighted mean |e|)\n\n" + md(CS, ["engine", "arm", "component", "variant", "by_domain", "S_c", "S_c_lo95",
                                                                           "S_c_hi95", "S_null_c", "in_sample"]))
PI = pd.read_csv(rel / "projection_index_by_domain.csv"); PI["note"] = PI.note.fillna("")
x = PI[(PI.year == 2050)]
pv = x.pivot_table(index=["engine", "arm", "scenario"], columns="domain", values="index", aggfunc="first").reset_index()
L.append("### Projection index, 2050 over the engine's own 2025 (FIA trend alongside)\n\n" + md(pv, ["engine", "arm", "scenario"] +
         [c for c in pv.columns if c not in ("engine", "arm", "scenario")]))
x = PI[(PI.year == 2075)]
pv = x.pivot_table(index=["engine", "arm", "scenario", "note"], columns="domain", values="index", aggfunc="first", dropna=False).reset_index()
pv = pv.dropna(subset=[c for c in pv.columns if c not in ("engine", "arm", "scenario", "note")], how="all")
L.append("### Projection index, 2075 over the engine's own 2025\n\n" + md(pv.fillna({"note": ""}), ["engine", "arm", "scenario"] +
         [c for c in pv.columns if c not in ("engine", "arm", "scenario", "note")] + ["note"]))
A = json.loads((rel / "acceptance.json").read_text())
L.append("### Acceptance\n\n```\n" + json.dumps({k: A.get(k) for k in ("a_reproduction", "b_area_sum", "b_fia_grm_vs_targets", "b_fia_stock_vs_targets",
                                                                       "b_fia_2004_stock", "c_bootstrap_reproducible", "d_leak_scan", "floors",
                                                                       "suppressed_domains", "strata_count_mismatch", "c1_scales", "draws", "seed",
                                                                       "wall_s")}, indent=1, default=float) + "\n```\n")
out.write_text("\n".join(L))
print(out, len(L))
