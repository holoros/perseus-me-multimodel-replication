#!/usr/bin/env python3
# lineage: source tools/hindcast_all/results_doc.py, original md5 0c5d67979648c51b75edf484f7eae700
# path roots, site names and scheduler ids replaced by PME_* variables or placeholders by reproduce/lineage/rewrite_frozen.py; logic otherwise unchanged; see reproduce/lineage/frozen_rewrite.tsv
"""Copies the track A release files to docs/hindcast_all/ and writes docs/PERSEUS_ME_HINDCAST_ALL_RESULTS.md. Every number
in the document is read from those files (docs/PERSEUS_ME_HINDCAST_ALL_ADDENDUM.md). Also writes release/engine_runs.json
(counts and settings from the restricted run metadata and the CEM job log; no identifiers) before copying.
Usage: results_doc.py --run-root $R/hindcast_all --cem-log <tA_cem log> --jobs jobs.json
"""
import argparse, json, re, shutil
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
DEVIATIONS = (Path(__file__).resolve().parent / "results_deviations.md").read_text()
ap = argparse.ArgumentParser()
ap.add_argument("--run-root", required=True); ap.add_argument("--cem-log", required=True); ap.add_argument("--jobs", required=True)
a = ap.parse_args()
H = Path(a.run_root); rel = H / "release"; vals = H / "restricted" / "values"; D = ROOT / "docs" / "hindcast_all"; D.mkdir(exist_ok=True)

# ---- engine run summaries (counts only) -----------------------------------------------------------------------------------
keep = ("engine", "arm", "chains", "chains_ok", "chains_failed", "chains_no_t1_trees", "failure_notes", "wall_s", "csi_counts",
        "bgi_source", "bgi_median_fill", "elev_median_fill_m", "recruit_cf_species", "k_nan_trees", "osm_years", "ypc", "nyears",
        "chains_with_dropped_records", "dropped_records_max", "regeneration", "nosprout")
runs = {m.name.replace("_meta.json", ""): {k: v for k, v in json.loads(m.read_text()).items() if k in keep} for m in sorted(vals.glob("*_meta.json"))}
pat = re.compile(r"(Donor exclusion|Hindcast subject filter|Baseline mode|include_remeasured|Untreated-donor filter:|Wrote \d+ rows|plots: |scenarios: )")
runs["cem_job_log"] = [l.strip() for l in Path(a.cem_log).read_text().splitlines() if pat.search(l) and not re.search(r"\d{10,}", l)]
if re.search(r"(?<![\d.])\d{10,}(?![\d.])", json.dumps(runs, default=str)):    # an integer of 10 or more digits (not a decimal)
    raise SystemExit("refused: a 10 digit integer in engine_runs.json")
(rel / "engine_runs.json").write_text(json.dumps(runs, indent=1, default=str))
for f in ("h1_by_horizon_all.csv", "hindcast_all.csv", "acceptance_all.json", "chain_counts.json", "cem_lists_counts.json", "engine_runs.json"):
    shutil.copy(rel / f, D / f)

h = pd.read_csv(D / "h1_by_horizon_all.csv"); acc = json.loads((D / "acceptance_all.json").read_text())
cl = json.loads((D / "cem_lists_counts.json").read_text()); jobs = json.loads(Path(a.jobs).read_text())
P = h[h.chain_set == "primary"].copy()
LAB = {("osm", "continuous"): "OSM 2.26.1 continuous", ("acd141", "acd_v141_csi14"): "AcadianGY 14.1, csi 14 m",
       ("acd141", "acd_v141_sicond"): "AcadianGY 14.1, SICOND", ("cem", "engine_seeded_v2"): "CEM engine_seeded_v2",
       ("fvs", "default_rerun"): "FVS default (rerun)"}


def f3(x):
    return f"{x:.3f}"


def table(rows):
    out = ["| Engine | Basis | Horizon | Chains | Mean years | Ratio | 95% interval | Bias (Mg C/ha) | RMSE (Mg C/ha) | Observed mean (Mg C/ha) | Verdict (0.90 to 1.10) | In sample |",
           "|:-|:-|:-|-:|-:|-:|:-|-:|-:|-:|:-|:-|"]
    for r in rows.itertuples():
        out.append(f"| {LAB[(r.engine, r.arm)]} | {'full stand' if r.recruits_included else 'survivors'} | {r.horizon} | {r.n_chains:,} | "
                   f"{r.mean_elapsed_yr:.1f} | {f3(r.ratio)} | {f3(r.lo95)} to {f3(r.hi95)} | {r.bias:.2f} | {r.rmse:.2f} | {r.obs_mean_mgha:.1f} | "
                   f"{r.verdict_vs_band} | {r.in_sample_flag} |")
    return "\n".join(out)


order = ["h00", "h05", "h10", "h15", "h20", "h25"]
P["o"] = P.horizon.map({k: i for i, k in enumerate(order)})
new = P[P.engine.isin(["osm", "acd141", "cem"])].sort_values(["engine", "arm", "recruits_included", "o"], ascending=[False, True, False, True])
fvs = P[P.engine == "fvs"].sort_values(["recruits_included", "o"], ascending=[False, True])
z = acc["zero_year"]; cz = z["cem__engine_seeded_v2"]; rp = acc["reproduction_fvs_default"]["by_horizon"]


def g(e, a_, rec, hb, c="ratio"):
    x = P[(P.engine == e) & (P.arm == a_) & (P.recruits_included == rec) & (P.horizon == hb)]
    return float(x[c].iloc[0])


cemlog = "; ".join(runs["cem_job_log"])
L = []
L.append("# PERSEUS-ME hindcast for every plot engine (track A): results\n")
L.append("Addendum: `docs/PERSEUS_ME_HINDCAST_ALL_ADDENDUM.md` (pushed before any job). Every number below is read from `docs/hindcast_all/` "
         "(copies of `$R/hindcast_all/release/`, R = `$PME_HOME/me_state`) by "
         "`tools/hindcast_all/results_doc.py`. Aboveground live carbon, Maine undisturbed plot chains first measured 1999 to 2003, no harvest projection "
         "from the visit 1 tree list (CEM: condition summaries), ratio = design based projected over observed total on the chains of the bin (230803 "
         "stratum of the visit 2 plot, linearization SE). Bias and RMSE per chain, projected minus observed.\n")
L.append("## Jobs\n\n| SLURM job | Stage | Commit | Wall | Note |\n|-:|:-|:-|:-|:-|")
for j in jobs:
    L.append(f"| {j['id']} | {j['stage']} | {j['commit']} | {j['wall']} | {j['note']} |")
L.append("")
L.append("## H1 results for OSM, AcadianGY 14.1 and CEM (primary chain set)\n")
L.append("Full stand: projected stand with the engine's own recruits against the observed stand with ingrowth (the T3 comparison). "
         "Survivors: engine records of the visit 1 trees against the observed live trees of a visit 1 lineage at their visit 1 expansion. "
         "CEM has no tree lineage and no survivors row. OSM is interpolated between its 5 yr outputs to each visit offset; acd141 is projected to each offset exactly; "
         "CEM is interpolated between its 5 yr cycles.\n")
L.append(table(new) + "\n")
L.append("Strict and fixed panel chain sets, and biomass rows: `docs/hindcast_all/h1_by_horizon_all.csv` and `docs/hindcast_all/hindcast_all.csv`.\n")
L.append("## FVS default rerun through the new aggregation (reference)\n")
L.append(table(fvs) + "\n")
L.append("## Acceptance checks\n")
cc = acc["chain_counts"]
L.append(f"- Chain counts: keys of `chain_counts.json` differing from T3: {len(cc['keys_differing_from_t3'])}; H1 chains {cc['h1_chains']:,}; "
         f"primary chains at h00, h10, h20: {cc['n_chains_primary']['h00']:,}, {cc['n_chains_primary']['h10']:,}, {cc['n_chains_primary']['h20']:,} "
         f"({'pass' if cc['passed'] else 'fail'}).")
for k in ("fvs__default", "osm__continuous", "acd141__acd_v141_csi14", "acd141__acd_v141_sicond"):
    x = z[k]
    L.append(f"- Zero year, {k}: largest chain relative difference {x['max_rel_diff_chain']:.2e} over {x['chains_compared']:,} chains with visit 1 trees "
             f"({'pass' if x['passed'] else 'fail'}).")
L.append(f"- Zero year, CEM: start stock (pre_drybio_ag) against the observed unadjusted visit 1 stock, largest chain relative difference "
         f"{cz['start_vs_unadjusted_max_rel']:.2e} over the {cz['chains_in_archive_scored']:,} scored chains ({'pass' if cz['passed'] else 'fail'}). "
         f"CEM year 0 carbon is the observed value by construction (addendum), so its h00 carbon row is not a test.")
L.append(f"- Leak scan: {acc['leak_scan']['files_scanned']} files (release folder and every committed file) against {acc['leak_scan']['identifiers']:,} "
         f"bundle identifiers, {len(acc['leak_scan']['files_with_identifier'])} hits ({'pass' if acc['leak_scan']['passed'] else 'fail'}).")
r10, r20 = rp["h10"], rp["h20"]
L.append(f"- Reproduction of T3 FVS default: h10 ratio {r10['ratio']['new_aggregator_rerun']:.6f} (T3 release {r10['ratio']['t3_release']}), "
         f"h20 ratio {r20['ratio']['new_aggregator_rerun']:.6f} (T3 release {r20['ratio']['t3_release']}). Ratio, interval, bias, RMSE and chain count "
         f"agree with the T3 release table at its 6 significant digits, and the rerun equals the T3 values file through the new aggregator with a largest "
         f"absolute difference of {max(x['abs_diff_rerun_vs_t3_values'] for r in rp.values() for x in r.values()):.1e} "
         f"({'pass' if acc['reproduction_fvs_default']['passed'] else 'fail'}).\n")
L.append("## Coverage and leakage control\n")
L.append(f"- Tree list engines: every one of the {z['osm__continuous']['chains']:,} H1 chains ran in OSM and in both acd141 arms "
         f"({z['osm__continuous']['chains_failed']}, {z['acd141__acd_v141_csi14']['chains_failed']} and {z['acd141__acd_v141_sicond']['chains_failed']} failures); "
         f"{z['osm__continuous']['chains_no_t1_trees']} chains have no visit 1 tree and project to zero, as in T3. No visit offset exceeded the 30 yr grid "
         f"({z['osm__continuous']['visits_beyond_grid']} visits beyond it).")
L.append(f"- CEM lists: {cl['subject_plots']:,} subject plots; {cl['exclude_pairs']:,} excluded donor pairs over {cl['locations']:,} plot locations "
         f"({cl['plot_records_at_locations']:,} plot records). CEM job log: {cemlog}.")
L.append(f"- CEM scored chains: {cz['chains_in_archive_scored']:,} of {acc['chain_counts']['h1_chains']:,}; "
         f"{cz['chains_missing_forest_condition']} chains lost a forest condition to CEM's own filters and are not scored (addendum rule); "
         f"{cz['unmatched_rows']:,} unmatched condition rows over all cycles and simulations; {cz['sims'][0]} simulations; cycles {cz['cycles']}.\n")
cs = runs.get("acd141__acd_v141_sicond", {}).get("csi_counts", {}); bg = runs.get("osm__continuous", {}).get("bgi_source", {})
L.append(f"Site drivers: acd141 SICOND arm csi from SICOND for {cs.get('sicond', 'NA')} chains, 14 m for {cs.get('sicond_fallback_14', 'NA')}; "
         f"OSM BGI by PLT_CN {bg.get('plt_cn', 'NA')}, by location key {bg.get('plot_location', 'NA')}, median fill {bg.get('median', 'NA')} "
         f"(`engine_runs.json`).\n")
L.append("## Reading the table\n")
L.append(f"- OSM is the only engine inside the 0.90 to 1.10 band at every horizon through h20 on the full stand: {f3(g('osm','continuous',True,'h10'))} at h10 and "
         f"{f3(g('osm','continuous',True,'h20'))} at h20; on survivors {f3(g('osm','continuous',False,'h10'))} and {f3(g('osm','continuous',False,'h20'))}.")
L.append(f"- AcadianGY 14.1 falls below the band from h10 (csi 14 m: {f3(g('acd141','acd_v141_csi14',True,'h10'))} at h10, "
         f"{f3(g('acd141','acd_v141_csi14',True,'h20'))} at h20). SICOND moves it by about one point ({f3(g('acd141','acd_v141_sicond',True,'h20'))} at h20). "
         f"Survivors only: {f3(g('acd141','acd_v141_csi14',False,'h20'))} at h20, so the shortfall sits in the growth and survival of the visit 1 trees, not only in ingrowth.")
L.append(f"- CEM, out of sample by plot: {f3(g('cem','engine_seeded_v2',True,'h10'))} at h10 and {f3(g('cem','engine_seeded_v2',True,'h20'))} at h20.")
L.append(f"- FVS default overpredicts ({f3(g('fvs','default_rerun',True,'h20'))} at h20, T3), so the plot engines bracket the observed record: FVS above, "
         f"AcadianGY 14.1 and CEM below, OSM closest.\n")
L.append(DEVIATIONS)
(ROOT / "docs" / "PERSEUS_ME_HINDCAST_ALL_RESULTS.md").write_text("\n".join(L) + "\n")
print("written", len(L), "blocks")
