#!/usr/bin/env python3
# lineage: source tools/mpi23/other23.py, original md5 dcc36dd658ae4b3fc1ef31d6bc191f63
# path roots, site names and scheduler ids replaced by PME_* variables or placeholders by reproduce/lineage/rewrite_frozen.py; logic otherwise unchanged; see reproduce/lineage/frozen_rewrite.tsv
"""MPI v2.3 C5 table (track D rows, track T candidates, ensembles) and other-track status (E, F, G, B). Usage: other23.py"""
import json, subprocess
from pathlib import Path
import numpy as np
import pandas as pd

R = Path((__import__("os").environ.get("PME_HOME", __import__("os").path.expanduser("~/perseus_me")) + "/me_state")); REL = R / "mpi23/release"; W = R / "mpi23/work"
rows = []
for src, f in (("track D", R / "v23_D/release/c5_a_points.csv"), ("track T", R / "v23_T/release/c5_t_points.csv"), ("K3 ensemble", W / "c5ens/c5_a_points.csv")):
    p = pd.read_csv(f); p = p[p.variant.isin(["a1b", "a1b_statewide"])]
    if src == "track T":
        p = p[p.arm.str.endswith("_xf")]
    for r in p.itertuples():
        rows.append(dict(source=src, engine=r.engine, arm=r.arm, variant=r.variant, S=r.S, points=r.points, points_lo95=r.points_lo95, points_hi95=r.points_hi95, pairs=r.pairs,
                         in_sample=r.in_sample, note="candidate, C5 only, not an MPI row" if src == "track T" else ""))
pd.DataFrame(rows).to_csv(REL / "mpi23_c5_table.csv", index=False, float_format="%.6g")
m = pd.read_csv(W / "c5ens/c5ens_members.csv"); m.to_csv(REL / "mpi23_c5_ensemble_members.csv", index=False)
ot = {}
ot["track E cem_v3"] = "pair, H1 and totals gate runs complete (post_v3 POST_DONE; no run_pairs_v3, run_h1_gate_v3 or post_v3 process running at assembly); scored as a variant row on C1, C2, C3 (P1, P2)"
ot["track B climate"] = json.loads((R / "v23_B/release/verify.json").read_text()) if (R / "v23_B/release/verify.json").exists() else "not aggregated"
st = subprocess.run(["bash", str(Path.home() / "perseus_me/tracks/B/tools/v23_B/status.sh")], capture_output=True, text=True).stdout.strip().splitlines()
ot["track B cell status"] = st[2:]
c = pd.read_csv(R / "v23_B/release/contrast.csv"); ot["track B completed-cell contrast (perseus_rule / bau_fia_matched, no climate)"] = c.to_dict(orient="records")
F = R / "v23_f/scen"; fs = []
for sc, reg in (("scenarios", R / "rerun/fvs/scenarios/raw/trajectory.csv"), ("bau_fia_matched", R / "rerun/fvs/bau_fia_matched_c1/raw/trajectory.csv")):
    t = pd.read_csv(F / sc / "raw/trajectory.csv"); rg = pd.read_csv(reg)
    for e, b in (("default_estab", "default"), ("acd_default_estab", "acd_default")):
        for s_ in sorted(t[t.arm == e].scenario.unique()):
            x = t[(t.arm == e) & (t.scenario == s_)]; ag = x[x.pool == "ag_live"].set_index("year").value
            rb = rg[(rg.arm == b) & (rg.scenario == s_) & (rg.pool == "ag_live")].set_index("year").value
            fs.append(dict(arm=e, scenario=s_, sprout_stems_max=float(x[x.pool == "sprout_stems_all_sizes"].value.max()),
                           sprout_ag_live_max_Tg=float(x[x.pool == "sprout_ag_live_in_ag_live"].value.max()), ag_live_2075_rel_to_base=float(ag[2075] / rb[2075])))
meta = json.loads((F / "scenarios/raw/scenario_meta.json").read_text())
ot["track F establishment"] = dict(finding="establishment fired: FVS stump sprouting (partial establishment model strp; no automatic ingrowth or regeneration) adds sprout records after every cut; no cut in the 10 yr gate, the untreated pairs or H1, so those outputs equal the base arm (checked: pair rates and C1 domain totals in the hook, H1 values to 7e-12); arms scored as variants",
    scenario_meta_estab_arms=meta.get("estab_arms"), rows=fs)
pd.DataFrame(fs).to_csv(REL / "mpi23_trackF_establishment_check.csv", index=False, float_format="%.6g")
ot["track G"] = "diagnostic only (g1 to g3 tables in me_state/v23_G/release); no score rows"
(REL / "mpi23_other_tracks.json").write_text(json.dumps(ot, indent=1, default=float)); print(json.dumps(ot, indent=1, default=float)[:2500])
print(pd.DataFrame(rows).to_string())
