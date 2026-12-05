#!/usr/bin/env python3
# lineage: source tools/mpi22/landis_orient.py, original md5 e758199812c96db7fd6803f901eedb41
# path roots, site names and scheduler ids replaced by PME_* variables or placeholders by reproduce/lineage/rewrite_frozen.py; logic otherwise unchanged; see reproduce/lineage/frozen_rewrite.tsv
"""MPI v2.2 LANDIS orientation check (track I finding 1): (1) does any LANDIS value of the MPI pass through a per cell join to
forest type domains? score.py treats landis as a statewide engine (STATEWIDE set: C1 from gate_verdicts, C4 from trajectory_all)
and t4_hook takes the statewide trajectory; the released v2.1 pillar_details carry no LANDIS domain row. (2) statewide totals:
sums of the registered bau_fia_matched TotalBiomass maps at years 0 and 25 as read and with rows reversed, against the
trajectory_all values used by P5 (Tg C = Tg dry x carbon factor). Aggregates only. Usage: landis_orient.py OUT_JSON"""
import json, re, sys
from pathlib import Path
import numpy as np
import pandas as pd
import rasterio

R = Path((__import__("os").environ.get("PME_HOME", __import__("os").path.expanduser("~/perseus_me")) + "/me_state")); ROOT = Path(__file__).resolve().parents[2]
out = {}
src = (ROOT / "tools/score/score.py").read_text()
m = re.search(r"STATEWIDE = \{(.*?)\}", src); out["score_py_STATEWIDE_contains_landis"] = '("landis", "registered_tables")' in m.group(1)
hook = (ROOT / "tools/composite/t4_hook.py").read_text(); out["t4_hook_landis_from_trajectory_all_statewide"] = 'for eng, arm in (("landis", "registered_tables")' in hook
pdl = pd.read_csv(R / "mpi21/release/pillar_details.csv"); pl = pdl[pdl.engine == "landis"]
out["mpi21_pillar_details_landis_domains"] = sorted(set(pl.domain.dropna().astype(str)))
CF = float(json.loads((R / "release_perseus/carbon_factor.json").read_text())["carbon_factor"])
run = R / "rerun/landis/runs/bau_fia_matched"; cell = float(pd.read_csv(run / "build_summary.csv").cell_m.iloc[0])
tr = pd.read_csv(R / "rerun/release/trajectory_all.csv"); t = tr[(tr.engine == "landis") & (tr.scenario == "bau_fia_matched")].set_index("year").ag_live_TgC
rows = []
for yr, step in ((2025, 0), (2050, 25)):
    with rasterio.open(run / f"output/biomass/biomass-TotalBiomass-{step}.tif") as r:
        v = r.read(1, masked=True).astype("float64")
    s_read = float(np.ma.sum(v)) * cell ** 2 / 1e12; s_rev = float(np.ma.sum(v[::-1, :])) * cell ** 2 / 1e12
    rows.append(dict(year=yr, step=step, map_sum_as_read_Tg=s_read, map_sum_rows_reversed_Tg=s_rev, trajectory_all_TgC=float(t[yr]),
                     trajectory_over_CF_Tg=float(t[yr]) / CF, rel_diff_read_vs_trajectory=abs(s_read - float(t[yr]) / CF) / s_read))
out["statewide_bau_fia_matched"] = rows
out["index_2050_2025_maps"] = rows[1]["map_sum_as_read_Tg"] / rows[0]["map_sum_as_read_Tg"]; out["index_2050_2025_trajectory"] = float(t[2050] / t[2025])
out["passed"] = bool(out["score_py_STATEWIDE_contains_landis"] and out["t4_hook_landis_from_trajectory_all_statewide"]
                     and set(out["mpi21_pillar_details_landis_domains"]) <= {"statewide"}
                     and all(r["map_sum_as_read_Tg"] == r["map_sum_rows_reversed_Tg"] and r["rel_diff_read_vs_trajectory"] < 1e-9 for r in rows))
Path(sys.argv[1]).write_text(json.dumps(out, indent=1)); print(json.dumps(out, indent=1))
