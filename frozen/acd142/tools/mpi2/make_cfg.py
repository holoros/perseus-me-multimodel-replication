#!/usr/bin/env python3
# lineage: source tools/mpi2/make_cfg.py, original md5 fa9b10ee155ce3242545363310f8ac1b
# path roots, site names and scheduler ids replaced by PME_* variables or placeholders by reproduce/lineage/rewrite_frozen.py; logic otherwise unchanged; see reproduce/lineage/frozen_rewrite.tsv
"""MPI v2 run configuration: A1 per pair values, per plot bau_fia_matched values of the new rows and the scenario run folders
of the recalibrated arms (released calibration run per arm: c1 when the secant correction was run, else first).
Usage: make_cfg.py OUT_JSON ACD_TAG"""
import json, sys
from pathlib import Path
R = Path((__import__("os").environ.get("PME_HOME", __import__("os").path.expanduser("~/perseus_me")) + "/me_state")); S = R / "mpi2/scen"; PV = R / "mpi2/plotlevel/plot_values"
acd = sys.argv[2]
cfg = dict(ext=dict(a1_pairs=str(R / "mpi2/plotlevel/a1/a1_pairs.parquet"), bfm_plot_values={
               "acd141|acd_v141site": str(R / "fixes/c1/plot_values/acd141site_c1/acd141__acd_v141site__bau_fia_matched.parquet"),
               "osm|segmented_mortcal": str(PV / "osm_c1/osm__segmented_mortcal__bau_fia_matched.parquet"),
               "fvs|default_growcal": str(PV / "fvs_c1/fvs__default_growcal__bau_fia_matched.parquet"),
               "acd141|acd_v141_mortcal": str(PV / f"acd141_{acd}/acd141__acd_v141_mortcal__bau_fia_matched.parquet")}),
           scen={"osm|segmented_mortcal": dict(dirs=[str(S / "osm_frozen/scenarios"), str(S / "osm_c1/scenarios")], arm_in_runs="segmented_mortcal"),
                 "fvs|default_growcal": dict(dirs=[str(S / "fvs_frozen/raw"), str(S / "fvs_c1/raw")], arm_in_runs="default_growcal"),
                 "acd141|acd_v141_mortcal": dict(dirs=[str(S / "acd141_frozen/scenarios"), str(S / f"acd141_{acd}/scenarios")], arm_in_runs="acd_v141_mortcal")})
Path(sys.argv[1]).write_text(json.dumps(cfg, indent=1))
print(json.dumps(cfg, indent=1))
