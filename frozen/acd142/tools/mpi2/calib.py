#!/usr/bin/env python3
"""MPI v2 plan section 4: T5 bau_fia_matched calibration arithmetic (tools/perseus_me_rerun/rerun_tables.py calib_runs).
Window share = mean removals of the periods 2025-2030 and 2030-2035 over the 2025 ag_live stock (both Tg dry, per year).
Pilot (k_r = 1): k_r = R* x S2025 / W(1). With a first run (k1, s1) and the pilot (1, s0): secant k2 = k1 + (R* - s1)(k1 - 1)/(s1 - s0).
Usage: calib.py RUN_DIR [RUN_DIR2 K1]   (RUN_DIR holds trajectory.csv and scenario_removals.csv)"""
import json, sys
from pathlib import Path
import pandas as pd

TARGET = 0.012620646080628106; LO, HI = 0.01103815982585799, 0.01420313233539822


def share(d):
    d = Path(d); Rm = pd.read_csv(d / "scenario_removals.csv"); T = pd.read_csv(d / "trajectory.csv"); out = {}
    for arm, g in Rm[(Rm.scenario == "bau_fia_matched") & Rm.period.isin(["2025-2030", "2030-2035"])].groupby("arm"):
        s0 = float(T[(T.arm == arm) & (T.scenario == "bau_fia_matched") & (T.year == 2025) & (T.pool == "ag_live")].value.iloc[0])
        w = float(g.removals_tg_yr.mean()); out[arm] = dict(window_removals_Tg_dry_yr=w, stock2025_Tg_dry=s0, share=w / s0)
    return out


if __name__ == "__main__":
    p = share(sys.argv[1]); res = {}
    for arm, v in p.items():
        r = dict(pilot=v, kr_first=TARGET * v["stock2025_Tg_dry"] / v["window_removals_Tg_dry_yr"])
        if len(sys.argv) > 3:
            f = share(sys.argv[2])[arm]; k1 = float(sys.argv[3]); s0, s1 = v["share"], f["share"]
            r.update(first=f, k1=k1, rel_to_target=s1 / TARGET - 1, in_fia_interval=LO <= s1 <= HI, secant_needed=abs(s1 / TARGET - 1) > 0.01,
                     kr_secant=k1 + (TARGET - s1) * (k1 - 1.0) / (s1 - s0))
        res[arm] = r
    print(json.dumps(res, indent=1))
