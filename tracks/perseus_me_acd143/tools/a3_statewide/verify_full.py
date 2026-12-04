#!/usr/bin/env python3
# lineage: source tracks/acd143/tools/a3_statewide/verify_full.py, original md5 e56e094f08dfcd40a5271c7c56305a63
# rewritten by reproduce/lineage/rewrite_withheld.py (path roots replaced by PME_* environment variables or expanduser forms); logic otherwise unchanged; see reproduce/lineage/withheld_rewrite.tsv
"""A3: verification of a statewide acd143 run folder. Aggregates only. usage: verify_full.py TAG"""
import glob, json, os, sys
import numpy as np
import pandas as pd
A = os.environ["PME_A3_WORK"]; tag = sys.argv[1]; D = f"{A}/out/{tag}"
m = json.load(open(f"{D}/engine_meta.json"))
print("stands", m["stands"], "ok", m["stands_ok"], "failures", m["failures"], "wall_s", m["wall_s"], "stock0_vs_fia_max_rel", m["stock0_engine_vs_fia_max_rel"])
print("input_coverage_stands", m.get("input_coverage_stands"), "csi_q", m.get("csi_quantiles_m"), "switches", m.get("switches"))
R = pd.read_csv(f"{D}/scenarios/scenario_removals.csv"); T = pd.read_csv(f"{D}/scenarios/trajectory.csv")
nh = R[R.scenario == "no_harvest"]; print("no_harvest removals max (Tg/yr)", float(nh.removals_tg_yr.abs().max()), "periods", len(nh))
print("scenarios", sorted(R.scenario.unique()))
g = pd.read_csv(f"{D}/gate_components.csv"); print("gate rows", len(g), "removals", float(g[g.quantity == "removals"].value.iloc[0]), "net_closure", float(g[g.quantity == "net_closure"].value.iloc[0]))
ag = T[(T.pool == "ag_live")].pivot_table(index="scenario", columns="year", values="value"); print(ag[[2025, 2050, 2075]].round(2).to_string())
pv = sorted(glob.glob(f"{A}/out/plot_values/{tag}/*.parquet")); print("plot value files", len(pv), [os.path.basename(x).split("__")[-1][:-8] for x in pv])
if pv:
    x = pd.read_parquet(pv[0]); print("plot rows", len(x), "plots unique", x.PLT_CN.nunique())
sr = glob.glob(f"{A}/out/stand_results/{tag}/*.parquet"); print("stand_results files", len(sr), "rows", len(pd.read_parquet(sr[0])) if sr else 0)
ad = f"{A}/work/audit/{tag}"
if os.path.isdir(ad):
    au = pd.concat([pd.read_csv(f, dtype={"stand_id": str}) for f in sorted(glob.glob(ad + "/*.audit.csv"))]); cl = pd.concat([pd.read_csv(f, dtype={"stand_id": str}) for f in sorted(glob.glob(ad + "/*.cutlog.csv"))])
    fl = [pd.read_csv(f) for f in glob.glob(ad + "/*.fail.csv")]
    print("audit stands", len(au), "esi", int(au.esi_finite.sum()), "sdib", int(au.sdib_used.sum()), "eco", int(au.eco_set.sum()), "failed", int(sum(len(y) for y in fl)))
    print("cuts logged", len(cl), "thin_year==offset all:", bool((cl.thin_year == cl.offset).all()), "by mgmt", cl.groupby("mgmt").size().to_dict())
print("ckpt chunks", len(glob.glob(f"{A}/work/ckpt/{tag}/*.pkl")))
