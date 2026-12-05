#!/usr/bin/env python3
# lineage: source tools/v23_D/verify_c5.py, original md5 12032d85dd2242cee7c9988badf041f4
# path roots, site names and scheduler ids replaced by PME_* variables or placeholders by reproduce/lineage/rewrite_frozen.py; logic otherwise unchanged; see reproduce/lineage/frozen_rewrite.tsv
"""PERSEUS-ME v2.3 track D checks (prereg section 7, item 4): second code path for every C5 ratio and S, row shuffle.
Second path: plain pandas groupby pair means from the raw pair rows (model rate = fvs_surv or fvs_mort / cycle x 0.00112085,
no gate_pairs import, no matrix arithmetic), S recomputed from those ratios with the area weights of the checks file.
Shuffle: every array of c5_a.npz equals c5_s.npz. Writes OUT/c5_verify.json (aggregates only).
usage: verify_c5.py CFG_JSON
"""
import json, sys
from pathlib import Path
import numpy as np
import pandas as pd

cfg = json.loads(Path(sys.argv[1]).read_text()); out = Path(cfg["out"])
chk = json.loads((out / "c5_a_checks.json").read_text()); doms = chk["domains"]; aw = dict(zip(doms, chk["area_weights"]))
ft = pd.read_csv((__import__("os").environ.get("PME_HOME", __import__("os").path.expanduser("~/perseus_me")) + "/ext/FIA/ENTIRE_REF_FOREST_TYPE.csv")); f2g = dict(zip(ft.VALUE.astype(int), ft.TYPGRPCD.astype(int)))
kept = [int(d) for d in doms if d != "other"]
P = pd.read_csv(cfg["treated_pairs"], dtype={"pair_id": str})
P["dom"] = [str(f2g.get(int(x), 999)) if pd.notna(x) and f2g.get(int(x), 999) in kept else "other" for x in P.FORTYPCD]
RAT = pd.read_csv(out / "c5_a_ratios.csv"); PTS = pd.read_csv(out / "c5_a_points.csv")
OB = {"a1b": ("obs_gg_a1", "obs_mort", "obs_net_a1b"), "pair_rule": ("obs_gg", "obs_mort", "obs_net"), "fia_std": ("obs_gg_std", "obs_mort", "obs_net_std")}
QS = ("gross_growth", "mortality", "net_growth")
res = dict(ratio_max_abs_diff={}, S_max_abs_diff={}, n_ratios_compared=0)
for run in cfg["runs"]:
    x = pd.read_csv(run["rows"], dtype={"pair_id": str}); x = x[x.arm == run.get("rows_arm", run["arm"])]
    x = x[x.ok.astype(str).str.lower().isin(["true", "1"])]
    g = x.fvs_surv / x.cycle * 0.00112085; mo = x.fvs_mort / x.cycle * 0.00112085
    M = pd.DataFrame({"pair_id": x.pair_id.values, "gross_growth": g.values, "mortality": mo.values, "net_growth": (g - mo).values})
    X = P.merge(M, on="pair_id")
    worst, worst_s = 0.0, 0.0
    for samp, sub in (("all", X), ("prereg_sample", X[~X.t40.astype(bool)])):
        for var, cols in OB.items():
            E = {}
            for q, oc in zip(QS, cols):
                gm = sub.groupby("dom")[q].mean(); go = sub.groupby("dom")[oc].mean(); gn = sub.groupby("dom").size()
                r = {d: np.log(max(gm[d], 0.01 * go[d]) / go[d]) for d in gm.index if gn[d] >= 30}
                r["statewide"] = np.log(max(sub[q].mean(), 0.01 * sub[oc].mean()) / sub[oc].mean())
                E[q] = r
                for d, v in r.items():
                    row = RAT[(RAT.engine == run["engine"]) & (RAT.arm == run["arm"]) & (RAT["sample"] == samp) & (RAT.observed == var) & (RAT.quantity == q) & (RAT.domain == d)]
                    worst = max(worst, abs(float(row.ratio.iloc[0]) - np.exp(v)) / np.exp(v)); res["n_ratios_compared"] += 1
            s_state = np.mean([abs(E[q]["statewide"]) for q in QS])
            s_dom = np.mean([sum(aw[d] * abs(E[q][d]) for d in E[q] if d != "statewide") / sum(aw[d] for d in E[q] if d != "statewide") for q in QS])
            for vname, s in ((var + ("" if samp == "all" else "_prereg_sample"), s_dom), (var + "_statewide" + ("" if samp == "all" else "_prereg_sample"), s_state)):
                row = PTS[(PTS.engine == run["engine"]) & (PTS.arm == run["arm"]) & (PTS.variant == vname)]
                worst_s = max(worst_s, abs(float(row.S.iloc[0]) - s))
    res["ratio_max_abs_diff"][f"{run['engine']}.{run['arm']}"] = worst; res["S_max_abs_diff"][f"{run['engine']}.{run['arm']}"] = worst_s
za, zs = np.load(out / "c5_a.npz"), np.load(out / "c5_s.npz")
res["shuffle_keys_equal"] = sorted(za.files) == sorted(zs.files)
res["shuffle_max_abs_diff"] = float(max(np.nanmax(np.abs(za[k].astype(float) - zs[k].astype(float))) if za[k].size else 0.0 for k in za.files))
res["passed"] = bool(max(res["ratio_max_abs_diff"].values()) < 1e-9 and max(res["S_max_abs_diff"].values()) < 1e-9 and res["shuffle_keys_equal"] and res["shuffle_max_abs_diff"] == 0.0)
(out / "c5_verify.json").write_text(json.dumps(res, indent=1)); print(json.dumps(res, indent=1))
