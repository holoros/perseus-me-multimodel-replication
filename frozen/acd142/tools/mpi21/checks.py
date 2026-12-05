#!/usr/bin/env python3
"""MPI v2.1 acceptance checks of the compute items (docs/PERSEUS_ME_MPI21_ADDENDUM.md F2, F3, F4).
Reads the mode 700 run folders, writes MPI21/checks_<item>.json with aggregates only (counts, ratios, equality flags).
Usage: checks.py f2|f3|f4 R MPI21"""
import filecmp, json, sys
from pathlib import Path
import numpy as np
import pandas as pd


def same_frame(a, b):
    a = a.reset_index(drop=True); b = b.reset_index(drop=True)
    if list(a.columns) != list(b.columns) or len(a) != len(b):
        return dict(equal=False, why=f"shape or columns differ: {a.shape} vs {b.shape}")
    num = [c for c in a.columns if pd.api.types.is_numeric_dtype(a[c]) and pd.api.types.is_numeric_dtype(b[c])]
    d = float(np.nanmax(np.abs(a[num].to_numpy(float) - b[num].to_numpy(float)))) if num and len(a) else 0.0
    return dict(equal=bool(a.equals(b)), max_abs_numeric_diff=d, rows=len(a))


def f2(R, M):
    out = {}
    g0 = pd.read_parquet(R / "bakuzis/restricted/plot_groups.parquet")
    for nm in ("plot_groups_fvs.parquet", "plot_groups_osm.parquet", "plot_groups.parquet"):
        f = M / "restricted/bakuzis" / nm
        out[f"groups_equal_T6_{nm}"] = same_frame(pd.read_parquet(f), g0)["equal"] if f.exists() else "missing"
    a, b = M / "work/bakuzis/traj__fvs__default.csv", R / "bakuzis/work/traj__fvs__default.csv"
    out["fvs_default_traj_vs_T6"] = dict(bytes_equal=filecmp.cmp(a, b, shallow=False), **same_frame(pd.read_csv(a), pd.read_csv(b))) if a.exists() else "missing"
    old = pd.read_csv(R / "fixes/bakuzis_v2/release/bakuzis_scores.csv"); new = pd.read_csv(M / "bakuzis_v2/release/bakuzis_scores.csv")
    keys = set(zip(old.engine, old.arm))
    sub = new[[k in keys for k in zip(new.engine, new.arm)]]
    out["trackC_rows_reproduced"] = same_frame(sub, old)
    out["new_arms_rows"] = {f"{e}/{a}": int(((new.engine == e) & (new.arm == a)).sum()) for e, a in
                            (("fvs", "default_growcal"), ("osm", "continuous_mortcal"), ("acd141", "acd_v141_csi14_mortcal"))}
    for e, a in (("fvs", "default_growcal"), ("osm", "continuous_mortcal"), ("acd141", "acd_v141_csi14_mortcal")):
        f = M / f"work/bakuzis/meta__{e}__{a}.json"
        if f.exists():
            m = json.loads(f.read_text())
            out[f"meta_{e}_{a}"] = {k: m.get(k) for k in ("sampled_plots", "stands", "stands_ok", "stands_failed", "failures", "plots_with_values", "wall_s", "mortcal")}
        h = new[(new.engine == e) & (new.arm == a)]
        h = h[~h.relation.str.startswith("R5")]
        ev = int(h.groups_evaluated.sum()); tot = int((h.groups_evaluated + h.groups_not_evaluated).sum()); fl = int(h.groups_flagged.sum())
        out[f"realism_noR5_{e}_{a}"] = dict(evaluated=ev, total=tot, flagged=fl, realism=(ev - fl) / ev if ev else None, coverage=ev / tot if tot else None)
    return out


def f3(R, M):
    out = {}
    s = M / "restricted/h1_smoke/acd141__acd_v141_sicond__chain.parquet"
    if s.exists():
        S = pd.read_parquet(s); A = pd.read_parquet(R / "hindcast_all/restricted/values/acd141__acd_v141_sicond__chain.parquet")
        A = A[A.chain_id.isin(set(S.chain_id))]
        k = ["chain_id", "offset"]
        out["h1_identity_smoke"] = dict(chains=int(S.chain_id.nunique()), **same_frame(S.sort_values(k), A.sort_values(k)[S.columns]),
                                        note="agc differs by design: --max-chains fits the recruit carbon factors on the subset only; agb columns compared below")
        out["h1_identity_smoke_agb"] = {c: float(np.nanmax(np.abs(S.sort_values(k)[c].values - A.sort_values(k)[c].values))) for c in ("agb_full", "agb_surv")}
    f = M / "restricted/h1_values/acd141__acd_v141site__chain.parquet"
    if f.exists():     # full chain set: the site arm against track A acd_v141_sicond (no visit 1 condition carries TRTCD 10)
        S = pd.read_parquet(f); A = pd.read_parquet(R / "hindcast_all/restricted/values/acd141__acd_v141_sicond__chain.parquet")
        k = ["chain_id", "offset"]
        out["h1_site_full_vs_trackA_sicond"] = dict(chains=int(S.chain_id.nunique()), **same_frame(S.sort_values(k), A.sort_values(k)[S.columns]))
    for nm in ("h1_smoke/acd141__acd_v141_sicond_meta.json", "h1_values/acd141__acd_v141site_meta.json"):
        f = M / "restricted" / nm
        if f.exists():
            m = json.loads(f.read_text())
            out[nm] = {k: m.get(k) for k in ("arm", "chains", "chains_ok", "chains_failed", "chains_no_t1_trees", "csi_counts", "managed0", "wall_s", "failure_notes")}
    G = M / "work/gate_acd141site"
    if (G / "gate_verdicts.csv").exists():
        n = pd.read_csv(G / "gate_verdicts.csv"); o = pd.read_csv(R / "fixes/c1/acd141site_c1/gate_verdicts.csv")
        q = ["stock", "gross_growth", "mortality", "net_growth"]
        nn = n[n.quantity.isin(q)].set_index("quantity"); oo = o[o.quantity.isin(q)].set_index("quantity")
        out["gate_vs_registered_acd141site_c1"] = {x: dict(ratio_new=float(nn.ratio[x]), ratio_registered=float(oo.ratio[x]),
                                                           rel_diff=float(nn.ratio[x] / oo.ratio[x] - 1)) for x in q if x in nn.index and x in oo.index}
    sr = sorted((M / "restricted/stand_results").glob("stand_results__*.parquet"))
    if sr:
        X = pd.read_parquet(sr[0]); out["stand_results"] = dict(file=sr[0].name, rows=len(X), columns=list(X.columns))
    for f in sorted(G.glob("*meta*.json")):
        m = json.loads(f.read_text()); out[f"gate_{f.name}"] = {k: m[k] for k in m if k in ("stands_ok", "stands_failed", "site_c1", "failures", "wall_s", "managed0_conditions")}
    return out


def f4(R, M):
    C = M / "cbm_af"; out = {}
    fs = ("pools.csv", "flux.csv", "harvest.csv", "eventstats.csv", "extra.csv", "run_meta.json")
    out["runA_vs_runB_gate_bytes"] = {f: filecmp.cmp(C / "runA/gate" / f, C / "runB/gate" / f, shallow=False) for f in fs if (C / "runA/gate" / f).exists()}
    ga, gb = pd.read_csv(C / "runA/out/gate_components.csv"), pd.read_csv(C / "runB/out/gate_components.csv")
    out["runA_vs_runB_components_equal_except_run_id_label"] = bool(ga.drop(columns="run_id").equals(gb.drop(columns="run_id")))
    out["runA_vs_runB_verdicts_bytes"] = filecmp.cmp(C / "runA/out/gate_verdicts.csv", C / "runB/out/gate_verdicts.csv", shallow=False)
    out["runA_vs_trackC_c2_runA_gate_bytes"] = {f: filecmp.cmp(C / "runA/gate" / f, R / "fixes/c2/runA/gate" / f, shallow=False)
                                                for f in fs if (R / "fixes/c2/runA/gate" / f).exists()}
    q = ["stock", "gross_growth", "mortality", "net_growth"]
    rel = pd.read_csv(R / "release_perseus/gate_verdicts.csv")
    rel = rel[(rel.gate_type == "totals") & (rel.engine == "cbm_af") & rel.quantity.isin(q)].drop_duplicates("quantity").set_index("quantity")
    ru = pd.read_csv(C / "registered_unseeded_verdicts.csv"); ru = ru[ru.quantity.isin(q)].set_index("quantity")
    out["registered_scorer_reproduces_release"] = {x: dict(ratio_equal=bool(ru.ratio[x] == rel.ratio[x]), engine_value_equal=bool(ru.engine_value[x] == rel.engine_value[x]),
                                                         ratio_rel_diff=float(ru.ratio[x] / rel.ratio[x] - 1)) for x in q}
    sv = pd.read_csv(C / "runA/out/gate_verdicts.csv"); sv = sv[sv.quantity.isin(q)].set_index("quantity")
    out["seeded_vs_registered"] = {x: dict(engine_value_seeded=float(sv.engine_value[x]), engine_value_registered=float(rel.engine_value[x]),
                                           ratio_seeded=float(sv.ratio[x]), ratio_registered=float(rel.ratio[x])) for x in q}
    out["passed"] = bool(all(out["runA_vs_runB_gate_bytes"].values()) and out["runA_vs_runB_components_equal_except_run_id_label"] and out["runA_vs_runB_verdicts_bytes"]
                         and all(v["ratio_equal"] and v["engine_value_equal"] for v in out["registered_scorer_reproduces_release"].values()))
    return out


if __name__ == "__main__":
    item, R, M = sys.argv[1], Path(sys.argv[2]), Path(sys.argv[3])
    res = {"f2": f2, "f3": f3, "f4": f4}[item](R, M)
    (M / f"checks_{item}.json").write_text(json.dumps(res, indent=1, default=str))
    print(json.dumps(res, indent=1, default=str)[:6000])
