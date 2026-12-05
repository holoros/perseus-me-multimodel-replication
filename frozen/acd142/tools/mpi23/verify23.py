#!/usr/bin/env python3
# lineage: source tools/mpi23/verify23.py, original md5 f473a3d4e201baf7ca3758db40a299ca
# path roots, site names and scheduler ids replaced by PME_* variables or placeholders by reproduce/lineage/rewrite_frozen.py; logic otherwise unchanged; see reproduce/lineage/frozen_rewrite.tsv
"""MPI v2.3 second code path (track K3). Independent of score.py BD/dom_matrix, pair_table, ext23 and score_all2:
(a) C2 statewide ratios on P* of the new rows (cem_v3, establishment arms) and of E5_recal, pandas pair means from the raw
    pair rows (track C out of fold rows for the recalibrated members);
(b) E5_recal common basis P1 (C1 statewide from the T4 table model values, C2 by domain on P*), P2 (C3 statewide from the dumped
    member chain values with fiaest.Design.total; points from the statewide ratios is not the registered S, so the check is
    on the C3 statewide ratios), P4 (pandas Spearman of member mean scenario rows), P5 (mean of member statewide indices);
(c) fia_curves P5 S (both views) against track A's own draws file (track A code path);
(d) cem_v3 C1 statewide ratios against track E's gate ratios (work/c1_ratios.csv);
(e) establishment arms: P4 rho (pandas ranks of the raw scenario trajectories) and statewide P5 index (Design.total);
(f) E9_all common basis P5 (members' statewide indices incl. fia_curves level).
Writes release/mpi23_verify_second_path.json. Usage: verify23.py"""
import json, sys
from pathlib import Path
import numpy as np
import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parents[2]
for p in ("workflow/scripts", "tools/mpi2", "tools/composite", "tools/score"):
    sys.path.insert(0, str(ROOT / p))
from fiaest import Design  # noqa: E402
import score as S  # noqa: E402
import mpi2 as M2  # noqa: E402

R = Path((__import__("os").environ.get("PME_HOME", __import__("os").path.expanduser("~/perseus_me")) + "/me_state")); G = R / "mpi23"; W = G / "work"; REL = G / "release"; KP = 0.00112085
pts = lambda s: 100.0 * max(0.0, 1.0 - (np.exp(s) - 1.0) / 0.5)  # noqa: E731
le = lambda m, f: np.log(max(m, 0.01 * f) / f)  # noqa: E731


def main():
    cmp = {}
    cb = pd.read_csv(REL / "mpi23_common_basis_scores.csv").set_index(["engine", "arm"]); bd = pd.read_csv(REL / "mpi23_by_domain_scores.csv").set_index(["engine", "arm"])
    rat = pd.read_csv(W / "mpi23_a_ratios.csv"); rs = rat[rat.domain == "statewide"]
    chk = json.loads((W / "mpi23_a_checks.json").read_text()); c = 1.0 - chk["phi_state"]
    kc = json.loads((W / "mpi23_cfg_a.json").read_text()); V3 = kc["v23"]; xc = json.loads((W / "ext_cfg.json").read_text()); ov = xc["v23c_override"]
    pr = Path((__import__("os").environ.get("PME_HOME", __import__("os").path.expanduser("~/perseus_me")) + "/pairs"))
    def pairs(f, arm=None, fol=False):
        x = pd.read_csv(f, dtype={"pair_id": str})
        if arm is not None and "arm" in x:
            x = x[x.arm == arm]
        x = x[x.ok.astype(str).str.lower().isin(["true", "1"])]
        n = lambda c_: pd.to_numeric(x[c_], errors="coerce")  # noqa: E731
        fac = c if fol else 1.0; g = (n("fvs_surv") / n("cycle") * KP * fac).values; m = (n("fvs_mort") / n("cycle") * KP * fac).values
        d = pd.DataFrame(dict(gg=g, mo=m, ne=g - m), index=x.pair_id.str.strip().values); return d[np.isfinite(d["ne"].astype(float))]
    MC = R / "mortcal/plotlevel/work"
    orig = {("osm", "segmented"): (R / "gate_t2/pairs_osm/pair_rows.csv", None), ("fvs", "default"): (pr / "me_state_std/pair_rows.csv", "default"),
            ("fvs", "fvsmodern_bayes"): (pr / "me_state_std/pair_rows.csv", "fvsmodern_bayes"), ("fvs", "study_recal"): (pr / "me_state_std/pair_rows.csv", "study_recal"),
            ("fvs", "acd_default"): (pr / "me_state_acd/pair_rows.csv", "acd_default"), ("acd141", "acd_v141"): (R / "gate_t2/pairs_acd141/pair_rows.csv", None),
            ("cem", "engine_seeded_v2"): (Path(kc["pairs"]["cem"]), None), ("cbm_gated", "FVS_FIAW_NEW"): (Path(kc["pairs"]["cbmg"]), "FVS_FIAW_NEW"),
            ("cbm_af", "papa2023"): (Path(kc["pairs"]["cbma"]), "papa2023"), ("fia_curves", "hybrid_fits"): (Path(kc["pairs"]["fia"]), "hybrid_fits"),
            ("landis", "registered_tables"): (Path(kc["pairs"]["landis_nofol"]), None)}
    M = {ea: pairs(f, a, ea[0] in ("landis", "cbm_gated", "cbm_af")) for ea, (f, a) in orig.items()}
    P = sorted(set.intersection(*[set(m.index) for m in M.values()]))
    M[("osm", "segmented_mortcal")] = pairs(ov["pairs"]["osm|segmented_mortcal"]["path"])
    M[("acd141", "acd_v141_mortcal")] = pairs(ov["pairs"]["acd141|acd_v141_mortcal"]["path"])
    M[("fvs", "default_growcal")] = pairs(ov["pairs"]["fvs|default_growcal"]["path"], "default_growcal")
    M[("cem", "cem_v3")] = pairs(V3["cemv3_pairs"], "cem_v3"); M[("fvs", "default_estab")] = pairs(V3["estab_pairs_std"], "default_estab")
    M[("fvs", "acd_default_estab")] = pairs(V3["estab_pairs_acd"], "acd_default_estab")
    A1 = pd.read_parquet(xc["a1_pairs"]); A1.index = A1.pair_id.str.strip()
    PB = pd.read_csv(pr / "me_state_std/pairs_built.csv", dtype={"pair_id": str}); PB.index = PB.pair_id.str.strip()
    def obs(ix):
        return pd.DataFrame(dict(gg=A1.loc[ix, "obs_gg_a1"].values, mo=PB.loc[ix, "obs_mort"].values,
                                 ne=np.where(A1.loc[ix, "has_grm"], A1.loc[ix, "grm_net_mgha"], A1.loc[ix, "obs_net"])), index=ix)
    cmp["P* pairs"] = (len(P), np.nan)
    for ea in [("cem", "cem_v3"), ("fvs", "default_estab"), ("fvs", "acd_default_estab")]:
        ix = [p for p in P if p in M[ea].index]; o = obs(ix)
        for q, cd in (("gross_growth", "gg"), ("mortality", "mo"), ("net_growth", "ne")):
            r = rs[(rs.engine == ea[0]) & (rs.arm == ea[1]) & (rs.component == "C2") & (rs.variant == "a1b_common") & (rs.quantity == q)].ratio
            cmp[f"C2 P* {ea[0]} {ea[1]} {q}"] = (float(M[ea].loc[ix, cd].mean() / o[cd].mean()), float(r.iloc[0]))
    rec = [("osm", "segmented_mortcal"), ("acd141", "acd_v141_mortcal"), ("fvs", "default_growcal"), ("fvs", "acd_default"), ("cem", "engine_seeded_v2")]
    o = obs(P); er = {}
    for q, cd in (("gross_growth", "gg"), ("mortality", "mo"), ("net_growth", "ne")):
        er[cd] = sum(M[ea].loc[P, cd] for ea in rec) / len(rec)
        r = rs[(rs.engine == "ensemble") & (rs.arm == "E5_recal") & (rs.component == "C2") & (rs.quantity == q)].ratio
        cmp[f"C2 P* E5_recal {q}"] = (float(er[cd].mean() / o[cd].mean()), float(r.iloc[0]))
    # E5_recal P1 common basis
    Z = np.load(W / "draws_a.npz"); doms = [str(d) for d in Z["domains"]]; aw = Z["aw"]
    cfg = yaml.safe_load((ROOT / "config/score/score_v1.yaml").read_text())
    ft = pd.read_csv(cfg["ref_forest_type"]["path"]); ft2grp = dict(zip(ft.VALUE.astype(int), ft.TYPGRPCD.astype(int))); kept = [int(d) for d in doms if d != "other"]
    pdm = PB.loc[P, "FORTYPCD"].map(lambda v: ft2grp.get(int(v), 999) if pd.notna(v) else 999).map(lambda g: str(g) if g in kept else "other").values
    s2 = []
    for cd in ("gg", "mo", "ne"):
        e = np.array([le(er[cd].values[pdm == d].mean(), o[cd].values[pdm == d].mean()) if (pdm == d).sum() >= 30 else np.nan for d in doms])
        s2.append(np.nansum(aw * np.nan_to_num(np.abs(e))) / aw[np.isfinite(e)].sum())
    t4 = pd.read_csv(W / "t4_a/scores_by_engine_domain.csv"); t4 = t4[(t4.component == "C1") & (t4.domain == "statewide")]
    s1 = []
    for q in ("gross_growth", "mortality", "net_growth"):
        v = [float(t4[(t4.engine == e) & (t4.arm == a) & (t4.quantity == q) & (t4.variant == "primary")].model_value.iloc[0]) for e, a in rec]
        f = float(t4[(t4.engine == rec[0][0]) & (t4.arm == rec[0][1]) & (t4.quantity == q) & (t4.variant == "primary")].fia_value.iloc[0])
        s1.append(abs(le(np.mean(v), f)))
    cmp["E5_recal common basis P1"] = (pts((0.35 * np.mean(s1) + 0.25 * np.mean(s2)) / 0.60), float(cb.loc[("ensemble", "E5_recal"), "P1"]))
    # P5 statewide: E5_recal, E9_all
    bfm = pd.read_csv(W / "draws_a_bfm_by_domain.csv"); bfm = bfm[bfm.domain == "statewide"]; IFs = float(Z["IF2050_pt"][len(doms)])
    idx = {(e, a): float(bfm[(bfm.engine == e) & (bfm.arm == a)].index_model.iloc[0]) for e, a in zip(bfm.engine, bfm.arm)}
    fa = pd.read_csv(R / "v23_trackA/release/fia_curves_v23a_p4_p5.csv").set_index("rule"); idx[("fia_curves", "hybrid_fits")] = float(fa.loc["level", "index_2050_statewide"])
    cmp["E5_recal common basis P5"] = (pts(abs(np.log(np.mean([idx[ea] for ea in rec]) / IFs))), float(cb.loc[("ensemble", "E5_recal"), "P5"]))
    e9 = [("osm", "segmented"), ("fvs", "default"), ("fvs", "acd_default"), ("cem", "engine_seeded_v2"), ("acd141", "acd_v141"), ("landis", "registered_tables"),
          ("cbm_gated", "FVS_FIAW_NEW"), ("cbm_af", "papa2023"), ("fia_curves", "hybrid_fits")]
    tr = pd.read_csv(R / "rerun/release/trajectory_all.csv"); tr = tr[tr.scenario == "bau_fia_matched"]
    for e, a in (("landis", "registered_tables"), ("cbm_gated", "FVS_FIAW_NEW")):
        t = tr[(tr.engine == e) & (tr.arm == a)].set_index("year").ag_live_TgC; idx[(e, a)] = float(t[2050] / t[2025])
    pl = pd.read_csv(R / "fixes/c2/runA/bau_fia_matched/pools.csv"); pl["year"] = 2006 + pl.timestep
    cols = ["SoftwoodMerch", "SoftwoodFoliage", "SoftwoodOther", "HardwoodMerch", "HardwoodFoliage", "HardwoodOther"]
    idx[("cbm_af", "papa2023")] = float(pl[pl.year == 2050][cols].sum(1).iloc[0] / pl[pl.year == 2025][cols].sum(1).iloc[0])
    cmp["E9_all common basis P5"] = (pts(abs(np.log(np.mean([idx[ea] for ea in e9]) / IFs))), float(cb.loc[("ensemble", "E9_all"), "P5"]))
    # P4: E5_recal, E9_all (member mean rows, pandas ranks)
    HVt, _, _ = M2.harvest_v2(json.loads((R / "mpi21/work/mpi21_cfg.json").read_text()), [])
    fl = pd.read_csv(R / "v23_trackA/release/fia_curves_harvest_response_level.csv"); HVt = pd.concat([HVt[HVt.engine != "fia_curves"], fl], ignore_index=True)
    for nm, mem in (("E5_recal", rec), ("E9_all", e9)):
        g = HVt[[(e, a) in set(mem) and sc in M2.SCEN for e, a, sc in zip(HVt.engine, HVt.arm, HVt.scenario)]].groupby("scenario")[["ag_live_2075_TgC", "cum_removals_2075_TgC"]].mean()
        rho = float(g.ag_live_2075_TgC.rank().corr(g.cum_removals_2075_TgC.rank())); cmp[f"{nm} P4"] = (100 * (1 - rho) / 2, float(cb.loc[("ensemble", nm), "P4"]))
    # C3 statewide E5_recal via Design.total
    hy = yaml.safe_load((ROOT / "config/hindcast/perseus_me_hindcast.yaml").read_text()); Dz = Design(R / "hindcast/restricted/inventory_1999_2003", int(hy["design"]["evalid"]))
    for hb in ("h10", "h20"):
        d = pd.read_parquet(G / "restricted/a" / f"c3_E5_recal_{hb}.parquet"); ys = [d[c_] for c_ in d.columns if c_.startswith("y_")]; y = sum(ys) / len(ys)
        r = rs[(rs.engine == "ensemble") & (rs.arm == "E5_recal") & (rs.component == "C3") & (rs.quantity == hb)].ratio
        cmp[f"E5_recal C3 {hb} statewide"] = (Dz.total(y.groupby(d.unit.values).sum())[0] / Dz.total(d.x.groupby(d.unit.values).sum())[0], float(r.iloc[0]))
    # fia_curves P5 S vs track A draws
    ZA = np.load(R / "v23_trackA/work/v23a_fia_c4bfm_level.npz"); ZK = np.load(W / "mpi23_a.npz")
    for v in ("primary", "primary_sw"):
        k = f"S|fia_curves|hybrid_fits|C4bfm|{v}"; cmp[f"fia_curves C4bfm S {v} vs track A"] = (float(ZA[k + "|pt"][0]), float(ZK[k + "|pt"][0]))
        cmp[f"fia_curves C4bfm S {v} draws max abs diff vs track A"] = (float(np.max(np.abs(ZA[k + "|bt"] - ZK[k + "|bt"]))), 0.0)
    # cem_v3 C1 statewide vs track E gate ratios
    e1 = pd.read_csv(R / "v23_E/work/c1_ratios.csv"); e1 = e1[e1.arm == "gate_v3engine_v3conv"].set_index("quantity").ratio
    for q in ("gross_growth", "mortality", "net_growth"):
        r = rs[(rs.engine == "cem") & (rs.arm == "cem_v3") & (rs.component == "C1") & (rs.variant == "statewide_basis") & (rs.quantity == q)].ratio
        cmp[f"cem_v3 C1 {q} statewide vs track E"] = (float(e1[q]), float(r.iloc[0]))
    # establishment arms: P4 and statewide P5 index
    CF = float(json.loads((R / "release_perseus/carbon_factor.json").read_text())["carbon_factor"])
    E = cfg["evalid"]; D1 = Design(R / "inventory", E["current"])
    for arm in ("default_estab", "acd_default_estab"):
        gr = M2.grid_rows([R / "v23_f/scen/scenarios/raw", R / "v23_f/scen/bau_fia_matched/raw"], arm)
        g = pd.DataFrame(gr).T; rho = float(g.ag75.rank().corr(g.rem75.rank())); cmp[f"fvs {arm} P4"] = (100 * (1 - rho) / 2, float(cb.loc[("fvs", arm), "P4"]))
        X = pd.read_parquet(V3["estab_bfm"][arm]); X.index = X.PLT_CN.astype(str)
        i = D1.total(X["2050"])[0] / D1.total(X["2025"])[0]
        cmp[f"fvs {arm} common basis P5"] = (pts(abs(np.log(i / IFs))), float(cb.loc[("fvs", arm), "P5"]))
    res = {k: dict(second_path=a, release=b, abs_diff=abs(a - b) if np.isfinite(b) else np.nan) for k, (a, b) in cmp.items()}
    def ok(k, v):
        if not np.isfinite(v["abs_diff"]):
            return True
        if k.endswith(("P1", "P4", "P5")):
            return v["abs_diff"] <= 2e-3
        if "draws max abs diff" in k:
            return v["second_path"] <= 1e-12
        return v["abs_diff"] <= 5e-6 * max(1.0, abs(v["release"]))
    res["n_compared"] = sum(np.isfinite(v["abs_diff"]) for v in res.values() if isinstance(v, dict))
    res["passed"] = bool(all(ok(k, v) for k, v in res.items() if isinstance(v, dict)))
    res["failed"] = [k for k, v in res.items() if isinstance(v, dict) and not ok(k, v)]
    (REL / "mpi23_verify_second_path.json").write_text(json.dumps(res, indent=1, default=float))
    for k, v in res.items():
        print(k, v)


if __name__ == "__main__":
    main()
