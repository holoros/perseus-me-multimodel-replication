#!/usr/bin/env python3
# lineage: source tools/mpi22/verify22.py, original md5 8ec9a3b3cee27fae1bf6fd01df8899ad
# path roots, site names and scheduler ids replaced by PME_* variables or placeholders by reproduce/lineage/rewrite_frozen.py; logic otherwise unchanged; see reproduce/lineage/frozen_rewrite.tsv
"""MPI v2.2 second code path (no score.py BD/dom_matrix, no pair_table, no ext22 combination code):
(a) C2 statewide ratios on P* of every engine row and of E9_all, from the raw pair row files with pandas (P* rebuilt);
(b) E9_all P1 point: C1 statewide from the T4 table model values (mean per ha over members) and C2 by domain on P*;
(c) E9_all P5 point: member statewide indices from the T7 bfm table, trajectory_all and the seeded cbm_af pools;
(d) E9_all P4: member rows of mpi2.harvest_v2 averaged, Spearman by pandas ranks;
(e) E9_all C3 statewide h10, h20: dumped member chain values, fiaest.Design.total on the 1999 inventory;
(f) landis C2 and C3 statewide against the track I release tables.
Compares with release/. Usage: verify22.py"""
import json, sys
from pathlib import Path
import numpy as np
import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parents[2]
for p in ("workflow/scripts", "tools/mpi2", "tools/composite", "tools/score"):
    sys.path.insert(0, str(ROOT / p))
from fiaest import Design  # noqa: E402
R = Path((__import__("os").environ.get("PME_HOME", __import__("os").path.expanduser("~/perseus_me")) + "/me_state")); G = R / "mpi22"; W = G / "work"; REL = G / "release"
KP = 0.00112085; QS = ("gross_growth", "mortality", "net_growth")
CODES = {"gross_growth": ("gg",), "mortality": ("mo",), "net_growth": ("ne",)}


def pts(s):
    return 100.0 * max(0.0, 1.0 - (np.exp(s) - 1.0) / 0.5)


def le(m, f):
    return np.log(max(m, 0.01 * f) / f)


def main():
    pr = R.parent / "pairs"; jc = json.loads((W / "complete_cfg_a.json").read_text()); kc = json.loads((W / "mpi22_cfg_a.json").read_text())
    chk = json.loads((W / "mpi22_a_checks.json").read_text()); c = 1.0 - chk["phi_state"]
    MC = R / "mortcal/plotlevel/work"
    F = {("osm", "segmented"): (R / "gate_t2/pairs_osm/pair_rows.csv", None), ("fvs", "default"): (pr / "me_state_std/pair_rows.csv", "default"),
         ("fvs", "fvsmodern_bayes"): (pr / "me_state_std/pair_rows.csv", "fvsmodern_bayes"), ("fvs", "study_recal"): (pr / "me_state_std/pair_rows.csv", "study_recal"),
         ("fvs", "acd_default"): (pr / "me_state_acd/pair_rows.csv", "acd_default"), ("acd141", "acd_v141"): (R / "gate_t2/pairs_acd141/pair_rows.csv", None),
         ("cem", "engine_seeded_v2"): (Path(kc["pairs"]["cem"]), None), ("cbm_gated", "FVS_FIAW_NEW"): (Path(kc["pairs"]["cbmg"]), "FVS_FIAW_NEW"),
         ("cbm_af", "papa2023"): (Path(kc["pairs"]["cbma"]), "papa2023"), ("fia_curves", "hybrid_fits"): (Path(kc["pairs"]["fia"]), "hybrid_fits"),
         ("landis", "registered_tables"): (Path(kc["pairs"]["landis_nofol"]), None),
         ("fvs", "default_growcal"): (MC / "pairs_fvs/pair_rows.csv", "default_growcal"), ("osm", "segmented_mortcal"): (MC / "pairs_mortcal_osm/pair_rows.csv", None),
         ("acd141", "acd_v141_mortcal"): (MC / "pairs_mortcal_acd141/pair_rows.csv", None), ("acd141", "acd_v141site"): (R / "fixes/c1/pairs_acd141site/pair_rows.csv", None)}
    FOL = {"landis", "cbm_gated", "cbm_af"}
    M = {}
    for ea, (f, arm) in F.items():
        x = pd.read_csv(f, dtype={"pair_id": str})
        if arm is not None and "arm" in x:
            x = x[x.arm == arm]
        x = x[x.ok.astype(str).str.lower().isin(["true", "1"])]
        fac = c if ea[0] in FOL else 1.0
        num = lambda c_: pd.to_numeric(x[c_], errors="coerce")  # noqa: E731
        gg = (num("fvs_surv") / num("cycle") * KP * fac).values; mo = (num("fvs_mort") / num("cycle") * KP * fac).values
        M[ea] = pd.DataFrame(dict(gg=gg, mo=mo, ne=gg - mo), index=x.pair_id.str.strip().values)
        M[ea] = M[ea][np.isfinite(M[ea]["ne"].astype(float))]
    orig = [ea for ea in F if ea[1] not in ("default_growcal", "segmented_mortcal", "acd_v141_mortcal", "acd_v141site")]
    P = sorted(set.intersection(*[set(M[ea].index) for ea in orig]))
    A1 = pd.read_parquet(json.loads((W / "ext_cfg.json").read_text())["a1_pairs"]); A1.index = A1.pair_id.str.strip()
    PB = pd.read_csv(pr / "me_state_std/pairs_built.csv", dtype={"pair_id": str}); PB.index = PB.pair_id.str.strip()
    o = pd.DataFrame(dict(gg=A1.loc[P, "obs_gg_a1"].values, mo=PB.loc[P, "obs_mort"].values,
                          ne=np.where(A1.loc[P, "has_grm"], A1.loc[P, "grm_net_mgha"], A1.loc[P, "obs_net"])), index=P)
    rat = pd.read_csv(REL / "component_ratios_statewide.csv"); rat = rat[rat.variant == "a1b_common"].set_index(["engine", "arm", "quantity"]).ratio
    cmp = {"P* pairs": (len(P), np.nan)}
    for ea in F:
        for q, cd in (("gross_growth", "gg"), ("mortality", "mo"), ("net_growth", "ne")):
            if ea[0] == "fia_curves" and q != "net_growth":
                continue
            cmp[f"C2 P* {ea[0]} {ea[1]} {q}"] = (float(M[ea].loc[P, cd].mean() / o[cd].mean()), float(rat[(ea[0], ea[1], q)]))
    E9 = [("osm", "segmented"), ("fvs", "default"), ("fvs", "acd_default"), ("cem", "engine_seeded_v2"), ("acd141", "acd_v141"), ("landis", "registered_tables"),
          ("cbm_gated", "FVS_FIAW_NEW"), ("cbm_af", "papa2023"), ("fia_curves", "hybrid_fits")]
    e9 = {}
    for q, cd in (("gross_growth", "gg"), ("mortality", "mo"), ("net_growth", "ne")):
        mem = [ea for ea in E9 if not (ea[0] == "fia_curves" and q != "net_growth")]
        e9[cd] = sum(M[ea].loc[P, cd] for ea in mem) / len(mem)
        cmp[f"C2 P* E9_all {q}"] = (float(e9[cd].mean() / o[cd].mean()), float(rat[("ensemble", "E9_all", q)]))
    # ---- (b) E9_all P1
    Z = np.load(W / "draws_a.npz"); doms = [str(d) for d in Z["domains"]]; aw = Z["aw"]
    cfg = yaml.safe_load((ROOT / "config/score/score_v1.yaml").read_text())
    ft = pd.read_csv(cfg["ref_forest_type"]["path"]); ft2grp = dict(zip(ft.VALUE.astype(int), ft.TYPGRPCD.astype(int)))
    kept = [int(d) for d in doms if d != "other"]
    pdm = PB.loc[P, "FORTYPCD"].map(lambda v: ft2grp.get(int(v), 999) if pd.notna(v) else 999).map(lambda g: str(g) if g in kept else "other").values
    s2 = []
    for cd in ("gg", "mo", "ne"):
        e = np.array([le(e9[cd].values[pdm == d].mean(), o[cd].values[pdm == d].mean()) if (pdm == d).sum() >= 30 else np.nan for d in doms])
        s2.append(np.nansum(aw * np.nan_to_num(np.abs(e))) / aw[np.isfinite(e)].sum())
    S2 = float(np.mean(s2))
    t4 = pd.read_csv(W / "t4_a/scores_by_engine_domain.csv"); t4 = t4[(t4.component == "C1") & (t4.domain == "statewide")]
    s1 = []
    for q in QS:
        vals = []
        for ea in E9:
            var = "seeded" if ea[0] == "cbm_af" else "primary"
            r = t4[(t4.engine == ea[0]) & (t4.arm == ea[1]) & (t4.quantity == q) & (t4.variant == var)]
            if len(r) and np.isfinite(r.model_value.iloc[0]):
                vals.append(float(r.model_value.iloc[0])); fia = float(r.fia_value.iloc[0])
        s1.append(abs(le(np.mean(vals), fia)))
    S1 = float(np.mean(s1))
    sc = pd.read_csv(REL / "mpi22_scores.csv").set_index(["engine", "arm"])
    cmp["E9_all P1"] = (pts((0.35 * S1 + 0.25 * S2) / 0.60), float(sc.loc[("ensemble", "E9_all"), "P1"]))
    # ---- (c) E9_all P5
    bfm = pd.read_csv(W / "draws_a_bfm_by_domain.csv"); bfm = bfm[bfm.domain == "statewide"]
    tr = pd.read_csv(R / "rerun/release/trajectory_all.csv"); tr = tr[tr.scenario == "bau_fia_matched"]
    idx = []
    for ea in E9:
        if ea[0] == "fia_curves":
            continue
        if ea[0] in ("landis", "cbm_gated"):
            t = tr[(tr.engine == ea[0]) & (tr.arm == ea[1])].set_index("year").ag_live_TgC; idx.append(float(t[2050] / t[2025]))
        elif ea[0] == "cbm_af":
            pl = pd.read_csv(R / "fixes/c2/runA/bau_fia_matched/pools.csv"); pl["year"] = 2006 + pl.timestep
            cols = ["SoftwoodMerch", "SoftwoodFoliage", "SoftwoodOther", "HardwoodMerch", "HardwoodFoliage", "HardwoodOther"]
            idx.append(float(pl[pl.year == 2050][cols].sum(1).iloc[0] / pl[pl.year == 2025][cols].sum(1).iloc[0]))
        else:
            idx.append(float(bfm[(bfm.engine == ea[0]) & (bfm.arm == ea[1])].index_model.iloc[0]))
    IFs = float(Z["IF2050_pt"][len(doms)])
    cmp["E9_all P5"] = (pts(abs(np.log(np.mean(idx) / IFs))), float(sc.loc[("ensemble", "E9_all"), "P5"]))
    # ---- (d) E9_all P4
    import mpi2 as M2
    HVt, _, _ = M2.harvest_v2(json.loads((R / "mpi21/work/mpi21_cfg.json").read_text()), [])
    mem = [ea for ea in E9 if ea[0] != "fia_curves"]
    g = HVt[[(e, a) in set(mem) for e, a in zip(HVt.engine, HVt.arm)]].groupby("scenario")[["ag_live_2075_TgC", "cum_removals_2075_TgC"]].mean()
    rho = float(g.ag_live_2075_TgC.rank().corr(g.cum_removals_2075_TgC.rank()))
    cmp["E9_all P4"] = (100 * (1 - rho) / 2, float(sc.loc[("ensemble", "E9_all"), "P4"]))
    # ---- (e) E9_all C3 statewide via Design.total on the 1999 inventory
    hy = yaml.safe_load((ROOT / "config/hindcast/perseus_me_hindcast.yaml").read_text()); ev = int(hy["design"]["evalid"])
    Dz = Design(R / "hindcast/restricted/inventory_1999_2003", ev)
    rs = pd.read_csv(REL / "component_ratios_statewide.csv"); rs = rs[(rs.engine == "ensemble") & (rs.arm == "E9_all") & (rs.component == "C3")].set_index("quantity").ratio
    for hb in ("h10", "h20"):
        d = pd.read_parquet(G / "restricted/a" / f"c3_E9_all_{hb}.parquet")
        ys = [d[f"y_{k}"] if k not in ("cbmg", "cbma") else d.x1 + c * (d[f"y_{k}"] - d.x1) for k in [col[2:] for col in d.columns if col.startswith("y_")]]
        y = sum(ys) / len(ys)
        cmp[f"E9_all C3 {hb} statewide"] = (Dz.total(y.groupby(d.unit.values).sum())[0] / Dz.total(d.x.groupby(d.unit.values).sum())[0], float(rs[hb]))
    # ---- (f) landis vs track I
    hl = pd.read_csv(R / "landis_full/release/h1_landis.csv"); cl = pd.read_csv(R / "landis_full/release/c2_landis.csv")
    rl = pd.read_csv(REL / "component_ratios_statewide.csv"); rl = rl[(rl.engine == "landis")]
    for hb in ("h10", "h20"):
        t = hl[(hl.arm == "registered_tables") & (hl.horizon == hb)] if "horizon" in hl else hl[(hl.arm == "registered_tables") & (hl.horizon_bin == hb)]
        t = t[t.chain_set == "primary"] if "chain_set" in t else t
        cmp[f"landis C3 {hb} vs track I"] = (float(t.ratio.iloc[0]), float(rl[(rl.component == "C3") & (rl.quantity == hb)].ratio.iloc[0]))
    for q in QS:
        t = cl[(cl.arm == "registered_tables") & (cl.observed == "a1b") & (cl.quantity == q)]
        cmp[f"landis C2 {q} own pairs vs track I"] = (float(t.ratio.iloc[0]), float(rl[(rl.component == "C2") & (rl.variant == "a1b") & (rl.quantity == q)].ratio.iloc[0]))
    # ---- (g) K-R1 common basis: P1 (C1 statewide, C2 by domain on P*) and P5 statewide for singles and ensembles
    cbt = pd.read_csv(REL / "mpi22r1_common_basis_scores.csv").set_index(["engine", "arm"])

    def sw_index(ea):
        if ea[0] in ("landis", "cbm_gated"):
            t = tr[(tr.engine == ea[0]) & (tr.arm == ea[1])].set_index("year").ag_live_TgC; return float(t[2050] / t[2025])
        if ea[0] == "cbm_af":
            pl = pd.read_csv(R / "fixes/c2/runA/bau_fia_matched/pools.csv"); pl["year"] = 2006 + pl.timestep
            cols = ["SoftwoodMerch", "SoftwoodFoliage", "SoftwoodOther", "HardwoodMerch", "HardwoodFoliage", "HardwoodOther"]
            return float(pl[pl.year == 2050][cols].sum(1).iloc[0] / pl[pl.year == 2025][cols].sum(1).iloc[0])
        return float(bfm[(bfm.engine == ea[0]) & (bfm.arm == ea[1])].index_model.iloc[0])

    def cb(mem):
        s1 = []
        for q in QS:
            vals = []
            for ea in mem:
                var = "seeded" if ea[0] == "cbm_af" else "primary"
                r = t4[(t4.engine == ea[0]) & (t4.arm == ea[1]) & (t4.quantity == q) & (t4.variant == var)]
                if len(r) and np.isfinite(r.model_value.iloc[0]):
                    vals.append(float(r.model_value.iloc[0])); fia = float(r.fia_value.iloc[0])
            if vals:
                s1.append(abs(le(np.mean(vals), fia)))
        s2 = []
        for cd in ("gg", "mo", "ne"):
            mq = [ea for ea in mem if not (ea[0] == "fia_curves" and cd != "ne")]
            v = sum(M[ea].loc[P, cd] for ea in mq) / len(mq)
            e = np.array([le(v.values[pdm == d].mean(), o[cd].values[pdm == d].mean()) if (pdm == d).sum() >= 30 else np.nan for d in doms])
            s2.append(np.nansum(aw * np.nan_to_num(np.abs(e))) / aw[np.isfinite(e)].sum())
        p1 = pts((0.35 * np.mean(s1) + 0.25 * np.mean(s2)) / 0.60)
        ix = [sw_index(ea) for ea in mem if ea[0] != "fia_curves"]
        return p1, pts(abs(np.log(np.mean(ix) / IFs)))
    E5m = E9[:5]
    for nm, key, mem in (("E5_all", ("ensemble", "E5_all"), E5m), ("E9_all", ("ensemble", "E9_all"), E9), ("E8_no_fia", ("ensemble", "E8_no_fia"), E9[:8]),
                         ("osm segmented", ("osm", "segmented"), [("osm", "segmented")]), ("fvs default", ("fvs", "default"), [("fvs", "default")]),
                         ("fvs acd_default", ("fvs", "acd_default"), [("fvs", "acd_default")]), ("landis", ("landis", "registered_tables"), [("landis", "registered_tables")])):
        p1, p5 = cb(mem)
        cmp[f"K-R1 common basis {nm} P1"] = (p1, float(cbt.loc[key, "P1"])); cmp[f"K-R1 common basis {nm} P5"] = (p5, float(cbt.loc[key, "P5"]))
    res = {k: dict(second_path=a, release=b, rel_diff=abs(a - b) / max(1e-12, abs(b)) if np.isfinite(b) else np.nan) for k, (a, b) in cmp.items()}
    # tolerance (K-R1): ratios 5e-6 relative; pillar points 2e-3 points absolute, because the second path reads 6 significant digit
    # inputs (T4 table model values, bfm index) and the points map amplifies their rounding (dP = 200 exp(S) dS)
    pt_key = lambda k: k.endswith((" P1", " P4", " P5"))  # noqa: E731
    ok = [(abs(v["second_path"] - v["release"]) <= 2e-3) if pt_key(k) else (v["rel_diff"] <= 5e-6) for k, v in res.items() if np.isfinite(v["rel_diff"]) and "track I" not in k]
    res["max_abs_diff_points"] = max(abs(v["second_path"] - v["release"]) for k, v in res.items() if pt_key(k))
    res["passed_5e-6_rel"] = bool(all(ok)); res["n_compared"] = len(ok)
    (G / "release/verify_second_path.json").write_text(json.dumps(res, indent=1, default=float))
    for k, v in res.items():
        print(k, v)


if __name__ == "__main__":
    main()
