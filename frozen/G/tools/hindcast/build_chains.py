#!/usr/bin/env python3
"""Hindcast 1999 (docs/HINDCAST_1999_PLAN.md): Maine plot chains from the first annual visit (INVYR 1999 to 2003) through
every later remeasurement by PREV_PLT_CN, the chain rules of H1, the initial inventory bundle in the schema of the
framework inventory (plots, conds, trees, grm, strata, assign parquet) and the observed per tree visit records.

Plots are selected by attribute only (STATECD, INVYR, PREV_PLT_CN, EVALID). No coordinate column is read (PLOT LAT and
LON are never in usecols). Everything keyed by PLT_CN or tree CN is written under --restricted (mode 700, never
committed); --counts writes chain counts only (no identifiers).

Usage: build_chains.py --fia-root DIR --cfg config/hindcast/hindcast_1999.yaml --restricted DIR --counts counts.json [--counts-only]
"""
import argparse, json, math, os, sys, time
from pathlib import Path
import numpy as np
import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parents[2]
ID = {"CN": str, "PLT_CN": str, "PREV_PLT_CN": str, "PREV_TRE_CN": str, "TRE_CN": str, "STRATUM_CN": str, "ESTN_UNIT_CN": str}
PLOT_COLS = ["CN", "PREV_PLT_CN", "INVYR", "MEASYEAR", "REMPER", "STATECD", "UNITCD", "COUNTYCD", "ELEV", "PLOT_STATUS_CD",
             "KINDCD", "DESIGNCD", "MACRO_BREAKPOINT_DIA"]          # LAT and LON are never read
COND_COLS = ["PLT_CN", "CONDID", "COND_STATUS_CD", "CONDPROP_UNADJ", "PROP_BASIS", "STDAGE", "SICOND_FVS", "SIBASE_FVS",
             "SISP_FVS", "SICOND", "SISP", "SLOPE", "ASPECT", "FORTYPCD", "OWNGRPCD", "TRTCD1", "TRTCD2", "TRTCD3",
             "DSTRBCD1", "DSTRBCD2", "DSTRBCD3"]
TREE_COLS = ["CN", "PLT_CN", "PREV_TRE_CN", "CONDID", "STATUSCD", "STANDING_DEAD_CD", "SPCD", "DIA", "HT", "CR", "TPA_UNADJ",
             "DRYBIO_AG", "DRYBIO_FOLIAGE", "CARBON_AG", "CARBON_BG", "RECONCILECD", "SUBP"]
BUNDLE_TREE = ["CN", "PLT_CN", "PREV_TRE_CN", "CONDID", "STATUSCD", "STANDING_DEAD_CD", "SPCD", "DIA", "HT", "CR", "TPA_UNADJ",
               "DRYBIO_AG", "DRYBIO_FOLIAGE", "CARBON_AG", "CARBON_BG", "STATE"]


def rd(root, tab, cols):
    return pd.read_csv(Path(root, f"ME_{tab}.csv"), usecols=cols, dtype={c: t for c, t in ID.items() if c in cols}, low_memory=False)


def codes_in(df, cols, lo, hi):
    m = np.zeros(len(df), bool)
    for c in cols:
        v = df[c]
        m |= (v.notna() & (v >= lo) & (v <= hi)).values
    return m


def codes_any(df, cols, codes):
    m = np.zeros(len(df), bool)
    for c in cols:
        m |= df[c].isin(codes).values
    return m


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fia-root", required=True); ap.add_argument("--cfg", required=True)
    ap.add_argument("--restricted", required=True); ap.add_argument("--counts", required=True)
    ap.add_argument("--counts-only", action="store_true")
    a = ap.parse_args()
    cfg = yaml.safe_load(Path(a.cfg).read_text())
    ch = cfg["chains"]
    t0 = time.time()
    R = Path(a.restricted)
    if "restricted" not in str(R):
        raise SystemExit("refused: --restricted must be a restricted folder")
    R.mkdir(parents=True, exist_ok=True); os.chmod(R, 0o700)

    pl = rd(a.fia_root, "PLOT", PLOT_COLS)
    pl = pl[pl.STATECD == int(cfg["statecd"])].copy()
    y0, y1 = ch["first_invyr"]
    starts = pl[(pl.INVYR >= y0) & (pl.INVYR <= y1)]
    # forward links: the later record whose PREV_PLT_CN is this record
    lk = pl[pl.PREV_PLT_CN.notna()][["PREV_PLT_CN", "CN", "INVYR"]]
    dup = int(lk.PREV_PLT_CN.duplicated().sum())
    nxt = dict(zip(lk.PREV_PLT_CN, lk.CN))
    inv = dict(zip(pl.CN, pl.INVYR))
    rows = []
    for s in starts.CN:
        cn, k = s, 1
        while cn is not None:
            rows.append((s, k, cn))
            n = nxt.get(cn)
            if n is not None and inv.get(n, 0) <= inv[cn]:
                n = None
            cn, k = n, k + 1
    V = pd.DataFrame(rows, columns=["chain_id", "visit", "PLT_CN"])
    V = V.merge(pl.rename(columns={"CN": "PLT_CN"}), on="PLT_CN", how="left")

    cd = rd(a.fia_root, "COND", COND_COLS)
    cd = cd[cd.PLT_CN.isin(set(V.PLT_CN))].copy()
    TRT = ["TRTCD1", "TRTCD2", "TRTCD3"]; DST = ["DSTRBCD1", "DSTRBCD2", "DSTRBCD3"]
    lo, hi = ch["harvest_trtcd_range"]
    cd["_trt_h"] = codes_in(cd, TRT, lo, hi)
    cd["_trt_any"] = codes_in(cd, TRT, 1, 999)
    cd["_dst_sr"] = codes_any(cd, DST, ch["stand_replacing_dstrbcd"])
    cd["_dst_any"] = codes_in(cd, DST, 1, 999)
    cd["_ff"] = np.where(cd.COND_STATUS_CD == 1, cd.CONDPROP_UNADJ.fillna(0.0), 0.0)
    g = cd.groupby("PLT_CN")
    pf = pd.DataFrame({"forest_prop": g._ff.sum(), "trt_h": g._trt_h.any(), "trt_any": g._trt_any.any(), "dst_sr": g._dst_sr.any(),
                       "dst_any": g._dst_any.any(), "n_forest_cond": (cd.COND_STATUS_CD == 1).groupby(cd.PLT_CN).sum()})
    V = V.merge(pf, left_on="PLT_CN", right_index=True, how="left")
    V["full_forest"] = V.forest_prop.fillna(0) >= float(ch["full_forest_min"])

    tr = rd(a.fia_root, "TREE", TREE_COLS)
    tr = tr[tr.PLT_CN.isin(set(V.PLT_CN))].copy()
    cut = tr[tr.STATUSCD == 3].groupby("PLT_CN").size()
    V["cut_trees"] = V.PLT_CN.map(cut).fillna(0).astype(int)
    V["grm_cut"] = False
    if ch.get("grm_cut_components"):   # T3: GRM CUT* or DIVERSION* components on the plot (removal between visits)
        gq = rd(a.fia_root, "TREE_GRM_COMPONENT", ["PLT_CN", "MICR_COMPONENT_AL_FOREST"])
        gq = gq[gq.PLT_CN.isin(set(V.PLT_CN))]
        gcut = set(gq[gq.MICR_COMPONENT_AL_FOREST.fillna("").str.match(r"^(CUT|DIVERSION)")].PLT_CN)
        V["grm_cut"] = V.PLT_CN.isin(gcut)
    for c in ("trt_h", "trt_any", "dst_sr", "dst_any"):
        V[c] = V[c].fillna(False).astype(bool)

    # chain rules: a visit passes if fully forested, no harvest or treatment, no stand replacing disturbance, no cut tree.
    V["pass_primary"] = V.full_forest & ~V.trt_h & ~V.dst_sr & (V.cut_trees == 0) & ~V.grm_cut
    V["pass_strict"] = V.full_forest & ~V.trt_any & ~V.dst_any & (V.cut_trees == 0) & ~V.grm_cut
    V = V.sort_values(["chain_id", "visit"]).reset_index(drop=True)
    for rule in ("primary", "strict"):
        V[f"valid_{rule}"] = V[f"pass_{rule}"].astype(int).groupby(V.chain_id).cummin().astype(bool)
    L = V.groupby("chain_id").agg(n_visits=("visit", "max"), vp=("valid_primary", "sum"), vs=("valid_strict", "sum"),
                                   inv1=("INVYR", "first"))

    # design: units are chains, stratified by the 230803 (1999-2003 to 2004-2008 GRM) assignment of the visit 2 plot
    ev = int(cfg["design"]["evalid"])
    asg = rd(a.fia_root, "POP_PLOT_STRATUM_ASSGN", ["PLT_CN", "STRATUM_CN", "EVALID"])
    a_ev = asg[asg.EVALID == ev]
    v2 = V[V.visit == 2][["chain_id", "PLT_CN"]]
    in_ev = v2[v2.PLT_CN.isin(set(a_ev.PLT_CN))]
    L["v2_in_design"] = L.index.isin(set(in_ev.chain_id))

    def tab(s):
        return {str(int(k)): int(v) for k, v in s.value_counts().sort_index().items()}
    counts = dict(
        generated=time.strftime("%Y-%m-%dT%H:%M:%S%z"), statecd=int(cfg["statecd"]), first_invyr=[y0, y1],
        plot_records_first_visit_by_invyr=tab(starts.INVYR), forward_link_duplicates=dup,
        chains_by_available_visits=tab(L.n_visits),
        chains_full_forest_at_visit1=int(V[(V.visit == 1)].full_forest.sum()),
        chains_by_valid_visits_primary=tab(L.vp), chains_by_valid_visits_strict=tab(L.vs),
        chains_primary_ge2_with_v2_in_design=int(((L.vp >= 2) & L.v2_in_design).sum()),
        chains_primary_ge2_v2_not_in_design=int(((L.vp >= 2) & ~L.v2_in_design).sum()),
        first_failing_reason_primary=first_fail(V, "primary"), first_failing_reason_strict=first_fail(V, "strict"),
        visits_grm_cut=int(V.grm_cut.sum()), visits_cut_trees=int((V.cut_trees > 0).sum()),
        visits_trt_harvest=int(V.trt_h.sum()), visits_dst_stand_replacing=int(V.dst_sr.sum()),
        visits_not_full_forest=int((~V.full_forest).sum()),
        design_evalid=ev, wall_s=round(time.time() - t0, 1))
    Path(a.counts).write_text(json.dumps(counts, indent=1))
    print(json.dumps(counts, indent=1))
    if a.counts_only:
        return

    # ---- restricted outputs -------------------------------------------------------------------------------------------
    V = V.merge(L[["n_visits", "v2_in_design"]], left_on="chain_id", right_index=True)
    s2 = a_ev.set_index("PLT_CN").STRATUM_CN
    V["STRATUM_CN"] = V.chain_id.map(dict(zip(v2.chain_id, v2.PLT_CN.map(s2))))
    V.to_parquet(R / "chains.parquet", index=False)

    # bundle (schema of the framework inventory): plots, conds, trees, grm, strata, assign
    B = R / "inventory_1999_2003"; B.mkdir(exist_ok=True)
    geo = pd.read_csv(Path(a.fia_root, "ME_PLOTGEOM.csv"), usecols=["CN", "FVS_VARIANT", "FVS_LOC_CD"], dtype={"CN": str})
    P = pl[pl.CN.isin(set(V.PLT_CN))][["CN", "STATECD", "UNITCD", "COUNTYCD", "INVYR", "REMPER", "ELEV", "MACRO_BREAKPOINT_DIA",
                                        "PREV_PLT_CN"]].copy()
    P["in_domain"] = P.CN.isin(set(starts.CN)); P["STATE"] = "ME"
    P = P.merge(geo, on="CN", how="left")
    P.to_parquet(B / "plots.parquet", index=False)
    cd.drop(columns=[c for c in cd.columns if c.startswith("_")] + ["OWNGRPCD"]).assign(STATE="ME").to_parquet(B / "conds.parquet", index=False)
    tr.assign(STATE="ME")[BUNDLE_TREE].to_parquet(B / "trees.parquet", index=False)
    evs = [int(x) for x in cfg["design"]["bundle_evalids"]]
    ps = rd(a.fia_root, "POP_STRATUM", ["CN", "ESTN_UNIT_CN", "EVALID", "P1POINTCNT", "P2POINTCNT", "EXPNS", "ADJ_FACTOR_MACR",
                                         "ADJ_FACTOR_SUBP", "ADJ_FACTOR_MICR"])
    ps = ps[ps.EVALID.isin(evs)]
    eu = rd(a.fia_root, "POP_ESTN_UNIT", ["CN", "EVALID", "AREA_USED", "P1PNTCNT_EU"])
    eu = eu[eu.EVALID.isin(evs)].rename(columns={"CN": "ESTN_UNIT_CN"}).drop(columns="EVALID")
    S = ps.merge(eu, on="ESTN_UNIT_CN").rename(columns={"CN": "STRATUM_CN"}); S["STATE"] = "ME"
    S.to_parquet(B / "strata.parquet", index=False)
    asg[asg.EVALID.isin(evs)].assign(STATE="ME").to_parquet(B / "assign.parquet", index=False)
    gcols = ["TRE_CN", "PLT_CN", "MICR_COMPONENT_AL_FOREST", "MICR_SUBPTYP_GRM_AL_FOREST", "MICR_TPAGROW_UNADJ_AL_FOREST",
             "MICR_TPAREMV_UNADJ_AL_FOREST", "MICR_TPAMORT_UNADJ_AL_FOREST"]
    gc = rd(a.fia_root, "TREE_GRM_COMPONENT", gcols)
    gc = gc[gc.PLT_CN.isin(set(V.PLT_CN[V.visit >= 2]))]
    mi = rd(a.fia_root, "TREE_GRM_MIDPT", ["TRE_CN", "DRYBIO_AG", "DRYBIO_FOLIAGE"])
    mi = mi[mi.TRE_CN.isin(set(gc.TRE_CN))].rename(columns={"DRYBIO_AG": "MID_AG", "DRYBIO_FOLIAGE": "MID_FOL"})
    be = rd(a.fia_root, "TREE_GRM_BEGIN", ["TRE_CN", "DRYBIO_AG"])
    be = be[be.TRE_CN.isin(set(gc.TRE_CN))].rename(columns={"DRYBIO_AG": "BEGIN_AG"})
    G = gc.merge(mi, on="TRE_CN", how="left").merge(be, on="TRE_CN", how="left")
    G = G.merge(tr[["CN", "DRYBIO_AG", "CONDID", "PREV_TRE_CN"]].rename(columns={"CN": "TRE_CN", "DRYBIO_AG": "END_AG"}), on="TRE_CN", how="left")
    G = G.merge(tr[["CN", "DRYBIO_AG"]].rename(columns={"CN": "PREV_TRE_CN", "DRYBIO_AG": "PREV_AG"}), on="PREV_TRE_CN", how="left")
    G.assign(STATE="ME").to_parquet(B / "grm.parquet", index=False)

    # observed tree visit records of the chains, with the visit 1 lineage root of each tree
    T = tr.merge(V[["PLT_CN", "chain_id", "visit"]], on="PLT_CN")
    root = {}
    T = T.sort_values("visit")
    for v in sorted(T.visit.unique()):
        d = T[T.visit == v]
        if v == 1:
            for c, s in zip(d.CN, d.STATUSCD):
                root[c] = c
        else:
            for c, p in zip(d.CN, d.PREV_TRE_CN):
                if isinstance(p, str) and p in root:
                    root[c] = root[p]
    T["root_cn"] = T.CN.map(root)
    T.to_parquet(R / "obs_trees.parquet", index=False)
    for f in R.rglob("*"):
        os.chmod(f, 0o700 if f.is_dir() else 0o600)
    print("BUILD_DONE", round(time.time() - t0, 1))


def first_fail(V, rule):
    """count of chains by the reason of their first failing visit (visit number and reason), counts only"""
    out = {}
    for cid, d in V.groupby("chain_id", sort=False):
        f = d[~d[f"pass_{rule}"]]
        if f.empty:
            k = "none"
        else:
            r = f.iloc[0]
            why = [n for n, c in (("not_full_forest", not r.full_forest),
                                  ("treatment", r.trt_h if rule == "primary" else r.trt_any),
                                  ("disturbance", r.dst_sr if rule == "primary" else r.dst_any),
                                  ("cut_trees", r.cut_trees > 0), ("grm_cut", bool(r.grm_cut))) if c]
            k = f"visit{int(r.visit)}:" + "+".join(why)
        out[k] = out.get(k, 0) + 1
    return dict(sorted(out.items()))


if __name__ == "__main__":
    main()
