#!/usr/bin/env python3
# lineage: source tools/score/score.py, original md5 a609fa24bea0f0b216ceab8d4accdcc8
# path roots, site names and scheduler ids replaced by PME_* variables or placeholders by reproduce/lineage/rewrite_frozen.py; logic otherwise unchanged; see reproduce/lineage/frozen_rewrite.tsv
"""PERSEUS-ME score T4 (docs/PERSEUS_ME_SCORE_PLAN.md, config/score/score_v1.yaml).

One relative score per engine and arm: e = ln(model / FIA) by forest type group domain and component (C1 totals gate,
C2 pair gate, C3 H1 hindcast, C4 projection index), composite S = weighted area weighted mean |e|, skill against a
statewide null, stratified bootstrap. Reads restricted per plot values; writes only aggregates to <run_root>/score/release.
Prints aggregates only (no identifiers).
"""
import argparse, hashlib, json, os, re, subprocess, sys, time
from pathlib import Path
import numpy as np
import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parents[2]
for p in ("workflow/scripts", "engines/fvs", "tools/hindcast"):
    sys.path.insert(0, str(ROOT / p))
from fiaest import Design  # noqa: E402

LB2TG = 0.45359237e-9; AC_HA = 2.4710538; LBAC2MGHA = 0.45359237e-3 * AC_HA
COMP = ("C1", "C2", "C3", "C4")
FLOOR = 0.01            # model value <= 0 against a positive FIA value: floored at 1 percent of FIA (|e| <= 4.6), counted
MIN_UNITS = 30          # a domain cell with fewer plots, pairs or chains is not scored for any engine (release rule)


def md5(p):
    return hashlib.md5(Path(p).read_bytes()).hexdigest()


def abs_e(m, f):
    """|ln(m / f)| with the floor rule; nan where f <= 0"""
    m = np.asarray(m, float); f = np.asarray(f, float)
    with np.errstate(divide="ignore", invalid="ignore"):
        e = np.log(np.maximum(m, FLOOR * f) / f)
    return np.where(f > 0, e, np.nan)


# ---------------------------------------------------------------------------------------------------- design and bootstrap
class BD:
    """post stratified design of one EVALID with a bootstrap of plots within strata. M: (B, n) multiplicities of the
    design's own plots, or columns taken from a parent BD (same plots, strata one to one)."""

    def __init__(self, inv, evalid, B, rng=None, parent=None):
        self.D = Design(inv, evalid)
        a = self.D.a.reset_index(drop=True); s = self.D.s.set_index("STRATUM_CN")
        self.plots = a.PLT_CN.astype(str).values; self.pos = {p: i for i, p in enumerate(self.plots)}
        st = a.STRATUM_CN.values
        self.groups = [(float(s.loc[h, "AREA_USED"] * s.loc[h, "W"]), np.where(st == h)[0], int(s.loc[h, "P2POINTCNT"])) for h in s.index]
        self.n_mismatch = sum(len(ix) != n for _, ix, n in self.groups)
        if parent is not None:
            self.M = parent.M[:, [parent.pos[p] for p in self.plots]]
        else:
            self.M = np.zeros((B, len(self.plots)), np.int32)
            for _, ix, _ in self.groups:
                if len(ix):
                    d = rng.integers(0, len(ix), (B, len(ix)))
                    for b in range(B):
                        self.M[b, ix] += np.bincount(d[b], minlength=len(ix)).astype(np.int32)

    def vec(self, y):
        """plot level Series (index PLT_CN) to an array on the design's plots (0 elsewhere)"""
        return pd.Series(self.plots).map(y).fillna(0.0).astype(float).values

    def point(self, Y):
        """totals of the columns of Y (n, K) with all multiplicities 1 (equals Design.total when P2POINTCNT matches)"""
        return sum(c * Y[ix].sum(0) / len(ix) for c, ix, _ in self.groups if len(ix))

    def boot(self, Y):
        """(B, K) bootstrap totals"""
        out = 0.0
        for c, ix, _ in self.groups:
            if len(ix):
                Mi = self.M[:, ix].astype(float)
                out = out + c * (Mi @ Y[ix]) / Mi.sum(1)[:, None]
        return out


def dom_matrix(bd, y, dom, domains):
    """columns: y in each domain, then statewide"""
    v = bd.vec(y); d = pd.Series(bd.plots).map(dom).fillna("other").values
    return np.column_stack([v * (d == k) for k in domains] + [v])


# ---------------------------------------------------------------------------------------------------- FIA side
def read_inv(inv):
    rp = lambda f: pd.read_parquet(Path(inv) / f)
    PL, CD, TR = rp("plots.parquet"), rp("conds.parquet"), rp("trees.parquet")
    for D, cols in ((PL, ("MACRO_BREAKPOINT_DIA", "REMPER")), (CD, ("CONDPROP_UNADJ", "FORTYPCD", "COND_STATUS_CD", "CONDID")),
                    (TR, ("DIA", "TPA_UNADJ", "DRYBIO_AG", "DRYBIO_FOLIAGE", "STATUSCD"))):
        for c in cols:
            if c in D:
                D[c] = pd.to_numeric(D[c], errors="coerce")
    return PL, CD, TR


def plot_group(CD, ft2grp):
    """plot -> FORTYPGRP of its forest condition with the largest CONDPROP_UNADJ (ties: lowest CONDID); 999 if missing"""
    c = CD[CD.COND_STATUS_CD == 1].sort_values(["PLT_CN", "CONDPROP_UNADJ", "CONDID"], ascending=[True, False, True])
    top = c.drop_duplicates("PLT_CN")
    g = [ft2grp.get(int(x), 999) if pd.notna(x) else 999 for x in top.FORTYPCD]
    return pd.Series(g, index=top.PLT_CN.astype(str).values)


def fia_current(inv, evalid, st="ME"):
    """per plot forest area (ac of plot footprint x adj), live DRYBIO_AG and DRYBIO_FOLIAGE (lb x adj); fia.R arithmetic"""
    PL, CD, TR = read_inv(inv)
    adj = Design(inv, evalid).adj()
    pl = PL[(PL.STATE == st) & (PL.in_domain == True)][["CN", "MACRO_BREAKPOINT_DIA"]].rename(columns={"CN": "PLT_CN"}).merge(adj, on="PLT_CN")
    cf = CD[(CD.STATE == st) & (CD.COND_STATUS_CD == 1)].merge(pl, on="PLT_CN")
    cf["cadj"] = np.where(cf.PROP_BASIS == "MACR", cf.ADJ_FACTOR_MACR, cf.ADJ_FACTOR_SUBP)
    area = (cf.CONDPROP_UNADJ * cf.cadj).groupby(cf.PLT_CN).sum()
    tr = TR[TR.STATE == st].merge(cf[["PLT_CN", "CONDID", "MACRO_BREAKPOINT_DIA", "ADJ_FACTOR_MACR", "ADJ_FACTOR_SUBP", "ADJ_FACTOR_MICR"]],
                                  on=["PLT_CN", "CONDID"])
    tr["tadj"] = np.where(tr.DIA < 5, tr.ADJ_FACTOR_MICR, np.where(tr.MACRO_BREAKPOINT_DIA.notna() & (tr.DIA >= tr.MACRO_BREAKPOINT_DIA),
                          tr.ADJ_FACTOR_MACR, tr.ADJ_FACTOR_SUBP))
    lv = tr[(tr.STATUSCD == 1) & (tr.DIA >= 1) & tr.TPA_UNADJ.notna()]
    ag = (lv.TPA_UNADJ * lv.tadj * lv.DRYBIO_AG).groupby(lv.PLT_CN).sum()
    agf = (lv.TPA_UNADJ * lv.tadj * (lv.DRYBIO_AG + lv.DRYBIO_FOLIAGE.fillna(0))).groupby(lv.PLT_CN).sum()
    return dict(area=area, ag=ag, agf=agf, CD=CD)


def fia_grm(inv, e3, st="ME"):
    """per plot gross, mortality, net growth (lb yr-1 x adj) and the remeasured plot set; fia.R GRM arithmetic"""
    PL, CD, _ = read_inv(inv)
    GR = pd.read_parquet(Path(inv) / "grm.parquet")
    for c in ("MICR_SUBPTYP_GRM_AL_FOREST", "MICR_TPAGROW_UNADJ_AL_FOREST", "MICR_TPAMORT_UNADJ_AL_FOREST", "MID_AG", "BEGIN_AG", "END_AG", "PREV_AG"):
        GR[c] = pd.to_numeric(GR[c], errors="coerce")
    adj = Design(inv, e3).adj()
    pl3 = adj.merge(PL[(PL.STATE == st) & (PL.in_domain == True)][["CN", "REMPER"]].rename(columns={"CN": "PLT_CN"}), on="PLT_CN")
    g = GR[GR.STATE == st].merge(pl3, on="PLT_CN")
    comp = g.MICR_COMPONENT_AL_FOREST.fillna("").astype(str); sp = g.MICR_SUBPTYP_GRM_AL_FOREST
    gadj = np.select([sp == 1, sp == 2, sp == 3], [g.ADJ_FACTOR_SUBP, g.ADJ_FACTOR_MICR, g.ADJ_FACTOR_MACR], 0.0)
    gadj = np.nan_to_num(gadj.astype(float)); nz = lambda x: x.fillna(0.0)
    mort = comp.str.match("^MORTALITY") * nz(g.MICR_TPAMORT_UNADJ_AL_FOREST) * gadj * nz(g.MID_AG)
    endv = np.where(comp.isin(["SURVIVOR", "INGROWTH"]) | comp.str.match("^REVERSION"), nz(g.END_AG),
                    np.where(comp.str.match("^(CUT|DIVERSION)"), nz(g.MID_AG), 0.0))
    begv = np.where(comp.isin(["SURVIVOR", "CUT1", "DIVERSION1", "MORTALITY1"]), np.where(g.BEGIN_AG.notna(), g.BEGIN_AG, nz(g.PREV_AG)), 0.0)
    net = np.where(g.REMPER.notna() & (g.REMPER > 0), nz(g.MICR_TPAGROW_UNADJ_AL_FOREST) * gadj * (endv - begv) / g.REMPER, 0.0)
    ym = pd.Series(np.asarray(mort, float)).groupby(g.PLT_CN.values).sum(); yn = pd.Series(net).groupby(g.PLT_CN.values).sum()
    yg = ym.add(yn, fill_value=0.0)
    forest = set(CD[CD.COND_STATUS_CD == 1].PLT_CN)
    rem = PL[(PL.STATE == st) & (PL.in_domain == True) & PL.CN.isin(set(adj.PLT_CN)) & (PL.REMPER > 0) & PL.CN.isin(forest)].CN
    return dict(gross_growth=yg, mortality=ym, net_growth=yn, remeasured=set(rem.astype(str)))


# ---------------------------------------------------------------------------------------------------- model per plot C1
def fvs_c1(f):
    P = pd.read_parquet(f); out = {}
    for arm, Pa in P.groupby("arm"):
        sc = Pa.stock_scale.iloc[0]; Y = 10.0
        out[arm] = dict(gross_growth=sc * Pa.groupby("PLT_CN").gross.sum() / Y, mortality=sc * Pa.groupby("PLT_CN").mort.sum() / Y,
                        stock=Pa[Pa.year == 5].groupby("PLT_CN").stock0.sum(), scale=sc)
        out[arm]["net_growth"] = out[arm]["gross_growth"].sub(out[arm]["mortality"], fill_value=0.0)
    return out


def treelist_c1(f, bd, fia_ag):
    S = pd.read_parquet(f); plt = S.stand.str.rsplit("_", n=1).str[0]
    stock0 = S.stock0.groupby(plt).sum()
    sc = bd.D.total(fia_ag)[0] / bd.D.total(stock0)[0]
    g = (S.gate5_gross + S.gate10_gross).groupby(plt).sum() / 10.0 * sc
    m = (S.gate5_mort_dying_tree + S.gate10_mort_dying_tree).groupby(plt).sum() / 10.0 * sc
    return dict(gross_growth=g, mortality=m, net_growth=g - m, stock=stock0, scale=sc)


def cem_c1(f):
    y = pd.read_csv(f, dtype={"PLT_CN": str}).set_index("PLT_CN")
    return dict(gross_growth=y.gross, mortality=y.mort, net_growth=y.net, stock=y.stock, scale=1.0)


# ---------------------------------------------------------------------------------------------------- C3 hindcast frames
def h1_setup(cfgp, restricted):
    import aggregate_h1 as AH
    cfg = yaml.safe_load(Path(cfgp).read_text()); Rd = Path(restricted); Bv = Rd / "inventory_1999_2003"
    ev = int(cfg["design"]["evalid"]); bins = cfg["horizon_bins"]
    V = pd.read_parquet(Rd / "chains.parquet"); pl = pd.read_parquet(Bv / "plots.parquet")
    V["MACRO_BREAKPOINT_DIA"] = V.PLT_CN.map(dict(zip(pl.CN, pl.MACRO_BREAKPOINT_DIA)))
    S = pd.read_parquet(Bv / "strata.parquet"); S = S[S.EVALID == ev]
    T = pd.read_parquet(Rd / "obs_trees.parquet")
    nvp = V[V.valid_primary].groupby("chain_id").visit.max(); inD = set(V[V.v2_in_design].chain_id)
    h1 = sorted(set(nvp[nvp >= 2].index) & inD)
    O, W, Tx = AH.observed(V[V.chain_id.isin(h1)], T[T.chain_id.isin(h1)], S)
    unit = V[V.visit == 2].set_index("chain_id").PLT_CN
    v1plt = V[V.visit == 1].set_index("chain_id").PLT_CN
    OFF = {}
    for cid, d in V[V.chain_id.isin(h1)].sort_values(["chain_id", "visit"]).groupby("chain_id"):
        o, yp = 0, None
        for r in d.itertuples():
            if r.visit > 1:
                o += max(1, int(round(r.REMPER)) if pd.notna(r.REMPER) and r.REMPER > 0 else int(r.INVYR - yp))
            OFF[(cid, r.visit)] = o; yp = r.INVYR
    return dict(AH=AH, cfg=cfg, V=V, O=O, W=W, Tx=Tx, unit=unit, v1plt=v1plt, h1=h1, nvp=nvp, OFF=OFF, bins=bins, ev=ev, Bv=Bv)


def h1_frame(H, values, eng, arm, hb):
    """per chain projected and observed agc_stock in horizon bin hb, chain set primary (aggregate_h1.main arithmetic);
    also the chain's observed visit 1 agc_stock (null model)"""
    AH, V, O, Tx, h1 = H["AH"], H["V"], H["O"], H["Tx"], H["h1"]
    Pv = pd.read_parquet(Path(values) / f"{eng}__{arm}.parquet"); ok = set(Pv.chain_id)
    Pr = AH.projected(Pv, H["W"])
    M = O.merge(Pr, on=["chain_id", "visit"], how="left", suffixes=("_o", "_p"))
    v1 = V[V.visit == 1]
    failed = set(h1) - ok - set(v1.chain_id[~v1.chain_id.isin(set(Tx[(Tx.visit == 1) & Tx.live].chain_id))])
    M = M[~M.chain_id.isin(failed)]
    M["offset"] = [H["OFF"].get((c, v), np.nan) for c, v in zip(M.chain_id, M.visit)]
    for c in [c for c in M.columns if c.endswith("_p")]:
        M[c] = M[c].fillna(0.0).where(M.visit == 1, M[c].fillna(0.0)) if c.startswith(AH.STOCKS) else M[c]
    M["bin"] = [AH.bin_of(o, H["bins"]) for o in M.offset]
    sub = M[M.bin == hb]
    nvp = H["nvp"]; keep = [c for c, v in zip(sub.chain_id, sub.visit) if c in set(nvp[nvp >= v].index) & set(h1)]
    sub = sub[sub.chain_id.isin(set(keep))]
    x1 = O[O.visit == 1].set_index("chain_id").agc_stock
    u = sub.chain_id.map(H["unit"]).astype(str)
    return pd.DataFrame(dict(chain_id=sub.chain_id.values, unit=u.values, y=sub.agc_stock_p.values, x=sub.agc_stock_o.values,
                             x1=sub.chain_id.map(x1).values)), len(failed)


# ---------------------------------------------------------------------------------------------------- main
def main(argv):
    ap = argparse.ArgumentParser()
    ap.add_argument("--cfg", default=str(ROOT / "config/score/score_v1.yaml"))
    ap.add_argument("--pairs-root", default=(__import__("os").environ.get("PME_HOME", __import__("os").path.expanduser("~/perseus_me")) + "/pairs"))
    ap.add_argument("--draws", type=int, default=0); ap.add_argument("--out", default="")
    ap.add_argument("--check-repro", action="store_true")
    ap.add_argument("--dump-draws", default="")   # T7 composite hook (tools/composite/t4_hook.py); off by default
    ap.add_argument("--mpi2-ext", default="")     # MPI v2 hook (tools/mpi2/ext.py, JSON config); off by default
    ap.add_argument("--ens-ext", default="")      # track G ensemble hook (tools/ensemble/ens_ext.py, JSON config); off by default
    ap.add_argument("--complete-ext", default="")  # track J completion hook (tools/complete/ext_j.py, JSON config); off by default
    ap.add_argument("--mpi22-ext", default="")     # track K MPI v2.2 hook (tools/mpi22/ext22.py, JSON config); off by default
    ap.add_argument("--mpi23-ext", default="")     # MPI v2.3 hook (tools/mpi23/ext23.py, track K3); off by default
    a = ap.parse_args(argv)
    t0 = time.time()
    cfg = yaml.safe_load(Path(a.cfg).read_text()); R = Path(cfg["run_root"]); B = a.draws or int(cfg["bootstrap"]["draws"])
    seed = int(cfg["bootstrap"]["seed"]); W = cfg["weights"]
    rel = Path(a.out) if a.out else R / "score" / "release"; rel.mkdir(parents=True, exist_ok=True)
    RS = R / "score" / "restricted"
    acc = dict(draws=B, seed=seed)
    for k in ("ref_forest_type", "ref_forest_type_group"):
        assert md5(cfg[k]["path"]) == cfg[k]["md5"], k
    ft = pd.read_csv(cfg["ref_forest_type"]["path"]); ft2grp = dict(zip(ft.VALUE.astype(int), ft.TYPGRPCD.astype(int)))
    gn = pd.read_csv(cfg["ref_forest_type_group"]["path"]); gname = dict(zip(gn.VALUE.astype(int), gn.MEANING))
    E = cfg["evalid"]; inv = R / "inventory"
    TG = pd.read_csv(R / "targets/targets.csv"); TG = TG[TG.scope == "ME"].set_index("quantity")

    # ---- domains (2024 plots)
    cur = fia_current(inv, E["current"]); grm = fia_grm(inv, E["grm"])
    grp = plot_group(cur["CD"], ft2grp)
    nrem = grp[grp.index.isin(grm["remeasured"])].value_counts()
    kept = sorted(int(g) for g, n in nrem.items() if n >= cfg["domains"]["min_remeasured_plots"] and g != 999)
    domains = [str(g) for g in kept] + ["other"]
    dom = grp.map(lambda g: str(g) if g in kept else "other")
    label = {str(g): gname.get(g, str(g)) for g in kept}; label["other"] = "other groups, nonstocked, missing"
    other_members = sorted(int(g) for g in set(grp) if g not in kept)
    ss = np.random.SeedSequence(seed).spawn(4)
    bd1 = BD(inv, E["current"], B, np.random.default_rng(ss[0])); bd3 = BD(inv, E["grm"], B, parent=bd1)
    acc["strata_count_mismatch"] = dict(current=bd1.n_mismatch, grm=bd3.n_mismatch)
    K = len(domains)
    A_pt = bd1.point(dom_matrix(bd1, cur["area"], dom, domains)); A_bt = bd1.boot(dom_matrix(bd1, cur["area"], dom, domains))
    aw = A_pt[:K] / A_pt[:K].sum()
    acc["b_area_sum"] = dict(domains_ha=float(A_pt[:K].sum() / AC_HA), state_ha=float(A_pt[K] / AC_HA),
                            targets_ha=float(TG.loc["forest_area", "value"]), rel=float(abs(A_pt[:K].sum() - A_pt[K]) / A_pt[K]),
                            rel_targets=float(abs(A_pt[K] / AC_HA - TG.loc["forest_area", "value"]) / TG.loc["forest_area", "value"]))
    # FIA per domain
    QS = ("gross_growth", "mortality", "net_growth")
    F_pt, F_bt = {}, {}
    for q in QS:
        Y = dom_matrix(bd3, grm[q], dom, domains); F_pt[q] = bd3.point(Y); F_bt[q] = bd3.boot(Y)
    acc["b_fia_grm_vs_targets"] = {q: dict(ours_tg=float(F_pt[q][K] * LB2TG), targets_tg=float(TG.loc[q, "value"]),
                                           rel=float(abs(F_pt[q][K] * LB2TG - TG.loc[q, "value"]) / TG.loc[q, "value"])) for q in QS}
    Yag = dom_matrix(bd1, cur["ag"], dom, domains); Yagf = dom_matrix(bd1, cur["agf"], dom, domains)
    stock_pt = bd1.point(Yag); stock_bt = bd1.boot(Yag)
    acc["b_fia_stock_vs_targets"] = dict(ours=float(stock_pt[K] * LB2TG), targets=float(TG.loc["ag_live_stock", "value"]))
    phi = 1 - stock_pt / bd1.point(Yagf); phi_bt = 1 - stock_bt / bd1.boot(Yagf)
    # plots per domain
    cnt_cur = pd.Series(bd1.plots).map(dom).value_counts(); cnt_rem = dom[dom.index.isin(grm["remeasured"])].value_counts()

    # ---- C1 model per plot
    gv = pd.read_csv(R / "release_perseus/gate_verdicts.csv"); g2 = pd.read_csv(R / "gate_t2/gate_verdicts_t2.csv")
    gv_tot = gv[gv.gate_type == "totals"].set_index(["engine", "arm", "quantity"]).ratio
    gv_pair = gv[gv.gate_type == "pairs"].set_index(["engine", "arm", "quantity"]).ratio
    g2t = g2.set_index(["engine", "arm", "quantity"]).ratio
    c1src = {("fvs", arm): v for arm, v in fvs_c1(RS / "fvs_gate/fvs_gate_stand_values.parquet").items()}
    sr = R / "ci_t2_engines/stand_results"
    c1src[("acd141", "acd_v141")] = treelist_c1(sr / "stand_results__acd141__me_state_t2_acd141.parquet", bd1, cur["ag"])
    c1src[("osm", "segmented")] = treelist_c1(sr / "stand_results__osm__me_state_t2_osm.parquet", bd1, cur["ag"])
    c1src[("cem", "engine_seeded_v2")] = cem_c1(RS / "cem_plot_gate.csv.gz")
    ENG = [("fvs", "default"), ("fvs", "fvsmodern_bayes"), ("fvs", "study_recal"), ("fvs", "acd_default"), ("acd141", "acd_v141"),
           ("osm", "segmented"), ("cem", "engine_seeded_v2"), ("cbm_gated", "FVS_FIAW_NEW"), ("cbm_af", "papa2023"),
           ("landis", "registered_tables"), ("fia_curves", "hybrid_fits")]
    STATEWIDE = {("cbm_gated", "FVS_FIAW_NEW"), ("cbm_af", "papa2023"), ("landis", "registered_tables"), ("fia_curves", "hybrid_fits")}
    FOL = {("cbm_gated", "FVS_FIAW_NEW"), ("cbm_af", "papa2023"), ("landis", "registered_tables")}
    rows = []          # scores_by_engine_domain
    ERR = {}           # (eng, arm, comp, variant) -> dict(pt=(Q,K) |e| point, bt=(B,Q,K) or (B,Q,1), by_domain)
    NULL = {}          # comp -> dict(pt, bt)
    repro = []

    def add_rows(eng, arm, comp, q, mv, fv, unit, e_pt, e_bt, src, flag="", doms=None, variant="primary"):
        doms = doms or (domains + ["statewide"])
        for j, d in enumerate(doms):
            lo, hi = (np.nanpercentile(e_bt[:, j], [2.5, 97.5]) if e_bt is not None and np.isfinite(e_bt[:, j]).any() else (np.nan, np.nan))
            rows.append(dict(engine=eng, arm=arm, component=comp, quantity=q, domain=d, domain_label=label.get(d, d), variant=variant,
                             model_value=mv[j] if mv is not None else np.nan, fia_value=fv[j] if fv is not None else np.nan, unit=unit,
                             e=e_pt[j], abs_e=abs(e_pt[j]) if np.isfinite(e_pt[j]) else np.nan, e_lo95=lo, e_hi95=hi, source=src, flags=flag))

    def ln(m, f):
        with np.errstate(divide="ignore", invalid="ignore"):
            return np.where(f > 0, np.log(np.maximum(m, FLOOR * f) / f), np.nan)

    floors = []
    for ea in ENG:
        eng, arm = ea
        if ea in c1src:
            s = c1src[ea]; pt, bt = [], []
            for q in QS:
                Ym = dom_matrix(bd1, s[q], dom, domains); m_pt = bd1.point(Ym); m_bt = bd1.boot(Ym)
                e_pt = ln(m_pt, F_pt[q]); e_bt = ln(m_bt, F_bt[q])
                floors += [(eng, arm, "C1", q, d) for d, m, f in zip(domains + ["statewide"], m_pt, F_pt[q]) if m <= 0 < f]
                add_rows(eng, arm, "C1", q, m_pt * 0.45359237e-3 / (A_pt / AC_HA),
                         F_pt[q] * 0.45359237e-3 / (A_pt / AC_HA), "Mg dry biomass ha-1 yr-1", e_pt, e_bt,
                         {"fvs": "score/restricted/fvs_gate (rerun, per stand)", "acd141": "ci_t2_engines/stand_results", "osm": "ci_t2_engines/stand_results",
                          "cem": "score/restricted/cem_plot_gate.csv.gz"}[eng])
                pt.append(np.abs(e_pt[:K])); bt.append(np.abs(e_bt[:, :K]))
                ref = gv_tot.get((eng, arm, q), np.nan) if eng in ("fvs", "cem") else g2t.get((eng, arm, q), np.nan)
                repro.append(dict(component="C1", engine=eng, arm=arm, quantity=q, ours=float(np.exp(e_pt[K])), registered=float(ref),
                                  abs_diff_ln=float(abs(e_pt[K] - np.log(ref))) if np.isfinite(ref) else np.nan))
            ERR[(eng, arm, "C1", "primary")] = dict(pt=np.array(pt), bt=np.stack(bt, 1), by_domain=True)
            # stock, unscored
            Ym = dom_matrix(bd1, s["stock"], dom, domains); m_pt = bd1.point(Ym) * s.get("scale", 1.0)
            add_rows(eng, arm, "stock_unscored", "ag_live_stock", m_pt * LB2TG, stock_pt * LB2TG, "Tg dry biomass", ln(m_pt, stock_pt), None,
                     "as C1", "unscored: starts from the inventory" if eng != "cem" else "unscored")
        else:   # statewide engines from gate_verdicts
            for variant in (("primary", "no_foliage_correction") if ea in FOL else ("primary",)):
                pt, bt = [], []
                for q in QS:
                    r = gv[(gv.gate_type == "totals") & (gv.engine == eng) & (gv.arm == arm) & (gv.quantity == q)].iloc[0]
                    if not np.isfinite(r.engine_value):
                        continue
                    corr = (1 - phi[K]) if (ea in FOL and variant == "primary") else 1.0
                    corr_bt = (1 - phi_bt[:, K]) if (ea in FOL and variant == "primary") else 1.0
                    mv = r.engine_value / LB2TG * corr
                    e_pt = np.array([ln(mv, F_pt[q][K])]); e_bt = ln(r.engine_value / LB2TG * corr_bt, F_bt[q][:, K]).reshape(-1, 1) * np.ones((B, 1))
                    fl = "; ".join(x for x in (r.note if isinstance(r.note, str) else "",
                                               "foliage corrected x (1 - phi_state)" if ea in FOL and variant == "primary" else "") if x)
                    add_rows(eng, arm, "C1", q, np.array([mv * 0.45359237e-3 / (A_pt[K] / AC_HA)]), np.array([F_pt[q][K] * 0.45359237e-3 / (A_pt[K] / AC_HA)]),
                             "Mg dry biomass ha-1 yr-1", e_pt, e_bt, "release_perseus/gate_verdicts.csv", fl, ["statewide"], variant)
                    pt.append(np.abs(e_pt)); bt.append(np.abs(e_bt))
                    if variant == "no_foliage_correction" or ea not in FOL:
                        repro.append(dict(component="C1", engine=eng, arm=arm, quantity=q, ours=float(np.exp(e_pt[0])), registered=float(r.ratio),
                                          abs_diff_ln=float(abs(e_pt[0] - np.log(r.ratio)))))
                ERR[(eng, arm, "C1", variant)] = dict(pt=np.array(pt), bt=np.stack(bt, 1), by_domain=False)
    # OSM continuous statewide sensitivity (gate_t2)
    for q in QS:
        r = g2[(g2.engine == "osm") & (g2.arm == "continuous") & (g2.quantity == q)].iloc[0]
        e = np.log(r.engine_value / r.fia_value)
        add_rows("osm", "continuous", "C1", q, np.array([r.engine_value]), np.array([r.fia_value]), "Tg dry biomass yr-1", np.array([e]), None,
                 "gate_t2/gate_verdicts_t2.csv", "sensitivity, not in composite", ["statewide"], "sensitivity")
    # C1 null: statewide FIA rate x domain area
    nb_pt, nb_bt = [], []
    for q in QS:
        n_pt = ln(F_pt[q][K] / A_pt[K] * A_pt[:K], F_pt[q][:K]); n_bt = ln((F_bt[q][:, K] / A_bt[:, K])[:, None] * A_bt[:, :K], F_bt[q][:, :K])
        nb_pt.append(np.abs(n_pt)); nb_bt.append(np.abs(n_bt))
        add_rows("null_model", "statewide_rate", "C1", q, None, None, "", np.append(n_pt, 0.0), np.column_stack([n_bt, np.zeros(B)]), "null model")
    NULL["C1"] = dict(pt=np.array(nb_pt), bt=np.stack(nb_bt, 1))

    # ---- C2 pairs
    import gate_pairs as GP
    PB = pd.read_csv(Path(a.pairs_root) / "me_state_std/pairs_built.csv", dtype={"pair_id": str})
    pdom = PB.set_index("pair_id").FORTYPCD.map(lambda x: ft2grp.get(int(x), 999) if pd.notna(x) else 999).map(lambda g: str(g) if g in kept else "other")
    psrc = {("fvs", "default"): ("me_state_std", "default"), ("fvs", "fvsmodern_bayes"): ("me_state_std", "fvsmodern_bayes"),
            ("fvs", "study_recal"): ("me_state_std", "study_recal"), ("fvs", "acd_default"): ("me_state_acd", "acd_default")}
    PR = {}
    for ea, (d, arm) in psrc.items():
        x = pd.read_csv(Path(a.pairs_root) / d / "pair_rows.csv", dtype={"pair_id": str}); PR[ea] = (x[x.arm == arm], "gate_verdicts.csv pairs")
    for eng, arm in (("acd141", "acd_v141"), ("osm", "continuous")):
        x = pd.read_csv(R / f"gate_t2/pairs_{eng}/pair_rows.csv", dtype={"pair_id": str}); PR[(eng, arm if eng == "acd141" else "segmented")] = (x, "gate_t2 pairs")
    base_ids = None; rngp = np.random.default_rng(ss[1]); Mp = None
    for ea, (x, refsrc) in PR.items():
        T, nf = GP.pair_table(x, PB); T = T.sort_values("pair_id").reset_index(drop=True)
        if Mp is None:
            base_ids = T.pair_id.values; dd = T.pair_id.map(pdom).values
            Mp = np.zeros((B, len(T)), np.int32)
            for k in domains:
                ix = np.where(dd == k)[0]
                if len(ix):
                    dr = rngp.integers(0, len(ix), (B, len(ix)))
                    for b in range(B):
                        Mp[b, ix] += np.bincount(dr[b], minlength=len(ix)).astype(np.int32)
            Dm = np.column_stack([(dd == k) for k in domains] + [np.ones(len(dd), bool)]).astype(float)
            npairs = Dm.sum(0)
            obs = {q: T[c].values for q, c in zip(QS, ("obs_gg", "obs_mort", "obs_net"))}
            O_pt = {q: (obs[q][:, None] * Dm).sum(0) / npairs for q in QS}
            O_bt = {q: (Mp @ (obs[q][:, None] * Dm)) / (Mp @ Dm) for q in QS}
            nb_pt, nb_bt = [], []
            for q in QS:
                n_pt = ln(np.full(K, O_pt[q][K]), O_pt[q][:K]); n_bt = ln(np.repeat(O_bt[q][:, [K]], K, 1), O_bt[q][:, :K])
                nb_pt.append(np.abs(n_pt)); nb_bt.append(np.abs(n_bt))
                add_rows("null_model", "statewide_rate", "C2", q, None, None, "", np.append(n_pt, 0.0), np.column_stack([n_bt, np.zeros(B)]), "null model")
            NULL["C2"] = dict(pt=np.array(nb_pt), bt=np.stack(nb_bt, 1))
        assert (T.pair_id.values == base_ids).all(), "pair sets differ between engines"
        mod = {q: T[c].values for q, c in zip(QS, ("fvs_gg", "fvs_mort_r", "fvs_net"))}
        pt, bt = [], []
        for q in QS:
            m_pt = (mod[q][:, None] * Dm).sum(0) / npairs; m_bt = (Mp @ (mod[q][:, None] * Dm)) / (Mp @ Dm)
            e_pt = ln(m_pt, O_pt[q]); e_bt = ln(m_bt, O_bt[q])
            e_pt[:K][npairs[:K] < MIN_UNITS] = np.nan; e_bt[:, :K][:, npairs[:K] < MIN_UNITS] = np.nan
            add_rows(ea[0], ea[1], "C2", q, m_pt, O_pt[q], "Mg dry biomass ha-1 yr-1 (pair mean)", e_pt, e_bt,
                     "pairs/me_state_*/pair_rows.csv" if ea[0] == "fvs" else f"gate_t2/pairs_{ea[0]}/pair_rows.csv",
                     "osm pair arm continuous" if ea[0] == "osm" else "")
            pt.append(np.abs(e_pt[:K])); bt.append(np.abs(e_bt[:, :K]))
            ref = gv_pair.get((ea[0], ea[1], q), np.nan) if ea[0] == "fvs" else \
                pd.read_csv(ROOT / "docs/engines/gate_pairs.csv").set_index(["engine", "arm", "quantity"]).ratio.get((ea[0], "continuous" if ea[0] == "osm" else ea[1], q), np.nan)
            repro.append(dict(component="C2", engine=ea[0], arm=ea[1], quantity=q, ours=float(np.exp(e_pt[K])), registered=float(ref),
                              abs_diff_ln=float(abs(e_pt[K] - np.log(ref)))))
        ERR[(ea[0], ea[1], "C2", "primary")] = dict(pt=np.array(pt), bt=np.stack(bt, 1), by_domain=True)

    # ---- C3 hindcast H1
    Hd = R / "hindcast/restricted"; H = h1_setup(ROOT / "config/hindcast/perseus_me_hindcast.yaml", Hd)
    _, CDh, _ = read_inv(H["Bv"])
    gh = plot_group(CDh, ft2grp).map(lambda g: str(g) if g in kept else "other")
    bdc = BD(H["Bv"], H["ev"], B, np.random.default_rng(ss[2]))
    h1ref = pd.read_csv(R / "hindcast/release/hindcast_t3.csv")
    c3_null_done = False; nb_pt, nb_bt = [], []
    for arm in ("default", "fvsmodern_bayes", "study_recal", "acd_default"):
        pt, bt = [], []
        for hb in cfg["quantities"]["C3"]:
            fr, nfail = h1_frame(H, Hd / "values", "fvs", arm, hb)
            fr["dom"] = fr.chain_id.map(H["v1plt"]).astype(str).map(gh)
            acc.setdefault("c3_chains_without_visit1_group", {})[f"{arm}/{hb}"] = int(fr.dom.isna().sum())
            fr["dom"] = fr.dom.fillna("other")
            ud = dict(zip(fr.unit, fr.dom))
            Yy = dom_matrix(bdc, fr.groupby("unit").y.sum(), ud, domains); Yx = dom_matrix(bdc, fr.groupby("unit").x.sum(), ud, domains)
            Y1 = dom_matrix(bdc, fr.groupby("unit").x1.sum(), ud, domains)
            nch = np.array([(fr.dom == k).sum() for k in domains] + [len(fr)])
            r_pt = bdc.point(Yy) / bdc.point(Yx); r_bt = bdc.boot(Yy) / bdc.boot(Yx)
            e_pt = ln(r_pt, np.ones_like(r_pt)); e_bt = ln(r_bt, np.ones_like(r_bt))
            e_pt[:K][nch[:K] < MIN_UNITS] = np.nan; e_bt[:, :K][:, nch[:K] < MIN_UNITS] = np.nan
            add_rows("fvs", arm, "C3", hb, bdc.point(Yy) * LB2TG, bdc.point(Yx) * LB2TG, "Tg C (chain set, agc_stock)", e_pt, e_bt,
                     "hindcast/restricted/values (T3 H1)", f"chains {'/'.join(str(int(n)) for n in nch)}; in sample" if arm in ("study_recal", "fvsmodern_bayes") else
                     f"chains {'/'.join(str(int(n)) for n in nch)}")
            pt.append(np.abs(e_pt[:K])); bt.append(np.abs(e_bt[:, :K]))
            ref = h1ref[(h1ref.engine == "fvs") & (h1ref.arm == arm) & (h1ref.chain_set == "primary") & (h1ref.horizon_bin == hb) & (h1ref.quantity == "agc_stock")].ratio.iloc[0]
            repro.append(dict(component="C3", engine="fvs", arm=arm, quantity=hb, ours=float(r_pt[K]), registered=float(ref),
                              abs_diff_ln=float(abs(np.log(r_pt[K]) - np.log(ref))), tolerance="printed precision 6 significant digits"))
            if not c3_null_done:   # null: visit 1 stock x statewide observed change of the same chains
                G_pt = bdc.point(Yx)[K] / bdc.point(Y1)[K]; G_bt = bdc.boot(Yx)[:, K] / bdc.boot(Y1)[:, K]
                n_pt = ln(G_pt * bdc.point(Y1)[:K], bdc.point(Yx)[:K]); n_bt = ln(G_bt[:, None] * bdc.boot(Y1)[:, :K], bdc.boot(Yx)[:, :K])
                n_pt[nch[:K] < MIN_UNITS] = np.nan; n_bt[:, nch[:K] < MIN_UNITS] = np.nan
                nb_pt.append(np.abs(n_pt)); nb_bt.append(np.abs(n_bt))
                add_rows("null_model", "statewide_rate", "C3", hb, None, None, "", np.append(n_pt, 0.0), np.column_stack([n_bt, np.zeros(B)]), "null model")
        c3_null_done = True
        ERR[("fvs", arm, "C3", "primary")] = dict(pt=np.array(pt), bt=np.stack(bt, 1), by_domain=True)
    NULL["C3"] = dict(pt=np.array(nb_pt), bt=np.stack(nb_bt, 1))

    if a.mpi2_ext:     # MPI v2: extra components on the existing draw streams; no new random numbers, no existing entry changed
        sys.path.insert(0, str(ROOT / "tools/mpi2")); import ext as mpi2_ext
        mpi2_ext.extend(a.mpi2_ext, locals())

    # ---- C4 projection index
    inv04 = Hd / "series_inv/inv_2004"; aoi04 = json.loads((Hd / "series_inv/aoi_2004.json").read_text())
    e04 = int(aoi04["evalids"]["ME"]["current"]); assert e04 == int(E["fia_2004"])
    c04 = fia_current(inv04, e04); g04 = plot_group(c04["CD"], ft2grp).map(lambda g: str(g) if g in kept else "other")
    bd04 = BD(inv04, e04, B, np.random.default_rng(ss[3]))
    Y04 = dom_matrix(bd04, c04["ag"], g04, domains); b04_pt = bd04.point(Y04); b04_bt = bd04.boot(Y04)
    s04 = pd.read_csv(R / "hindcast/series/targets_2004.csv"); s04 = s04[s04.scope == "ME"].set_index("quantity").value
    acc["b_fia_2004_stock"] = dict(ours=float(b04_pt[K] * LB2TG), series=float(s04["ag_live_stock"]),
                                   rel=float(abs(b04_pt[K] * LB2TG - s04["ag_live_stock"]) / s04["ag_live_stock"]))
    g_pt = np.log(stock_pt / b04_pt) / 20.0; g_bt = np.log(stock_bt / b04_bt) / 20.0
    IF = {y: (np.exp(h * g_pt), np.exp(h * g_bt)) for y, h in ((2050, 25), (2075, 50))}
    sc_tab = pd.read_csv(R / "release_perseus/scenario_table.csv")
    pc_y50 = pd.read_csv(R / "ci_y50/release/projection_ci.csv"); pc_t2 = pd.read_csv(R / "ci_t2_engines/release/projection_ci.csv")
    pv = {("fvs", arm): {sc: R / ("ci_y50/plot_values/" + ("fvs_perseus_rule" if sc == "perseus_rule" else "fvs_scenarios")) / f"fvs__{arm}__{sc}.parquet"
                         for sc in ("bau", "no_harvest", "perseus_rule")} for arm in ("default", "fvsmodern_bayes", "study_recal", "acd_default")}
    pv[("acd141", "acd_v141")] = {sc: R / f"ci_t2_engines/plot_values/acd141__acd_v141__{sc}.parquet" for sc in ("bau", "no_harvest", "perseus_rule")}
    pv[("osm", "segmented")] = {sc: R / f"ci_t2_engines/plot_values/osm__segmented__{sc}.parquet" for sc in ("bau", "no_harvest", "perseus_rule")}
    pv[("cem", "engine_seeded_v2")] = {sc: R / f"ci_y50/plot_values/cem/cem__engine_seeded_v2__{sc}.csv.gz" for sc in ("bau", "no_harvest", "perseus_rule")}
    y50x = {e: pd.read_csv(R / f"engines/{e}/diagnostics/y50_executed.csv").set_index("scenario") for e in ("acd141", "osm")}
    PI = []
    for k_, nm in ((2050, "fia_trend_2050"), (2075, "fia_trend_2075")):
        lo, hi = np.percentile(IF[k_][1], [2.5, 97.5], axis=0)
        for j, d in enumerate(domains + ["statewide"]):
            PI.append(dict(engine="fia_trend", arm="ln(B2024/B2004)/20 extrapolated", scenario="observed_trend", domain=d, domain_label=label.get(d, d),
                           year=k_, index=IF[k_][0][j], lo95=lo[j], hi95=hi[j], source="score: inv_2004 (236152) and inventory (232401) design totals",
                           note="plausibility benchmark, not truth"))
    for ea in ENG:
        eng, arm = ea
        if ea in pv:
            for sc, f in pv[ea].items():
                X = pd.read_parquet(f) if str(f).endswith("parquet") else pd.read_csv(f, dtype={"PLT_CN": str})
                X["PLT_CN"] = X.PLT_CN.astype(str); X = X.set_index("PLT_CN")
                T = {y: (bd1.point(dom_matrix(bd1, X[str(y)], dom, domains)), bd1.boot(dom_matrix(bd1, X[str(y)], dom, domains))) for y in (2025, 2050, 2075)}
                for y in (2050, 2075):
                    i_pt = T[y][0] / T[2025][0]; i_bt = T[y][1] / T[2025][1]; lo, hi = np.percentile(i_bt, [2.5, 97.5], axis=0)
                    note = "y50 entries not executed in per plot values (T2 primary rows)" if (y == 2075 and eng in ("acd141", "osm")) else ""
                    for j, d in enumerate(domains + ["statewide"]):
                        PI.append(dict(engine=eng, arm=arm, scenario=sc, domain=d, domain_label=label.get(d, d), year=y, index=i_pt[j], lo95=lo[j],
                                       hi95=hi[j], source=str(f).replace(str(R) + "/", "").rsplit("/", 1)[0] + " (restricted per plot)", note=note))
                    if eng in ("acd141", "osm") and y == 2075 and sc in ("bau", "perseus_rule"):
                        yx = y50x[eng].loc[sc]; i_x = yx.ag_live_y50_executed / (T[2025][0][K] * LB2TG)
                        PI.append(dict(engine=eng, arm=arm, scenario=sc, domain="statewide", domain_label="statewide", year=2075, index=i_x, lo95=np.nan,
                                       hi95=np.nan, source=f"engines/{eng}/diagnostics/y50_executed.csv", note="T1 convention, y50 entries executed"))
                    if sc == "bau" and y == 2050:
                        e_pt = ln(i_pt, IF[2050][0]); e_bt = ln(i_bt, IF[2050][1])
                        add_rows(eng, arm, "C4", "bau_2050_index", i_pt, IF[2050][0], "index (2025 = 1)", e_pt, e_bt, "per plot projections", "plausibility benchmark")
                        ERR[(eng, arm, "C4", "primary")] = dict(pt=np.abs(e_pt[:K])[None], bt=np.abs(e_bt[:, :K])[:, None], by_domain=True)
                        pc = pc_y50 if eng in ("fvs", "cem") else pc_t2
                        q = pc[(pc.engine == eng) & (pc.arm == arm) & (pc.scenario == "bau")].set_index("year").total_TgC
                        repro.append(dict(component="C4", engine=eng, arm=arm, quantity="bau_2050_index", ours=float(i_pt[K]),
                                          registered=float(q[2050] / q[2025]), abs_diff_ln=float(abs(np.log(i_pt[K]) - np.log(q[2050] / q[2025])))))
        else:
            for sc in ("bau", "no_harvest", "perseus_rule"):
                r = sc_tab[(sc_tab.engine == eng) & (sc_tab.arm == arm) & (sc_tab.scenario == sc) & (sc_tab.climate_id == "baseline") &
                           (sc_tab.harvest_basis.isin(["frozen", "perseus_rule_sensitivity"]))]
                if r.empty:
                    continue
                r = r.iloc[0]
                for y in (2050, 2075):
                    PI.append(dict(engine=eng, arm=arm, scenario=sc, domain="statewide", domain_label="statewide", year=y,
                                   index=r[f"ag_live_TgC_{y}"] / r["ag_live_TgC_2025"], lo95=np.nan, hi95=np.nan,
                                   source="release_perseus/scenario_table.csv", note=f"harvest basis {r.harvest_basis}"))
                if sc == "bau":
                    i = r["ag_live_TgC_2050"] / r["ag_live_TgC_2025"]
                    e_pt = np.array([ln(i, IF[2050][0][K])]); e_bt = ln(i, IF[2050][1][:, K]).reshape(-1, 1)
                    add_rows(eng, arm, "C4", "bau_2050_index", np.array([i]), np.array([IF[2050][0][K]]), "index (2025 = 1)", e_pt, e_bt,
                             "release_perseus/scenario_table.csv", "plausibility benchmark; statewide only", ["statewide"])
                    ERR[(eng, arm, "C4", "primary")] = dict(pt=np.abs(e_pt)[None], bt=np.abs(e_bt)[:, None], by_domain=False)
    n_pt = ln(np.full(K, IF[2050][0][K]), IF[2050][0][:K]); n_bt = ln(np.repeat(IF[2050][1][:, [K]], K, 1), IF[2050][1][:, :K])
    NULL["C4"] = dict(pt=np.abs(n_pt)[None], bt=np.abs(n_bt)[:, None])
    add_rows("null_model", "statewide_rate", "C4", "bau_2050_index", None, None, "", np.append(n_pt, 0.0), np.column_stack([n_bt, np.zeros(B)]), "null model")

    # ---- component and composite scores
    def wmean(x, by_domain):
        """area weighted mean over domains (nan cells dropped, weights renormalized), then mean over quantities"""
        if not by_domain:
            return np.nanmean(x, axis=-2)[..., 0] if x.ndim == 3 else np.nanmean(x[:, 0])
        w = np.broadcast_to(aw, x.shape); v = np.isfinite(x)
        per_q = np.nansum(np.where(v, x * w, 0), -1) / np.where(v, w, 0).sum(-1)
        return np.nanmean(per_q, -1)
    CS = []; comp_tab = {}
    for (eng, arm, c, var), d in ERR.items():
        s_pt = float(wmean(d["pt"][None], d["by_domain"])[0]) if d["by_domain"] else float(np.nanmean(d["pt"]))
        s_bt = wmean(d["bt"], d["by_domain"]) if d["by_domain"] else np.nanmean(d["bt"][:, :, 0], 1)
        n_pt = float(wmean(NULL[c]["pt"][None], True)[0]) if d["by_domain"] else 0.0
        n_bt = wmean(NULL[c]["bt"], True) if d["by_domain"] else np.zeros(B)
        comp_tab[(eng, arm, c, var)] = (s_pt, s_bt, n_pt, n_bt, d["by_domain"])
        lo, hi = np.percentile(s_bt, [2.5, 97.5])
        CS.append(dict(engine=eng, arm=arm, component=c, variant=var, by_domain=d["by_domain"], S_c=s_pt, S_c_lo95=lo, S_c_hi95=hi, S_null_c=n_pt,
                       weight=W[c], in_sample=c in cfg["in_sample"].get(f"{eng}/{arm}", [])))
    for c in COMP:
        s_pt = float(wmean(NULL[c]["pt"][None], True)[0]); s_bt = wmean(NULL[c]["bt"], True); lo, hi = np.percentile(s_bt, [2.5, 97.5])
        CS.append(dict(engine="null_model", arm="statewide_rate", component=c, variant="primary", by_domain=True, S_c=s_pt, S_c_lo95=lo, S_c_hi95=hi,
                       S_null_c=s_pt, weight=W[c], in_sample=False))

    if a.dump_draws:   # T7: save component draws and the bau_fia_matched C4 on the same draws; writes nothing to rel
        sys.path.insert(0, str(ROOT / "tools/composite")); import t4_hook
        t4_hook.dump(a.dump_draws, locals(), dom_matrix)
        if a.ens_ext:     # track G: ensembles on the same draws; writes only its own aggregate files
            sys.path.insert(0, str(ROOT / "tools/ensemble")); import ens_ext
            ens_ext.extend(a.ens_ext, locals())
        if a.complete_ext:   # track J: C2 and C3 of the engines without them, on the same draws; writes only its own aggregate files
            sys.path.insert(0, str(ROOT / "tools/complete")); import ext_j
            ext_j.extend(a.complete_ext, locals())
        if a.mpi22_ext:      # track K: v2.2 common pair support, landis C2 C3, ensembles; writes only its own files
            sys.path.insert(0, str(ROOT / "tools/mpi22")); import ext22
            ext22.extend(a.mpi22_ext, locals())
        if a.mpi23_ext:      # MPI v2.3 (track K3): v2.2 keys plus v2.3 rows and ensembles; writes only its own files
            sys.path.insert(0, str(ROOT / "tools/mpi23")); import ext23
            ext23.extend(a.mpi23_ext, locals())

    def composite(version, variant="primary"):
        comps = COMP if version == "A" else tuple(cfg["ranking_b_components"])
        out = []
        for eng, arm in ENG:
            have = [c for c in comps if (eng, arm, c, variant) in comp_tab or (variant != "primary" and (eng, arm, c, "primary") in comp_tab)]
            if not have:
                continue
            get = lambda c: comp_tab.get((eng, arm, c, variant), comp_tab.get((eng, arm, c, "primary")))
            wt = np.array([W[c] for c in have]); ws = wt.sum()
            S_pt = sum(W[c] * get(c)[0] for c in have) / ws; S_bt = sum(W[c] * get(c)[1] for c in have) / ws
            N_pt = sum(W[c] * get(c)[2] for c in have) / ws; N_bt = sum(W[c] * get(c)[3] for c in have) / ws
            dom_all = all(get(c)[4] for c in have); dom_w = sum(W[c] for c in have if get(c)[4]) / ws
            sk_pt = 1 - S_pt / N_pt if N_pt > 0 and dom_all else np.nan
            sk_bt = 1 - S_bt / N_bt if N_pt > 0 and dom_all else np.full(B, np.nan)
            full = (len(have) == len(comps)) and dom_all
            ins = [c for c in have if c in cfg["in_sample"].get(f"{eng}/{arm}", [])]
            out.append(dict(version=version, variant=variant, engine=eng, arm=arm, components=",".join(have), S=S_pt,
                            S_lo95=np.percentile(S_bt, 2.5), S_hi95=np.percentile(S_bt, 97.5), S_null=N_pt if dom_all else np.nan,
                            skill=sk_pt, skill_lo95=np.nanpercentile(sk_bt, 2.5) if np.isfinite(sk_pt) else np.nan,
                            skill_hi95=np.nanpercentile(sk_bt, 97.5) if np.isfinite(sk_pt) else np.nan,
                            coverage_component=ws / sum(W[c] for c in comps), coverage_domain=dom_w, tier=1 if full else 2,
                            in_sample_components=",".join(ins), _S_bt=S_bt))
        T = pd.DataFrame(out)
        for t in (1, 2):
            m = T.tier == t
            T.loc[m, "rank_in_tier"] = T.loc[m, "S"].rank(method="min")
        return T
    CR = pd.concat([composite("A"), composite("B"), composite("A", "no_foliage_correction"), composite("B", "no_foliage_correction")], ignore_index=True)
    CR = CR[~((CR.variant == "no_foliage_correction") & ~CR.apply(lambda r: (r.engine, r.arm) in FOL, axis=1))]
    RP = []
    for (v, var, t), g in CR[CR.variant == "primary"].groupby(["version", "variant", "tier"]):
        Sb = np.stack(g._S_bt.values, 1)                     # (B, engines)
        rk = Sb.argsort(1).argsort(1) + 1
        for i, r in enumerate(g.itertuples()):
            RP.append(dict(version=v, tier=t, engine=r.engine, arm=r.arm, n_engines=len(g), P_rank1=float((rk[:, i] == 1).mean()),
                           mean_rank=float(rk[:, i].mean()), rank_point=int(r.rank_in_tier), **{f"P_rank{k}": float((rk[:, i] == k).mean()) for k in range(2, len(g) + 1)}))
    CR = CR.drop(columns="_S_bt")

    # ---- domain summary
    DS = []
    for j, d in enumerate(domains + ["statewide"]):
        x = dict(domain=d, domain_label=label.get(d, d), members=",".join(str(m) for m in (other_members if d == "other" else ([] if d == "statewide" else [int(d)])))
                 or ("all" if d == "statewide" else ""),
                 plots_current_232401=int(cnt_cur.get(d, 0)) if d != "statewide" else int(cnt_cur.sum()),
                 plots_remeasured_232403=int(cnt_rem.get(d, 0)) if d != "statewide" else int(cnt_rem.sum()),
                 forest_area_ha=A_pt[j] / AC_HA, forest_area_lo95=np.percentile(A_bt[:, j], 2.5) / AC_HA, forest_area_hi95=np.percentile(A_bt[:, j], 97.5) / AC_HA,
                 area_share=aw[j] if j < K else 1.0, ag_live_stock_Tg=stock_pt[j] * LB2TG, foliage_share_phi=phi[j])
        for q in QS:
            r_pt = F_pt[q][j] * 0.45359237e-3 / (A_pt[j] / AC_HA); r_bt = F_bt[q][:, j] * 0.45359237e-3 / (A_bt[:, j] / AC_HA)
            x[f"fia_{q}_Mg_ha_yr"] = r_pt; x[f"fia_{q}_lo95"] = np.percentile(r_bt, 2.5); x[f"fia_{q}_hi95"] = np.percentile(r_bt, 97.5)
        x["holdout_pairs"] = int(npairs[j]); x["fia_trend_g_per_yr"] = g_pt[j]; x["fia_index_2050"] = IF[2050][0][j]; x["fia_index_2075"] = IF[2075][0][j]
        DS.append(x)
    DS = pd.DataFrame(DS)
    small = DS[(DS.domain != "statewide") & (DS.plots_current_232401 < int(cfg["min_plots_release"]))].domain.tolist()

    # ---- write
    SB = pd.DataFrame(rows); PIx = pd.DataFrame(PI); CSx = pd.DataFrame(CS); RPx = pd.DataFrame(RP); RE = pd.DataFrame(repro)
    for df in (SB, PIx):
        df.drop(df[df.domain.isin(small)].index, inplace=True)
    ff = "%.6g"
    SB.to_csv(rel / "scores_by_engine_domain.csv", index=False, float_format=ff)
    CSx.to_csv(rel / "component_scores.csv", index=False, float_format=ff)
    CR.to_csv(rel / "composite_rank.csv", index=False, float_format=ff)
    RPx.to_csv(rel / "rank_probabilities.csv", index=False, float_format=ff)
    DS.to_csv(rel / "domain_summary.csv", index=False, float_format=ff)
    PIx.to_csv(rel / "projection_index_by_domain.csv", index=False, float_format=ff)
    RE.to_csv(rel / "reproduction_checks.csv", index=False, float_format="%.10g")
    acc["a_reproduction"] = dict(max_abs_diff_ln_C1_C2_C4=float(RE[RE.component != "C3"].abs_diff_ln.max()),
                                 max_abs_diff_ln_C3=float(RE[RE.component == "C3"].abs_diff_ln.max()),
                                 passed_1e6=bool((RE[RE.component != "C3"].abs_diff_ln < 1e-6).all()),
                                 failing=RE[(RE.component != "C3") & ~(RE.abs_diff_ln < 1e-6)][["component", "engine", "arm", "quantity", "abs_diff_ln"]].to_dict("records"))
    acc["floors"] = [list(x) for x in floors]; acc["suppressed_domains"] = small; acc["domains"] = domains
    acc["c1_scales"] = {f"{e}/{a_}": float(v.get("scale", np.nan)) for (e, a_), v in c1src.items()}
    acc["wall_s"] = round(time.time() - t0, 1)
    (rel / "acceptance.json").write_text(json.dumps(acc, indent=1, default=float))
    return CR, RPx


def leak_scan(rel, R, pairs_root):
    """(d) no FIA CN, pair id or chain plot in released files or committed files; no coordinate columns"""
    ids = set()
    pb = pd.read_csv(Path(pairs_root) / "me_state_std/pairs_built.csv", dtype={"pair_id": str, "t1_id": str})
    ids |= set(pb.pair_id.str.strip()) | set(pb.t1_id.str.strip())
    ids |= set(pd.read_parquet(R / "hindcast/restricted/chains.parquet").PLT_CN.astype(str).str.strip())
    for f in ("plots.parquet", "conds.parquet", "trees.parquet"):
        d = pd.read_parquet(R / "inventory" / f)
        for c in ("CN", "PLT_CN", "PREV_PLT_CN"):
            if c in d:
                ids |= set(d[c].dropna().astype(str).str.strip())
    files = [p for p in Path(rel).rglob("*") if p.is_file()]
    files += [ROOT / f for f in subprocess.run(["git", "-C", str(ROOT), "ls-files"], capture_output=True, text=True).stdout.split()]
    hits, coords = [], []
    for p in files:
        try:
            txt = p.read_text(errors="ignore")
        except Exception:
            continue
        if any(t in ids for t in re.findall(r"\d{10,}", txt)):
            hits.append(str(p))
        if p.suffix == ".csv" and re.search(r"(^|,)(LAT|LON|LATITUDE|LONGITUDE)(,|$)", txt.split("\n", 1)[0], re.I):
            coords.append(str(p))
    return dict(files_scanned=len(files), identifiers=len(ids), files_with_identifier=hits, files_with_coordinate_columns=coords,
                passed=not hits and not coords)


if __name__ == "__main__":
    argv = sys.argv[1:]
    rep_chk = "--check-repro" in argv; argv = [x for x in argv if x != "--check-repro"]
    cfgp = argv[argv.index("--cfg") + 1] if "--cfg" in argv else str(ROOT / "config/score/score_v1.yaml")
    R = Path(yaml.safe_load(Path(cfgp).read_text())["run_root"])
    rel = Path(argv[argv.index("--out") + 1]) if "--out" in argv else R / "score" / "release"
    proot = argv[argv.index("--pairs-root") + 1] if "--pairs-root" in argv else (__import__("os").environ.get("PME_HOME", __import__("os").path.expanduser("~/perseus_me")) + "/pairs")
    CR1, RP1 = main(argv)
    if rep_chk:
        CR2, RP2 = main(argv + ["--out", str(R / "score" / "restricted" / "repro_check")])
        same = CR1.equals(CR2) and RP1.equals(RP2)
        accp = rel / "acceptance.json"; acc = json.loads(accp.read_text())
        acc["c_bootstrap_reproducible"] = dict(passed=bool(same), compared="composite_rank and rank_probabilities of two full runs, same seed")
        acc["d_leak_scan"] = leak_scan(rel, R, proot)
        accp.write_text(json.dumps(acc, indent=1, default=float))
    acc = json.loads((rel / "acceptance.json").read_text())
    print(json.dumps({k: acc.get(k) for k in ("a_reproduction", "b_area_sum", "b_fia_grm_vs_targets", "b_fia_2004_stock", "c_bootstrap_reproducible",
                                              "d_leak_scan", "floors", "suppressed_domains", "c1_scales", "strata_count_mismatch",
                                              "c3_chains_without_visit1_group", "wall_s")}, indent=1, default=float)[:8000])
    pd.set_option("display.width", 250)
    print(CR1[CR1.variant == "primary"].drop(columns=["variant"]).to_string(float_format=lambda v: f"{v:.4g}"))
    print(RP1.to_string(float_format=lambda v: f"{v:.3f}"))
