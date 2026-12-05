"""MPI v2 extension of the T4 scorer (docs/PERSEUS_ME_MPI2_PLAN.md). Called once inside tools/score/score.py main, after C3
and before C4, only when --mpi2-ext CONFIG is given. Adds components to ERR on the existing draw streams (bd1 plot
multiplicities, pair multiplicities Mp, chain unit multiplicities bdc); draws no random numbers and changes no existing entry:
  C1 primary for the new rows (per stand values, T4 arithmetic; acd_v141site statewide from its registered gate run),
  C2 primary (registered observed gross) for the new rows and C2 a1 (amendment A1 observed gross) for every row,
  C3 for osm, acd141 (csi14 primary, sicond variant), cem from track A per chain values and, in sample, for the mortcal rows.
Sets a.mpi2_pv (per plot bau_fia_matched values of new rows, read by tools/composite/t4_hook.py) and a.mpi2_extra (A1 table,
reproduction rows). Aggregates only leave this module.
"""
import json, sys
from pathlib import Path
import numpy as np
import pandas as pd


def extend(cfg_path, L):
    cfg = json.loads(Path(cfg_path).read_text())
    import score as S
    sys.path.insert(0, str(S.ROOT / "tools/hindcast_all")); import aggregate_all as AA
    R, a, B, K = L["R"], L["a"], L["B"], L["K"]
    bd1, cur, dom, domains, F_pt, F_bt, A_pt = L["bd1"], L["cur"], L["dom"], L["domains"], L["F_pt"], L["F_bt"], L["A_pt"]
    ERR, add_rows, ln, QS = L["ERR"], L["add_rows"], L["ln"], L["QS"]
    AC_HA, LB2TG = S.AC_HA, S.LB2TG
    rep, a1tab = [], []
    # ---------------------------------------------------------------- C1, new rows
    MC = R / "mortcal"
    fv = S.fvs_c1(MC / "restricted/fvs_gate/fvs_gate_stand_values.parquet")
    c1 = {("fvs", "default_growcal"): (fv["default_growcal"], "mortcal/restricted/fvs_gate (per stand)"),
          ("osm", "segmented_mortcal"): (S.treelist_c1(MC / "restricted/stand_results/stand_results__osm__mortcal_osm.parquet", bd1, cur["ag"]),
                                         "mortcal/restricted/stand_results (per stand)"),
          ("acd141", "acd_v141_mortcal"): (S.treelist_c1(MC / "restricted/stand_results/stand_results__acd141__mortcal_acd141.parquet", bd1, cur["ag"]),
                                           "mortcal/restricted/stand_results (per stand)")}
    gm = pd.read_csv(MC / "release/gate_mortcal.csv", dtype={"domain": str})
    for (eng, arm), (s, src) in c1.items():
        pt, bt = [], []
        for q in QS:
            Ym = S.dom_matrix(bd1, s[q], dom, domains); m_pt = bd1.point(Ym); m_bt = bd1.boot(Ym)
            e_pt = ln(m_pt, F_pt[q]); e_bt = ln(m_bt, F_bt[q])
            add_rows(eng, arm, "C1", q, m_pt * 0.45359237e-3 / (A_pt / AC_HA), F_pt[q] * 0.45359237e-3 / (A_pt / AC_HA),
                     "Mg dry biomass ha-1 yr-1", e_pt, e_bt, src)
            pt.append(np.abs(e_pt[:K])); bt.append(np.abs(e_bt[:, :K]))
            ref = gm[(gm.scope == "T4_domain") & (gm.engine == eng) & (gm.arm == arm) & (gm.quantity == q) & (gm.domain == "statewide")].ratio
            rep.append(dict(check="C1 new row statewide ratio vs track B gate_mortcal.csv (T4 arithmetic)", engine=eng, arm=arm, quantity=q,
                            ours=float(np.exp(e_pt[K])), reference=float(ref.iloc[0]) if len(ref) else np.nan))
        ERR[(eng, arm, "C1", "primary")] = dict(pt=np.array(pt), bt=np.stack(bt, 1), by_domain=True)
    gvs = pd.read_csv(R / "fixes/c1/acd141site_c1/gate_verdicts.csv")
    pt, bt = [], []
    for q in QS:
        r = gvs[(gvs.quantity == q)].iloc[0]; mv = r.engine_value / LB2TG
        e_pt = np.array([ln(mv, F_pt[q][K])]); e_bt = ln(mv, F_bt[q][:, K]).reshape(-1, 1) * np.ones((B, 1))
        add_rows("acd141", "acd_v141site", "C1", q, np.array([mv * 0.45359237e-3 / (A_pt[K] / AC_HA)]), np.array([F_pt[q][K] * 0.45359237e-3 / (A_pt[K] / AC_HA)]),
                 "Mg dry biomass ha-1 yr-1", e_pt, e_bt, "fixes/c1/acd141site_c1/gate_verdicts.csv", "statewide only: no per stand values", ["statewide"])
        pt.append(np.abs(e_pt)); bt.append(np.abs(e_bt))
        rep.append(dict(check="C1 acd_v141site statewide vs registered gate ratio", engine="acd141", arm="acd_v141site", quantity=q,
                        ours=float(np.exp(e_pt[0])), reference=float(r.ratio)))
    ERR[("acd141", "acd_v141site", "C1", "primary")] = dict(pt=np.array(pt), bt=np.stack(bt, 1), by_domain=False)
    # MPI v2.1 F3 (docs/PERSEUS_ME_MPI21_ADDENDUM.md): acd_v141site per stand gate values, T4 C1 by domain (variant f3; off when absent)
    if cfg.get("f3_stand_results"):
        s3 = S.treelist_c1(Path(cfg["f3_stand_results"]), bd1, cur["ag"]); pt, bt = [], []
        for q in QS:
            Ym = S.dom_matrix(bd1, s3[q], dom, domains); m_pt = bd1.point(Ym); m_bt = bd1.boot(Ym)
            e_pt = ln(m_pt, F_pt[q]); e_bt = ln(m_bt, F_bt[q])
            add_rows("acd141", "acd_v141site", "C1", q, m_pt * 0.45359237e-3 / (A_pt / AC_HA), F_pt[q] * 0.45359237e-3 / (A_pt / AC_HA),
                     "Mg dry biomass ha-1 yr-1", e_pt, e_bt, "mpi21/restricted/stand_results (per stand, MPI v2.1 F3)", variant="f3")
            pt.append(np.abs(e_pt[:K])); bt.append(np.abs(e_bt[:, :K]))
            r = gvs[(gvs.quantity == q)].iloc[0]
            rep.append(dict(check="F3 C1 acd_v141site per stand statewide ratio vs registered acd141site_c1 gate ratio", engine="acd141",
                            arm="acd_v141site", quantity=q, ours=float(np.exp(e_pt[K])), reference=float(r.ratio)))
        ERR[("acd141", "acd_v141site", "C1", "f3")] = dict(pt=np.array(pt), bt=np.stack(bt, 1), by_domain=True)
    # MPI v2.1 F4: seeded cbm_af gate verdicts, the T4 statewide arithmetic with the foliage correction (variants seeded, seeded_nofol)
    if cfg.get("f4_cbm_af_verdicts"):
        gs = pd.read_csv(cfg["f4_cbm_af_verdicts"]); phi, phi_bt = L["phi"], L["phi_bt"]
        for variant in ("seeded", "seeded_nofol"):
            pt, bt = [], []
            for q in QS:
                r = gs[gs.quantity == q].iloc[0]
                if not np.isfinite(r.engine_value):
                    continue
                corr = (1 - phi[K]) if variant == "seeded" else 1.0; corr_bt = (1 - phi_bt[:, K]) if variant == "seeded" else 1.0
                mv = r.engine_value / LB2TG * corr
                e_pt = np.array([ln(mv, F_pt[q][K])]); e_bt = ln(r.engine_value / LB2TG * corr_bt, F_bt[q][:, K]).reshape(-1, 1) * np.ones((B, 1))
                add_rows("cbm_af", "papa2023", "C1", q, np.array([mv * 0.45359237e-3 / (A_pt[K] / AC_HA)]), np.array([F_pt[q][K] * 0.45359237e-3 / (A_pt[K] / AC_HA)]),
                         "Mg dry biomass ha-1 yr-1", e_pt, e_bt, "mpi21/cbm_af/runA (seeded 20261103, MPI v2.1 F4)",
                         "foliage corrected x (1 - phi_state)" if variant == "seeded" else "", ["statewide"], variant)
                pt.append(np.abs(e_pt)); bt.append(np.abs(e_bt))
                if variant == "seeded_nofol":
                    rep.append(dict(check="F4 cbm_af seeded C1 ratio (no foliage correction) vs its gate_score ratio", engine="cbm_af", arm="papa2023",
                                    quantity=q, ours=float(np.exp(e_pt[0])), reference=float(r.ratio)))
            ERR[("cbm_af", "papa2023", "C1", variant)] = dict(pt=np.array(pt), bt=np.stack(bt, 1), by_domain=False)

    # ---------------------------------------------------------------- C2: new rows (registered) and A1 for every row
    GP, PB, Mp, Dm, npairs, base_ids = L["GP"], L["PB"], L["Mp"], L["Dm"], L["npairs"], L["base_ids"]
    O_pt, O_bt = L["O_pt"], L["O_bt"]
    A1 = pd.read_parquet(cfg["a1_pairs"]); A1["pid"] = A1.pair_id.str.strip()
    a1m = dict(zip(A1.pid, A1.obs_gg_a1)); a1src = dict(zip(A1.pid, A1.a1_source))
    ids = pd.Series(base_ids).str.strip()
    o_a1 = ids.map(a1m).values.astype(float)
    assert np.isfinite(o_a1).all(), "A1 value missing for a holdout pair"
    nfb = int((ids.map(a1src) != "grm").sum())
    Oa_pt = (o_a1[:, None] * Dm).sum(0) / npairs; Oa_bt = (Mp @ (o_a1[:, None] * Dm)) / (Mp @ Dm)
    VARS = ("primary", "a1")
    if cfg.get("f1_a1b"):      # MPI v2.1 F1: observed net by GRM (A1b); fallback registered net; variant a1b = A1 gross + A1b net
        VARS = ("primary", "a1", "a1b"); a1btab = []
        A1["obs_net_a1b"] = np.where(A1.has_grm, A1.grm_net_mgha, A1.obs_net)
        o_nb = ids.map(dict(zip(A1.pid, A1.obs_net_a1b))).values.astype(float)
        assert np.isfinite(o_nb).all(), "A1b value missing for a holdout pair"
        On_pt = (o_nb[:, None] * Dm).sum(0) / npairs; On_bt = (Mp @ (o_nb[:, None] * Dm)) / (Mp @ Dm)
    W = MC / "plotlevel/work"
    rd = lambda f, arm=None: (lambda x: x[x.arm == arm] if arm else x)(pd.read_csv(f, dtype={"pair_id": str}))
    PR = dict(L["PR"])
    PR[("fvs", "default_growcal")] = (rd(W / "pairs_fvs/pair_rows.csv", "default_growcal"), "mortcal/plotlevel/work/pairs_fvs")
    PR[("osm", "segmented_mortcal")] = (rd(W / "pairs_mortcal_osm/pair_rows.csv"), "mortcal/plotlevel/work/pairs_mortcal_osm (continuous_mortcal)")
    PR[("acd141", "acd_v141_mortcal")] = (rd(W / "pairs_mortcal_acd141/pair_rows.csv"), "mortcal/plotlevel/work/pairs_mortcal_acd141")
    PR[("acd141", "acd_v141site")] = (rd(R / "fixes/c1/pairs_acd141site/pair_rows.csv"), "fixes/c1/pairs_acd141site")
    OV = cfg.get("v23c_override") or {}               # MPI v2.3 track C: out-of-fold (cross-fitted) inputs of the recalibrated rows
    for k, v in (OV.get("pairs") or {}).items():
        PR[tuple(k.split("|"))] = (rd(v["path"], v.get("arm")), "v23 track C out of fold: " + v["path"].split("/v23_C/")[-1])
    new = {("fvs", "default_growcal"), ("osm", "segmented_mortcal"), ("acd141", "acd_v141_mortcal"), ("acd141", "acd_v141site")}
    pm = pd.read_csv(MC / "release/pairs_mortcal.csv", dtype={"domain": str})
    for ea, (x, src) in PR.items():
        T, nf = GP.pair_table(x, PB); T = T.sort_values("pair_id").reset_index(drop=True)
        assert (T.pair_id.values == base_ids).all(), f"pair set of {ea} differs"
        mod = {q: T[c].values for q, c in zip(QS, ("fvs_gg", "fvs_mort_r", "fvs_net"))}
        for var in VARS:    # v1 arms: primary already in ERR (T4); only its A1 (and A1b) rows are added here
            pt, bt = [], []
            for q in QS:
                o_pt, o_bt = (Oa_pt, Oa_bt) if (var in ("a1", "a1b") and q == "gross_growth") else \
                    ((On_pt, On_bt) if (var == "a1b" and q == "net_growth") else (O_pt[q], O_bt[q]))
                m_pt = (mod[q][:, None] * Dm).sum(0) / npairs; m_bt = (Mp @ (mod[q][:, None] * Dm)) / (Mp @ Dm)
                e_pt = ln(m_pt, o_pt); e_bt = ln(m_bt, o_bt)
                e_pt[:K][npairs[:K] < S.MIN_UNITS] = np.nan; e_bt[:, :K][:, npairs[:K] < S.MIN_UNITS] = np.nan
                if ea in new or var in ("a1", "a1b"):
                    add_rows(ea[0], ea[1], "C2", q, m_pt, o_pt, "Mg dry biomass ha-1 yr-1 (pair mean)", e_pt, e_bt, src,
                             "observed gross by amendment A1 (GRM)" if (var in ("a1", "a1b") and q == "gross_growth") else
                             ("observed net by amendment A1b (GRM)" if (var == "a1b" and q == "net_growth") else ""), variant=var)
                if q == "net_growth" and var in ("primary", "a1b") and "a1b" in VARS:
                    lo, hi = np.exp(np.nanpercentile(e_bt[:, K], [2.5, 97.5]))
                    a1btab.append(dict(engine=ea[0], arm=ea[1], observed="A1b GRM net" if var == "a1b" else "registered pair rule net",
                                       pairs=int(npairs[K]), model_net_mgha=float(m_pt[K]), observed_net_mgha=float(o_pt[K]),
                                       ratio=float(np.exp(e_pt[K])), ratio_lo95=float(lo), ratio_hi95=float(hi), source=src))
                pt.append(np.abs(e_pt[:K])); bt.append(np.abs(e_bt[:, :K]))
                if q == "gross_growth" and var in ("primary", "a1"):   # v2 A1 table only
                    lo, hi = np.exp(np.nanpercentile(e_bt[:, K], [2.5, 97.5]))
                    a1tab.append(dict(engine=ea[0], arm=ea[1], observed="A1 GRM gross" if var == "a1" else "registered pair rule gross",
                                      pairs=int(npairs[K]), pairs_fallback=nfb if var == "a1" else 0, model_gross_mgha=float(m_pt[K]),
                                      observed_gross_mgha=float(o_pt[K]), ratio=float(np.exp(e_pt[K])), ratio_lo95=float(lo), ratio_hi95=float(hi),
                                      source=src))
                if var == "primary" and ea in new and ea != ("acd141", "acd_v141site"):
                    ref = pm[(pm.scope == "T4_domain") & (pm.engine == ea[0]) & (pm.arm == ea[1]) & (pm.quantity == q) & (pm.domain == "statewide") & (pm.role == "new")].ratio
                    rep.append(dict(check="C2 new row statewide ratio vs track B pairs_mortcal.csv", engine=ea[0], arm=ea[1], quantity=q,
                                    ours=float(np.exp(e_pt[K])), reference=float(ref.iloc[0]) if len(ref) else np.nan))
            if ea in new or var in ("a1", "a1b"):
                ERR[(ea[0], ea[1], "C2", var)] = dict(pt=np.array(pt), bt=np.stack(bt, 1), by_domain=True)
            else:   # v1 arm, registered: must equal the T4 entry
                rep.append(dict(check="C2 registered (v1 arm) recomputed vs T4 ERR, max abs diff of |e|", engine=ea[0], arm=ea[1], quantity="all",
                                ours=float(np.nanmax(np.abs(np.array(pt) - ERR[(ea[0], ea[1], "C2", "primary")]["pt"]))), reference=0.0))

    # ---------------------------------------------------------------- C3 hindcast for osm, acd141, cem (track A values)
    H, bdc, gh = L["H"], L["bdc"], L["gh"]
    AH, V, O, OFF, h1, nvp, Tx = H["AH"], H["V"], H["O"], H["OFF"], H["h1"], H["nvp"], H["Tx"]
    Bv = H["Bv"]; h1s = set(h1)

    def cem_chain(f):
        """aggregate_all.main CEM block: missing forest condition rule, cycle 0 from pre, scale to the observed visit 1 stock"""
        t1 = Tx[(Tx.visit == 1) & Tx.live]
        un_b = (t1.DRYBIO_AG * t1.TPA_UNADJ).groupby(t1.chain_id).sum(); un_c = (t1.CARBON_AG.fillna(0) * t1.TPA_UNADJ).groupby(t1.chain_id).sum()
        o1 = O[O.visit == 1].set_index("chain_id")
        C = pd.read_csv(f, dtype={"PLT_CN": str}); p1 = V[V.visit == 1].set_index("PLT_CN").chain_id
        C["chain_id"] = C.PLT_CN.map(p1); C = C[C.chain_id.isin(h1s)]
        st = C[C.cycle == C.cycle.min()].set_index("chain_id")
        cdf = pd.read_parquet(Bv / "conds.parquet"); cdf = cdf[cdf.COND_STATUS_CD == 1]
        nf = cdf.groupby("PLT_CN").size().rename(index=p1).reindex(st.index).fillna(0)
        miss = set(st.index[st.n_cond.values < nf.values])
        C = C[~C.chain_id.isin(miss)]; st = st.drop(index=list(miss))
        g0 = pd.DataFrame({"chain_id": st.index, "offset": 0, "agb_full": st.pre.values, "agc_full": un_c.reindex(st.index).fillna(0.0).values})
        g = pd.DataFrame({"chain_id": C.chain_id, "offset": 5 * C.cycle, "agb_full": C.agb, "agc_full": C.agc})
        P = pd.concat([g0, g]); P["agb_surv"] = np.nan; P["agc_surv"] = np.nan
        kb = (o1.agb_stock / un_b).reindex(P.chain_id).values; kc = (o1.agc_stock / un_c).reindex(P.chain_id).values
        P["agb_full"] = P.agb_full * np.nan_to_num(kb, nan=1.0); P["agc_full"] = P.agc_full * np.nan_to_num(kc, nan=1.0)
        n_cyc = C.groupby("chain_id").cycle.nunique()
        return P[P.chain_id.isin(set(n_cyc[n_cyc == C.cycle.nunique()].index))]

    def frame_all(Pq, hb):
        Pr = AA.chain_level(Pq, {k: v for k, v in OFF.items() if k[0] in set(Pq.chain_id)}, 30)
        failed = h1s - set(Pq.chain_id)
        M = O.merge(Pr, on=["chain_id", "visit"], how="left", suffixes=("_o", "_p")); M = M[~M.chain_id.isin(failed)].copy()
        M["offset"] = [OFF.get((c, v), np.nan) for c, v in zip(M.chain_id, M.visit)]
        M["bin"] = [AH.bin_of(o, H["bins"]) for o in M.offset]
        sub = M[M.bin == hb]
        keep = [c for c, v in zip(sub.chain_id, sub.visit) if c in set(nvp[nvp >= v].index) & h1s]
        sub = sub[sub.chain_id.isin(set(keep)) & sub.agc_stock_p.notna()]
        x1 = O[O.visit == 1].set_index("chain_id").agc_stock
        return pd.DataFrame(dict(chain_id=sub.chain_id.values, unit=sub.chain_id.map(H["unit"]).astype(str).values, y=sub.agc_stock_p.values,
                                 x=sub.agc_stock_o.values, x1=sub.chain_id.map(x1).values))

    VA = R / "hindcast_all/restricted/values"; VM = MC / "restricted/h1_all/values"
    ta = pd.read_csv(R / "hindcast_all/release/h1_by_horizon_all.csv"); tm = pd.read_csv(MC / "plotlevel/work/h1_all_release/h1_by_horizon_all.csv")
    hm = pd.read_csv(MC / "release/hindcast_mortcal.csv")
    C3 = [("osm", "segmented", "primary", ("tl", VA / "osm__continuous__chain.parquet"), ("osm", "continuous", ta), "hindcast_all (track A), osm continuous; in sample unknown"),
          ("acd141", "acd_v141", "primary", ("tl", VA / "acd141__acd_v141_csi14__chain.parquet"), ("acd141", "acd_v141_csi14", ta), "hindcast_all (track A), csi 14 m; in sample unknown_possible_overlap"),
          ("acd141", "acd_v141", "sicond", ("tl", VA / "acd141__acd_v141_sicond__chain.parquet"), ("acd141", "acd_v141_sicond", ta), "hindcast_all (track A), SICOND; variant"),
          ("cem", "engine_seeded_v2", "primary", ("cem", VA / "cem__engine_seeded_v2.csv"), ("cem", "engine_seeded_v2", ta), "hindcast_all (track A); out_of_sample_by_plot"),
          ("osm", "segmented_mortcal", "primary", ("tl", VM / "osm__continuous_mortcal__chain.parquet"), ("osm", "continuous_mortcal", tm), "mortcal H1 (continuous_mortcal); partly in sample"),
          ("acd141", "acd_v141_mortcal", "primary", ("tl", VM / "acd141__acd_v141_csi14_mortcal__chain.parquet"), ("acd141", "acd_v141_csi14_mortcal", tm), "mortcal H1 (csi14_mortcal); partly in sample"),
          ("fvs", "default_growcal", "primary", ("fvs", MC / "restricted/h1_fvs/values"), ("fvs", "default_growcal", hm), "mortcal H1 FVS; partly in sample")]
    for k, v in (OV.get("h1") or {}).items():          # MPI v2.3 track C: out-of-fold H1 values of the recalibrated rows
        C3 = [(e_, a_, var_, ((kind_, Path(v)) if (e_, a_) == tuple(k.split("|")) else (kind_, f_)), t_,
               ("v23 track C out of fold" if (e_, a_) == tuple(k.split("|")) else s_)) for e_, a_, var_, (kind_, f_), t_, s_ in C3]
    if cfg.get("f3_h1_values"):      # MPI v2.1 F3: acd_v141site H1 with the site driver (variant f3; no release table to compare)
        C3.append(("acd141", "acd_v141site", "f3", ("tl", Path(cfg["f3_h1_values"])), ("acd141", "acd_v141site", None),
                   "mpi21 H1 (acd_v141site, plot site and thinning); in sample unknown_possible_overlap"))
    cache = {}
    for eng, arm, var, (kind, f), (re_, ra_, tab), src in C3:
        pt, bt = [], []
        for hb in L["cfg"]["quantities"]["C3"]:
            if kind == "fvs":
                fr, _ = S.h1_frame(H, f, "fvs", "default_growcal", hb)
            else:
                if f not in cache:
                    cache[f] = pd.read_parquet(f) if kind == "tl" else cem_chain(f)
                fr = frame_all(cache[f], hb)
            fr["dom"] = fr.chain_id.map(H["v1plt"]).astype(str).map(gh).fillna("other")
            ud = dict(zip(fr.unit, fr.dom))
            Yy = S.dom_matrix(bdc, fr.groupby("unit").y.sum(), ud, domains); Yx = S.dom_matrix(bdc, fr.groupby("unit").x.sum(), ud, domains)
            nch = np.array([(fr.dom == k).sum() for k in domains] + [len(fr)])
            r_pt = bdc.point(Yy) / bdc.point(Yx); r_bt = bdc.boot(Yy) / bdc.boot(Yx)
            e_pt = ln(r_pt, np.ones_like(r_pt)); e_bt = ln(r_bt, np.ones_like(r_bt))
            e_pt[:K][nch[:K] < S.MIN_UNITS] = np.nan; e_bt[:, :K][:, nch[:K] < S.MIN_UNITS] = np.nan
            add_rows(eng, arm, "C3", hb, bdc.point(Yy) * LB2TG, bdc.point(Yx) * LB2TG, "Tg C (chain set, agc_stock)", e_pt, e_bt, src,
                     f"chains {'/'.join(str(int(n)) for n in nch)}", variant=var)
            pt.append(np.abs(e_pt[:K])); bt.append(np.abs(e_bt[:, :K]))
            if tab is None:
                rep.append(dict(check="C3 statewide ratio, new arm (no release table)", engine=eng, arm=arm, quantity=f"{hb} ({var})",
                                ours=float(r_pt[K]), reference=np.nan, chains=int(nch[K]), reference_chains=-1))
                continue
            t = tab[(tab.engine == re_) & (tab.arm == ra_) & (tab.chain_set == "primary") & (tab.horizon == hb)]
            if "recruits_included" in t and t.recruits_included.notna().any():   # FVS rows of hindcast_mortcal.csv carry no flag (full stand)
                t = t[t.recruits_included.astype(str) == "True"]
            if "role" in t:
                t = t[t.role == "new"]
            rep.append(dict(check="C3 statewide ratio vs hindcast release table", engine=eng, arm=arm, quantity=f"{hb} ({var})",
                            ours=float(r_pt[K]), reference=float(t.ratio.iloc[0]) if len(t) else np.nan, chains=int(nch[K]),
                            reference_chains=int(t.n_chains.iloc[0]) if len(t) else -1))
        ERR[(eng, arm, "C3", var)] = dict(pt=np.array(pt), bt=np.stack(bt, 1), by_domain=True)

    # ---------------------------------------------------------------- per plot bau_fia_matched values of the new rows (t4_hook)
    a.mpi2_pv = {tuple(k.split("|")): Path(v) for k, v in cfg.get("bfm_plot_values", {}).items() if Path(v).exists()}
    a.mpi2_extra = dict(a1=a1tab, repro=rep, a1_pairs_fallback=nfb)
    if "a1b" in VARS:
        a.mpi2_extra["a1b"] = a1btab
    if a.dump_draws:
        Path(str(a.dump_draws).replace(".npz", "_mpi2_extra.json")).write_text(json.dumps(a.mpi2_extra, indent=1, default=float))
