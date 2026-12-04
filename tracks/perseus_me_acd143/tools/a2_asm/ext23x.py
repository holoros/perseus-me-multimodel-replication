"""PERSEUS-ME MPI v2.3 (track K3): v2.2 hook (tools/mpi22/ext22.py, K-R1) extended for v2.3 (docs/PERSEUS_ME_MPI23_PREREG.md):
variant rows cem_v3 and the FVS establishment arms, fia_curves P5 (track A level rule), ensemble E5_recal with the
cross-fitted recalibrated members (track C override inputs), recalibrated members in C3. Every v2.2 key is produced as
before. Loaded by tools/score/score.py --mpi23-ext CONFIG_JSON (cfg as the v2.2 hook plus a "v23" block).
Original v2.2 docstring follows.
PERSEUS-ME MPI v2.2 (track K): hook of the T4 scorer (tools/score/score.py --mpi22-ext CONFIG_JSON).

Called once inside score.main after the track G and track J hooks (docs/PERSEUS_ME_MPI22_PREREG.md). On the existing draw
streams (bd1, Mp, bdc, phi; no new random numbers, no existing entry changed) it adds:
  * C2 of every engine row on the common pair set P* (variant a1b_common, K2) and landis C2 on its own pairs (a1b);
  * landis C3 (track I values); cbm and fia_curves C3 recomputed here from the track J values (checked against track J);
  * the pre-registered ensembles E5_all, E2_fvs, E3_fvs_osm, E4_no_osm, E9_all, E8_no_fia, E9_all_median and the E5_all
    track G P5 rule row (E5_all_p5tot), for C1, C2 (a1b_common), C3, C4bfm.
Writes aggregates only (<out>.npz, _ratios.csv, _coverage.csv, _checks.json) and, to the mode 700 restricted folder, the per
pair and per chain member values of E9_all for the second code path (cfg restricted_out).
"""
import json, sys
from pathlib import Path
import numpy as np
import pandas as pd

QS = ("gross_growth", "mortality", "net_growth")
ORIG = {"osm": ("osm", "segmented"), "fvsd": ("fvs", "default"), "fvsm": ("fvs", "fvsmodern_bayes"), "fvss": ("fvs", "study_recal"),
        "fvsa": ("fvs", "acd_default"), "acd": ("acd141", "acd_v141"), "cem": ("cem", "engine_seeded_v2"), "landis": ("landis", "registered_tables"),
        "cbmg": ("cbm_gated", "FVS_FIAW_NEW"), "cbma": ("cbm_af", "papa2023"), "fia": ("fia_curves", "hybrid_fits")}
NEWR = {"fvs_gc": ("fvs", "default_growcal"), "osm_mc": ("osm", "segmented_mortcal"), "acd_mc": ("acd141", "acd_v141_mortcal"),
        "acd_site": ("acd141", "acd_v141site")}
FOL = {"landis", "cbmg", "cbma"}          # model AG includes foliage: x (1 - phi_state) per draw (C1 rule)
STATEWIDE = {"landis", "cbmg", "cbma", "fia"}
E5 = ["osm", "fvsd", "fvsa", "cem", "acd"]
ENS = {"E5_all": E5, "E2_fvs": ["fvsd", "fvsa"], "E3_fvs_osm": ["osm", "fvsd", "fvsa"], "E4_no_osm": ["fvsd", "fvsa", "cem", "acd"],
       "E5_recal": ["osm_mc", "acd_mc", "fvs_gc", "fvsa", "cem"],
       "E9_all": E5 + ["landis", "cbmg", "cbma", "fia"], "E8_no_fia": E5 + ["landis", "cbmg", "cbma"]}
VAR = {"cemv3": ("cem", "cem_v3"), "fvsd_est": ("fvs", "default_estab"), "fvsa_est": ("fvs", "acd_default_estab"),
       "a143": ("acd143", "acd_v143_A0")}   # v2.3 variant rows; a143 added by the A2/A3 assembly shim
SENS = {"E9_all_median": ("E9_all", "median"), "E5_all_p5tot": ("E5_all", "mean"),
        "E5_all_median": ("E5_all", "median"), "E8_no_fia_median": ("E8_no_fia", "median"),
        "E5_recal_median": ("E5_recal", "median")}   # K-R1: medians of E5 and E8
P3MEM = set(E5) | {"osm_mc", "acd_mc", "fvs_gc"}   # v2.3: recalibrated members have scored Bakuzis arms


def ens_rows():
    return [(e, m, "mean") for e, m in ENS.items()] + [(s, ENS[b], h) for s, (b, h) in SENS.items()]


def comb(xs, how):
    X = np.stack([np.asarray(x, float) for x in xs], 0)
    return X.mean(0) if how == "mean" else np.median(X, 0)


def extend(cfg_path, L):
    cfg = json.loads(Path(cfg_path).read_text())
    import score as S
    sys.path.insert(0, str(S.ROOT / "tools/hindcast_all")); import aggregate_all as AA
    sys.path.insert(0, str(S.ROOT / "tools/mpi2")); import mpi2 as M2
    R, a, B, K = L["R"], L["a"], L["B"], L["K"]
    bd1, dom, domains, F_pt, F_bt, IF = L["bd1"], L["dom"], L["domains"], L["F_pt"], L["F_bt"], L["IF"]
    ln, wmean, c1src, gv, LB2TG = L["ln"], L["wmean"], L["c1src"], L["gv"], S.LB2TG
    phi, phi_bt = L["phi"], L["phi_bt"]; c_pt = 1.0 - phi[K]; c_bt = 1.0 - phi_bt[:, K]
    rng = np.random.default_rng(int(cfg["shuffle_seed"])) if cfg.get("shuffle_seed") is not None else None
    shuf = (lambda df: df.iloc[rng.permutation(len(df))]) if rng is not None else (lambda df: df)
    out = Path(cfg["out"]); out.parent.mkdir(parents=True, exist_ok=True)
    rout = Path(cfg["restricted_out"]); rout.mkdir(parents=True, exist_ok=True)
    Z, RAT, COV, CHK = {}, [], [], []
    ref = np.load(a.dump_draws); refj = np.load(cfg["track_j_npz"])
    xc = json.loads(Path(a.mpi2_ext).read_text())

    def put(eng, arm, comp, var, s_pt, s_bt, by_dom=True):
        k = f"S|{eng}|{arm}|{comp}|{var}"
        Z[k + "|pt"] = np.array([s_pt]); Z[k + "|bt"] = np.asarray(s_bt, float); Z[k + "|by_domain"] = np.array([bool(by_dom)])

    def S_dom(pts, bts):
        return float(wmean(np.asarray(pts)[None], True)[0]), np.asarray(wmean(np.asarray(bts), True), float)

    def S_sw(pts, bts):
        return float(np.nanmean(pts)), np.nanmean(np.stack(bts, 1), 1)

    def rr(eng, arm, comp, var, q, e_pt, e_bt, units, doms, note=""):
        for j, d in enumerate(doms):
            ok = np.isfinite(e_bt[:, j]); lo, hi = np.exp(np.percentile(e_bt[ok, j], [2.5, 97.5])) if ok.any() else (np.nan, np.nan)
            RAT.append(dict(engine=eng, arm=arm, component=comp, variant=var, quantity=q, domain=d, ratio=float(np.exp(e_pt[j])) if np.isfinite(e_pt[j]) else np.nan,
                            ratio_lo95=lo, ratio_hi95=hi, units=int(units[j]) if units is not None else -1, note=note))

    def chk(name, eng, arm, comp, var, s_pt, s_bt, src):
        k = f"S|{eng}|{arm}|{comp}|{var}"; Zr = ref if k + "|pt" in ref.files else refj
        CHK.append(dict(check=name, engine=eng, arm=arm, component=comp, variant=var, source=src, present=k + "|pt" in Zr.files,
                        abs_diff_pt=float(abs(s_pt - Zr[k + "|pt"][0])) if k + "|pt" in Zr.files else np.nan,
                        max_abs_diff_bt=float(np.nanmax(np.abs(s_bt - Zr[k + "|bt"]))) if k + "|pt" in Zr.files else np.nan))
    DOMS = domains + ["statewide"]

    # ================================================================================= C1 member totals (point, draws) by unit
    gvs = gv[gv.gate_type == "totals"]; f4 = pd.read_csv(xc["f4_cbm_af_verdicts"])
    T1 = {}
    for k, ea in {**ORIG, **NEWR}.items():
        if k in NEWR:
            continue
        if k in STATEWIDE:
            src = f4 if k == "cbma" else gvs[(gvs.engine == ea[0]) & (gvs.arm == ea[1])]
            T1[k] = {}
            for q in QS:
                r = src[src.quantity == q]
                if len(r) and np.isfinite(r.engine_value.iloc[0]):
                    mv = float(r.engine_value.iloc[0]) / LB2TG
                    T1[k][q] = (np.array([mv * (c_pt if k in FOL else 1.0)]), (mv * (c_bt if k in FOL else np.ones(B)))[:, None], False)
        else:
            s = c1src[ea]; T1[k] = {}
            for q in QS:
                Ym = S.dom_matrix(bd1, shuf(s[q].to_frame()).iloc[:, 0], dom, domains); T1[k][q] = (bd1.point(Ym), bd1.boot(Ym), True)
    # v2.3: recalibrated members (before the ensembles; the K-R1 block recomputes the same totals) and variant rows
    MCr = R / "mortcal"; V3 = cfg["v23"]
    newsrc = {"fvs_gc": S.fvs_c1(MCr / "restricted/fvs_gate/fvs_gate_stand_values.parquet")["default_growcal"],
              "osm_mc": S.treelist_c1(MCr / "restricted/stand_results/stand_results__osm__mortcal_osm.parquet", bd1, L["cur"]["ag"]),
              "acd_mc": S.treelist_c1(MCr / "restricted/stand_results/stand_results__acd141__mortcal_acd141.parquet", bd1, L["cur"]["ag"]),
              "cemv3": S.cem_c1(V3["cemv3_plot_gate"]),
              "a143": S.treelist_c1(Path(cfg["a143"]["stand_results"]), bd1, L["cur"]["ag"])}
    fe = S.fvs_c1(Path(V3["estab_gate_stand_values"])); newsrc.update(fvsd_est=fe["default_estab"], fvsa_est=fe["acd_default_estab"])
    for k, s_ in newsrc.items():
        T1[k] = {}
        for q in QS:
            Ym = S.dom_matrix(bd1, shuf(s_[q].to_frame()).iloc[:, 0], dom, domains); T1[k][q] = (bd1.point(Ym), bd1.boot(Ym), True)
    for k, b in (("fvsd_est", "fvsd"), ("fvsa_est", "fvsa")):
        CHK.append(dict(check="v2.3 establishment arm C1 domain totals vs base arm (max rel diff)", engine="fvs", arm=VAR[k][1], component="C1", variant="primary",
                        source="v23_f fvs_gate", present=True, abs_diff_pt=float(max(np.max(np.abs(T1[k][q][0] / T1[b][q][0] - 1)) for q in QS)), max_abs_diff_bt=0.0))
    for k in ("landis", "cbmg", "cbma", "fia", "osm", "cem"):
        ea = ORIG[k]; qs = [q for q in QS if q in T1[k]]
        if T1[k][qs[0]][2]:
            e = {q: (ln(T1[k][q][0], F_pt[q]), ln(T1[k][q][1], F_bt[q])) for q in qs}
            s = S_dom([np.abs(e[q][0][:K]) for q in qs], np.stack([np.abs(e[q][1][:, :K]) for q in qs], 1))
        else:
            e = {q: (ln(T1[k][q][0], F_pt[q][[K]]), ln(T1[k][q][1], F_bt[q][:, [K]])) for q in qs}
            s = S_sw([abs(e[q][0][0]) for q in qs], [np.abs(e[q][1][:, 0]) for q in qs])
        chk("C1 member S by the v2.2 hook vs score.py", ea[0], ea[1], "C1", "seeded" if k == "cbma" else "primary", s[0], s[1], "score.py ERR")

    def c1_ens(mem, how, force_sw=False):
        pts, bts, sw = [], [], False; e_out = {}
        for q in QS:
            mq = [k for k in mem if q in T1[k]]
            if not mq:
                continue
            bydom = all(T1[k][q][2] for k in mq) and not force_sw
            if bydom:
                m_pt = comb([T1[k][q][0] for k in mq], how); m_bt = comb([T1[k][q][1] for k in mq], how)
                e_pt, e_bt = ln(m_pt, F_pt[q]), ln(m_bt, F_bt[q])
            else:
                m_pt = comb([T1[k][q][0][-1:] for k in mq], how); m_bt = comb([T1[k][q][1][:, -1:] for k in mq], how)
                e_pt, e_bt = ln(m_pt, F_pt[q][[K]]), ln(m_bt, F_bt[q][:, [K]]); sw = True
            e_out[q] = (e_pt, e_bt, bydom, mq)
        if sw:   # any statewide quantity: the component is statewide (score.py rule for statewide engines)
            s = S_sw([abs(v[0][-1]) for v in e_out.values()], [np.abs(v[1][:, -1]) for v in e_out.values()]); return s, False, e_out
        return S_dom([np.abs(v[0][:K]) for v in e_out.values()], np.stack([np.abs(v[1][:, :K]) for v in e_out.values()], 1)), True, e_out

    # ================================================================================= C2: member pair values, P*
    GP, PB, Mp, Dm, npairs, base_ids = L["GP"], L["PB"], L["Mp"], L["Dm"], L["npairs"], L["base_ids"]
    A1 = pd.read_parquet(xc["a1_pairs"]); A1["pid"] = A1.pair_id.str.strip()
    ids = pd.Series(base_ids).str.strip(); pos = pd.Series(np.arange(len(ids)), index=ids.values)
    o_a1 = ids.map(dict(zip(A1.pid, A1.obs_gg_a1))).values.astype(float)
    A1["obs_net_a1b"] = np.where(A1.has_grm, A1.grm_net_mgha, A1.obs_net)
    o_nb = ids.map(dict(zip(A1.pid, A1.obs_net_a1b))).values.astype(float)
    OBS = {"gross_growth": o_a1, "mortality": L["obs"]["mortality"], "net_growth": o_nb}

    def pair_model(x):
        T, nf = GP.pair_table(x, PB)
        m = np.full((len(ids), 3), np.nan); j = pos.reindex(T.pair_id.astype(str).str.strip().values).values
        assert not np.isnan(j.astype(float)).any(), "pair outside the holdout set"
        m[j.astype(int)] = T[["fvs_gg", "fvs_mort_r", "fvs_net"]].values.astype(float)
        return {q: m[:, i] for i, q in enumerate(QS)}
    rd = lambda f, arm=None: (lambda x: x[x.arm == arm] if arm else x)(pd.read_csv(f, dtype={"pair_id": str}))  # noqa: E731
    MC = R / "mortcal"; Wm = MC / "plotlevel/work"
    src2 = {k: L["PR"][ORIG[k]][0] for k in ("osm", "fvsd", "fvsm", "fvss", "fvsa", "acd")}
    src2.update(cem=rd(cfg["pairs"]["cem"]), cbmg=rd(cfg["pairs"]["cbmg"], "FVS_FIAW_NEW"), cbma=rd(cfg["pairs"]["cbma"], "papa2023"),
                fia=rd(cfg["pairs"]["fia"], "hybrid_fits"), landis=rd(cfg["pairs"]["landis_nofol"]),
                fvs_gc=rd(Wm / "pairs_fvs/pair_rows.csv", "default_growcal"), osm_mc=rd(Wm / "pairs_mortcal_osm/pair_rows.csv"),
                acd_mc=rd(Wm / "pairs_mortcal_acd141/pair_rows.csv"), acd_site=rd(R / "fixes/c1/pairs_acd141site/pair_rows.csv"))
    for k, v in ((xc.get("v23c_override") or {}).get("pairs") or {}).items():   # MPI v2.3 track C: out-of-fold pair rows
        kk = {v_: k_ for k_, v_ in NEWR.items()}[tuple(k.split("|"))]; src2[kk] = rd(v["path"], v.get("arm"))
    src2.update(cemv3=rd(V3["cemv3_pairs"], "cem_v3"), fvsd_est=rd(V3["estab_pairs_std"], "default_estab"), fvsa_est=rd(V3["estab_pairs_acd"], "acd_default_estab"),
                a143=rd(cfg["a143"]["pairs"], cfg["a143"]["pairs_arm"]))
    MOD, CV2 = {}, {}
    for k, x in src2.items():
        MOD[k] = pair_model(shuf(x)); CV2[k] = np.isfinite(MOD[k]["net_growth"])
        COV.append(dict(component="C2", row=".".join({**ORIG, **NEWR, **VAR}[k]), item="holdout pairs with a model value", n=int(CV2[k].sum()), of=len(ids)))
    QK = lambda k: ("net_growth",) if k == "fia" else QS  # noqa: E731
    Pstar = np.logical_and.reduce([CV2[k] for k in ORIG])
    COV.append(dict(component="C2", row="P* (common pairs of the eleven original arms)", item="pairs", n=int(Pstar.sum()), of=len(ids)))
    for k in NEWR:
        assert (CV2[k] | ~Pstar).all(), f"{k} does not cover P*"

    def dmean(v, cov):
        Dc = Dm * cov[:, None]; nc = Dc.sum(0); vq = np.where(cov, v, 0.0)
        return (vq[:, None] * Dc).sum(0) / nc, (Mp @ (vq[:, None] * Dc)) / (Mp @ Dc), nc

    def scale(k, pt, bt, point_only=False):
        if k not in FOL:
            return pt, bt
        return pt * c_pt, bt * (c_pt if point_only else c_bt[:, None])

    def c2_from_means(mq_pt, mq_bt, cov, q):
        o_pt, o_bt, nc = dmean(OBS[q], cov)
        e_pt, e_bt = ln(mq_pt, o_pt), ln(mq_bt, o_bt)
        e_pt[:K][nc[:K] < S.MIN_UNITS] = np.nan; e_bt[:, :K][:, nc[:K] < S.MIN_UNITS] = np.nan
        return e_pt, e_bt, nc

    def c2_single(k, cov):
        e = {}
        for q in QK(k):
            m_pt, m_bt, _ = dmean(MOD[k][q], cov); m_pt, m_bt = scale(k, m_pt, m_bt); e[q] = c2_from_means(m_pt, m_bt, cov, q)
        return e, S_dom([np.abs(e[q][0][:K]) for q in e], np.stack([np.abs(e[q][1][:, :K]) for q in e], 1))
    for k, ea in VAR.items():
        e, s = c2_single(k, Pstar & CV2[k]); put(ea[0], ea[1], "C2", "a1b_common", *s)
        for q in e:
            rr(ea[0], ea[1], "C2", "a1b_common", q, *e[q][:2], e[q][2], DOMS, "v2.3 variant on P* (pairs it covers)")
        ef, sf = c2_single(k, CV2[k]); put(ea[0], ea[1], "C2", "a1b", *sf)
        for q in ef:
            rr(ea[0], ea[1], "C2", "a1b", q, *ef[q][:2], ef[q][2], DOMS, "v2.3 variant, own pairs")
    for k, b in (("fvsd_est", "fvsd"), ("fvsa_est", "fvsa")):
        CHK.append(dict(check="v2.3 establishment arm pair rates vs base arm (max abs diff)", engine="fvs", arm=VAR[k][1], component="C2", variant="pairs",
                        source="v23_f pairs_w", present=True, abs_diff_pt=float(max(np.nanmax(np.abs(MOD[k][q] - MOD[b][q])) for q in QS)), max_abs_diff_bt=0.0))
    for k, ea in {**ORIG, **NEWR}.items():
        e, s = c2_single(k, Pstar & CV2[k]); put(ea[0], ea[1], "C2", "a1b_common", *s)
        for q in e:
            rr(ea[0], ea[1], "C2", "a1b_common", q, *e[q][:2], e[q][2], DOMS, "P* common pairs; observed gross A1, net A1b, mortality registered")
        ef, sf = c2_single(k, CV2[k])
        if k == "landis":
            put(ea[0], ea[1], "C2", "a1b", *sf)
            for q in ef:
                rr(ea[0], ea[1], "C2", "a1b", q, *ef[q][:2], ef[q][2], DOMS, "own pairs; no foliage rows x (1 - phi_state)")
        else:
            chk("C2 a1b full support by the v2.2 hook vs score.py / track J", ea[0], ea[1], "C2", "a1b", sf[0], sf[1], "score.py ERR or track J npz")

    def c2_ens(mem, how):
        e = {}; cov = Pstar.copy()
        for q in QS:
            mq = [k for k in mem if q in QK(k)]
            if how == "mean":
                ms = [scale(k, *dmean(MOD[k][q], cov)[:2]) for k in mq]
                m_pt = np.mean([x[0] for x in ms], 0); m_bt = np.mean([x[1] for x in ms], 0)
            else:   # per pair median; foliage factor at its point value (sensitivity only)
                v = np.median(np.stack([MOD[k][q] * (c_pt if k in FOL else 1.0) for k in mq], 0), 0)
                m_pt, m_bt, _ = dmean(v, cov)
            e[q] = c2_from_means(m_pt, m_bt, cov, q) + (mq,)
        return e, S_dom([np.abs(e[q][0][:K]) for q in e], np.stack([np.abs(e[q][1][:, :K]) for q in e], 1))

    # ================================================================================= C3 member frames
    H, bdc, gh = L["H"], L["bdc"], L["gh"]
    O, OFF, h1, nvp, Tx, V, Bv = H["O"], H["OFF"], H["h1"], H["nvp"], H["Tx"], H["V"], H["Bv"]; h1s = set(h1)
    sys.path.insert(0, str(S.ROOT / "tools/ensemble")); import ens_ext as G

    def frame_all(Pq, hb):   # copy of tools/mpi2/ext.py extend.frame_all
        Pr = AA.chain_level(Pq, {k: v for k, v in OFF.items() if k[0] in set(Pq.chain_id)}, 30)
        failed = h1s - set(Pq.chain_id)
        M = O.merge(Pr, on=["chain_id", "visit"], how="left", suffixes=("_o", "_p")); M = M[~M.chain_id.isin(failed)].copy()
        M["offset"] = [OFF.get((c, v), np.nan) for c, v in zip(M.chain_id, M.visit)]
        M["bin"] = [H["AH"].bin_of(o, H["bins"]) for o in M.offset]
        sub = M[M.bin == hb]
        keep = [c for c, v in zip(sub.chain_id, sub.visit) if c in set(nvp[nvp >= v].index) & h1s]
        sub = sub[sub.chain_id.isin(set(keep)) & sub.agc_stock_p.notna()]
        x1 = O[O.visit == 1].set_index("chain_id").agc_stock
        return pd.DataFrame(dict(chain_id=sub.chain_id.values, unit=sub.chain_id.map(H["unit"]).astype(str).values, y=sub.agc_stock_p.values,
                                 x=sub.agc_stock_o.values, x1=sub.chain_id.map(x1).values))

    def cem_chain(f):   # copy of tools/mpi2/ext.py extend.cem_chain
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
    VA = R / "hindcast_all/restricted/values"; Hd = R / "hindcast/restricted"
    SRC3 = {"osm": ("tl", VA / "osm__continuous__chain.parquet"), "acd": ("tl", VA / "acd141__acd_v141_csi14__chain.parquet"),
            "cem": ("cem", VA / "cem__engine_seeded_v2.csv"), "fvsd": ("fvs", "default"), "fvsa": ("fvs", "acd_default"),
            "landis": ("tl", Path(cfg["landis_c3"])), "cbmg": ("tl", Path(cfg["chains"]["cbmg"])), "cbma": ("tl", Path(cfg["chains"]["cbma"])),
            "fia": ("tl", Path(cfg["chains"]["fia"]))}
    OVH = (xc.get("v23c_override") or {}).get("h1") or {}   # v2.3: cross-fitted H1 values of the recalibrated members (track C)
    SRC3.update(osm_mc=("tl", Path(OVH["osm|segmented_mortcal"])), acd_mc=("tl", Path(OVH["acd141|acd_v141_mortcal"])),
                fvs_gc=("fvsdir", (Path(OVH["fvs|default_growcal"]), "default_growcal")), cemv3=("cem", Path(V3["cemv3_h1"])),
                fvsd_est=("fvsdir", (Path(V3["estab_h1_dir"]), "default_estab")), fvsa_est=("fvsdir", (Path(V3["estab_h1_dir"]), "acd_default_estab")), a143=("tl", Path(cfg["a143"]["chain"])))
    HB = L["cfg"]["quantities"]["C3"]; FR = {}; cache = {}
    for k, (kind, f) in SRC3.items():
        for hb in HB:
            if kind == "fvs":
                fr, _ = S.h1_frame(H, Hd / "values", "fvs", f, hb)
            elif kind == "fvsdir":
                fr, _ = S.h1_frame(H, f[0], "fvs", f[1], hb)
            else:
                if f not in cache:
                    cache[f] = pd.read_parquet(f) if kind == "tl" else cem_chain(f)
                fr = frame_all(shuf(cache[f]), hb)
            fr["dom"] = fr.chain_id.map(H["v1plt"]).astype(str).map(gh).fillna("other")
            assert fr.chain_id.is_unique
            FR[(k, hb)] = shuf(fr).set_index("chain_id")
            COV.append(dict(component=f"C3 {hb}", row=".".join({**ORIG, **NEWR, **VAR}[k]), item="chains", n=len(fr), of=len(h1s)))

    def totals(fr, col):
        ud = dict(zip(fr.unit, fr.dom)); Y = S.dom_matrix(bdc, fr.groupby("unit")[col].sum(), ud, domains)
        return bdc.point(Y), bdc.boot(Y)

    def c3_member(k, fr, point_only=False):
        yp, yb = totals(fr, "y")
        if k in ("cbmg", "cbma"):   # track J anchored increment x (1 - phi_state)
            p1, b1 = totals(fr, "x1"); c_b = c_pt if point_only else c_bt[:, None]
            yp = p1 + c_pt * (yp - p1); yb = b1 + c_b * (yb - b1)
        return yp, yb

    def c3_e(num_pt, num_bt, fr):
        xp, xb = totals(fr, "x"); nch = np.array([(fr.dom == d).sum() for d in domains] + [len(fr)])
        e_pt, e_bt = ln(num_pt / xp, np.ones(K + 1)), ln(num_bt / xb, np.ones_like(num_bt))
        e_pt[:K][nch[:K] < S.MIN_UNITS] = np.nan; e_bt[:, :K][:, nch[:K] < S.MIN_UNITS] = np.nan
        return e_pt, e_bt, nch
    for k in ("osm_mc", "acd_mc", "fvs_gc", "cemv3", "fvsd_est", "fvsa_est", "a143"):   # v2.3: recalibrated members (check vs score.py ERR) and variants
        ea = {**NEWR, **VAR}[k]; ee = []
        for hb in HB:
            fr = FR[(k, hb)]; e_pt, e_bt, nch = c3_e(*c3_member(k, fr), fr); ee.append((e_pt, e_bt))
            if k in VAR:
                rr(ea[0], ea[1], "C3", "primary", hb, e_pt, e_bt, nch, DOMS, "v2.3 variant H1")
        s = S_dom([np.abs(x[0][:K]) for x in ee], np.stack([np.abs(x[1][:, :K]) for x in ee], 1))
        if k in VAR:
            put(ea[0], ea[1], "C3", "primary", *s)
        else:
            chk("C3 recalibrated member S by the v2.3 hook vs score.py (track C override)", ea[0], ea[1], "C3", "primary", s[0], s[1], "score.py ERR")
    for k in ("landis", "cbmg", "cbma", "fia", "osm", "cem"):
        ea = ORIG[k]; ee = []
        for hb in HB:
            fr = FR[(k, hb)]; e_pt, e_bt, nch = c3_e(*c3_member(k, fr), fr); ee.append((e_pt, e_bt))
            if k == "landis":
                rr(ea[0], ea[1], "C3", "primary", hb, e_pt, e_bt, nch, DOMS, "track I H1 values (tl), primary chain set")
        s = S_dom([np.abs(x[0][:K]) for x in ee], np.stack([np.abs(x[1][:, :K]) for x in ee], 1))
        if k == "landis":
            put(ea[0], ea[1], "C3", "primary", *s)
        else:
            chk("C3 member S by the v2.2 hook vs score.py / track J", ea[0], ea[1], "C3", "primary", s[0], s[1], "score.py ERR or track J npz")

    def c3_ens(mem, how, dump=None):
        ee = {}
        for hb in HB:
            common = sorted(set.intersection(*[set(FR[(k, hb)].index) for k in mem]))
            base = FR[(mem[0], hb)].loc[common]
            for k in mem[1:]:
                o_ = FR[(k, hb)].loc[common]
                assert np.allclose(o_.x.values, base.x.values, rtol=1e-12, atol=0) and (o_.unit.values == base.unit.values).all()
            fr = base[["unit", "x", "x1", "dom"]].copy()
            if how == "mean":
                ms = [c3_member(k, FR[(k, hb)].loc[common].assign(dom=fr.dom.values)) for k in mem]
                num_pt = np.mean([m[0] for m in ms], 0); num_bt = np.mean([m[1] for m in ms], 0)
            else:   # per chain median; foliage factor at its point value (sensitivity only)
                ys = []
                for k in mem:
                    y = FR[(k, hb)].loc[common, "y"].values
                    ys.append(fr.x1.values + c_pt * (y - fr.x1.values) if k in ("cbmg", "cbma") else y)
                fr = fr.assign(y=np.median(np.stack(ys, 0), 0)); num_pt, num_bt = totals(fr, "y")
            ee[hb] = c3_e(num_pt, num_bt, fr) + (len(common),)
            if dump is not None:
                d = fr[["unit", "x", "x1", "dom"]].copy()
                for k in mem:
                    d[f"y_{k}"] = FR[(k, hb)].loc[common, "y"].values
                d.to_parquet(rout / f"c3_{dump}_{hb}.parquet")
        return ee, S_dom([np.abs(ee[hb][0][:K]) for hb in HB], np.stack([np.abs(ee[hb][1][:, :K]) for hb in HB], 1))

    # ================================================================================= C4bfm member indices
    P = R / "rerun/plot_values"
    pv = {"fvsd": P / "fvs_bau_fia_matched_c1/fvs__default__bau_fia_matched.parquet", "fvsa": P / "fvs_bau_fia_matched_c1/fvs__acd_default__bau_fia_matched.parquet",
          "acd": P / "acd141_c1/acd141__acd_v141__bau_fia_matched.parquet", "osm": P / "osm_c1/osm__segmented__bau_fia_matched.parquet",
          "cem": P / "cem/cem__engine_seeded_v2__bau_fia_matched.csv.gz",
          "fvsm": P / "fvs_bau_fia_matched_c1/fvs__fvsmodern_bayes__bau_fia_matched.parquet", "fvss": P / "fvs_bau_fia_matched_c1/fvs__study_recal__bau_fia_matched.parquet"}
    pv.update({k: Path(xc["bfm_plot_values"][f"{ea[0]}|{ea[1]}"]) for k, ea in NEWR.items()})   # K-R1: statewide P5 of the recalibrated rows
    pv.update(fia=Path(V3["fia_bfm_level"]), fvsd_est=Path(V3["estab_bfm"]["default_estab"]), fvsa_est=Path(V3["estab_bfm"]["acd_default_estab"]), a143=Path(cfg["a143"]["bfm"]))   # v2.3
    T4 = {}
    for k, f in pv.items():
        X = pd.read_parquet(f) if str(f).endswith("parquet") else pd.read_csv(f, dtype={"PLT_CN": str})
        X["PLT_CN"] = X.PLT_CN.astype(str); X = shuf(X).set_index("PLT_CN")
        T4[k] = {y: (bd1.point(S.dom_matrix(bd1, X[str(y)], dom, domains)), bd1.boot(S.dom_matrix(bd1, X[str(y)], dom, domains))) for y in (2025, 2050)}
    IX = {k: (T4[k][2050][0] / T4[k][2025][0], T4[k][2050][1] / T4[k][2025][1], True) for k in pv}
    tr = pd.read_csv(R / "rerun/release/trajectory_all.csv")
    for k in ("landis", "cbmg"):
        t = tr[(tr.engine == ORIG[k][0]) & (tr.arm == ORIG[k][1]) & (tr.scenario == "bau_fia_matched")].set_index("year").ag_live_TgC
        i = float(t[2050] / t[2025]); IX[k] = (np.array([i]), np.full((B, 1), i), False)
    af = M2.af_rows(R / "fixes/c2/runA"); i = af["bau_fia_matched"]["ag50"] / af["bau_fia_matched"]["ag25"]; IX["cbma"] = (np.array([i]), np.full((B, 1), i), False)

    def c4_ens(mem, how, totals_rule=False, force_sw=False):
        mk = [k for k in mem if k in IX]; bydom = all(IX[k][2] for k in mk) and not force_sw
        if totals_rule:
            i_pt = comb([T4[k][2050][0] for k in mk], how) / comb([T4[k][2025][0] for k in mk], how)
            i_bt = comb([T4[k][2050][1] for k in mk], how) / comb([T4[k][2025][1] for k in mk], how)
            if not bydom:
                i_pt, i_bt = i_pt[-1:], i_bt[:, -1:]
        elif bydom:
            i_pt = comb([IX[k][0] for k in mk], how); i_bt = comb([IX[k][1] for k in mk], how)
        else:
            i_pt = comb([IX[k][0][-1:] for k in mk], how); i_bt = comb([IX[k][1][:, -1:] for k in mk], how)
        if bydom:
            e_pt, e_bt = ln(i_pt, IF[2050][0]), ln(i_bt, IF[2050][1])
            return e_pt, e_bt, (float(wmean(np.abs(e_pt[:K])[None][None], True)[0]), np.asarray(wmean(np.abs(e_bt[:, :K])[:, None], True), float)), True, mk
        e_pt, e_bt = ln(i_pt, IF[2050][0][[K]]), ln(i_bt, IF[2050][1][:, [K]])
        return e_pt, e_bt, (float(abs(e_pt[0])), np.abs(e_bt[:, 0])), False, mk
    for k in ("landis", "cbmg"):
        e_pt, e_bt, s, _, _ = c4_ens([k], "mean"); chk("C4bfm member S by the v2.2 hook vs t4_hook", *ORIG[k], "C4bfm", "primary", s[0], s[1], "T7 dump")
    for k in pv:
        if k in ("fia", "fvsd_est", "fvsa_est", "a143"):   # v2.3 new P5 rows: by domain key (statewide key in the K-R1 block)
            e_pt, e_bt, s, _, _ = c4_ens([k], "mean"); ea = {**ORIG, **VAR}[k]; put(ea[0], ea[1], "C4bfm", "primary", *s)
            rr(ea[0], ea[1], "C4bfm", "primary", "index 2050/2025 vs FIA trend", e_pt, e_bt, None, DOMS, "v2.3 by domain")
            continue
        e_pt, e_bt, s, _, _ = c4_ens([k], "mean"); chk("C4bfm member S by the v2.2 hook vs t4_hook", *{**ORIG, **NEWR}[k], "C4bfm", "primary", s[0], s[1], "T7 dump")

    # ================================================================================= ensembles
    for name, mem, how in ens_rows():
        base = SENS[name][0] if name in SENS else name
        s1, bd_, e1 = c1_ens(mem, how); put("ensemble", name, "C1", "primary", *s1, by_dom=bd_)
        for q, (e_pt, e_bt, bydom, mq) in e1.items():
            rr("ensemble", name, "C1", "primary", q, e_pt, e_bt, None, DOMS if bydom else ["statewide"], "members " + ",".join(mq))
        e2, s2 = c2_ens(mem, how); put("ensemble", name, "C2", "a1b_common", *s2)
        for q, (e_pt, e_bt, nc, mq) in e2.items():
            rr("ensemble", name, "C2", "a1b_common", q, e_pt, e_bt, nc, DOMS, "P*; members " + ",".join(mq))
        m3 = [k for k in mem if k in SRC3]
        e3, s3 = c3_ens(m3, how, dump=name if (name in ("E9_all", "E5_recal") and rng is None) else None); put("ensemble", name, "C3", "primary", *s3)
        for hb, (e_pt, e_bt, nch, n) in e3.items():
            rr("ensemble", name, "C3", "primary", hb, e_pt, e_bt, nch, DOMS, "intersection chains; members " + ",".join(m3))
            COV.append(dict(component=f"C3 {hb}", row=f"ensemble.{name}", item="chains in every member (intersection)", n=n,
                            of=int(max(len(FR[(k, hb)]) for k in m3))))
        e_pt, e_bt, s4, bd4, mk = c4_ens(mem, how, totals_rule=(name == "E5_all_p5tot")); put("ensemble", name, "C4bfm", "primary", *s4, by_dom=bd4)
        rr("ensemble", name, "C4bfm", "primary", "index 2050/2025 vs FIA trend", e_pt, e_bt, None, DOMS if bd4 else ["statewide"],
           ("mean of member totals (track G rule)" if name == "E5_all_p5tot" else "mean of member indices") + "; members " + ",".join(mk))
        COV.append(dict(component="C1", row=f"ensemble.{name}", item="unit", n=K + 1 if bd_ else 1, of=K + 1))
        COV.append(dict(component="C2", row=f"ensemble.{name}", item="pairs (P*)", n=int(Pstar.sum()), of=len(ids)))
        COV.append(dict(component="C4bfm", row=f"ensemble.{name}", item="unit", n=K + 1 if bd4 else 1, of=K + 1))
    # ================================================================================= K-R1 common basis: C1 and P5 statewide for every row
    MCr = R / "mortcal"
    newsrc = {"fvs_gc": S.fvs_c1(MCr / "restricted/fvs_gate/fvs_gate_stand_values.parquet")["default_growcal"],
              "osm_mc": S.treelist_c1(MCr / "restricted/stand_results/stand_results__osm__mortcal_osm.parquet", bd1, L["cur"]["ag"]),
              "acd_mc": S.treelist_c1(MCr / "restricted/stand_results/stand_results__acd141__mortcal_acd141.parquet", bd1, L["cur"]["ag"]),
              "acd_site": S.treelist_c1(Path(xc["f3_stand_results"]), bd1, L["cur"]["ag"]),
              "a143": S.treelist_c1(Path(cfg["a143"]["stand_results"]), bd1, L["cur"]["ag"])}
    for k, s_ in newsrc.items():
        T1[k] = {}
        for q in QS:
            Ym = S.dom_matrix(bd1, shuf(s_[q].to_frame()).iloc[:, 0], dom, domains); T1[k][q] = (bd1.point(Ym), bd1.boot(Ym), True)
    oc = (xc.get("v23c_override") or {}).get("osm_continuous_c1")
    if oc:   # MPI v2.3 track C item 5: OSM continuous statewide C1 from gate_t2 verdicts (statewide engine rule), segmented as check
        g2 = pd.read_csv(oc)
        for kk, arm_ in (("osm_cont", "continuous"), ("osm_seg_sw", "segmented")):
            T1[kk] = {}
            for q in QS:
                r = g2[(g2.engine == "osm") & (g2.arm == arm_) & (g2.quantity == q)]
                if len(r) and np.isfinite(r.engine_value.iloc[0]):
                    mv = float(r.engine_value.iloc[0]) / LB2TG; T1[kk][q] = (np.array([mv]), (mv * np.ones(B))[:, None], False)
        s1, _, e1 = c1_ens(["osm_cont"], "mean", force_sw=True); put("osm", "continuous", "C1", "primary_sw", *s1, by_dom=False)
        for q, (e_pt, e_bt, _, _) in e1.items():
            rr("osm", "continuous", "C1", "statewide_basis", q, e_pt, e_bt, None, ["statewide"], "v23 track C: OSM continuous gate_t2 totals, statewide rule")
        s1, _, e1 = c1_ens(["osm_seg_sw"], "mean", force_sw=True)
        for q, (e_pt, e_bt, _, _) in e1.items():
            rr("osm", "segmented_gate_totals_check", "C1", "statewide_basis", q, e_pt, e_bt, None, ["statewide"], "v23 track C check: segmented gate_t2 totals, statewide rule")
    C1VAR = {"cbma": "seeded", "acd_site": "f3"}
    for k, ea in {**ORIG, **NEWR, **VAR}.items():
        if k in VAR:   # v2.3 variants: registered by domain C1 key as well
            s1v, bdv, _ = c1_ens([k], "mean"); put(ea[0], ea[1], "C1", "primary", *s1v, by_dom=bdv)
        s1, bd_, e1 = c1_ens([k], "mean", force_sw=True); put(ea[0], ea[1], "C1", C1VAR.get(k, "primary") + "_sw", *s1, by_dom=False)
        for q, (e_pt, e_bt, _, _) in e1.items():
            rr(ea[0], ea[1], "C1", "statewide_basis", q, e_pt, e_bt, None, ["statewide"], "K-R1 common basis")
        if k in STATEWIDE:
            chk("K-R1 statewide basis equals registered C1 for a statewide engine", ea[0], ea[1], "C1", C1VAR.get(k, "primary"), s1[0], s1[1], "score.py ERR")
        if k in IX:
            e_pt, e_bt, s4, _, _ = c4_ens([k], "mean", force_sw=True); put(ea[0], ea[1], "C4bfm", "primary_sw", *s4, by_dom=False)
            rr(ea[0], ea[1], "C4bfm", "statewide_basis", "index 2050/2025 vs FIA trend", e_pt, e_bt, None, ["statewide"], "K-R1 common basis")
            if k in ("landis", "cbmg"):
                chk("K-R1 statewide basis equals registered C4bfm for a statewide engine", ea[0], ea[1], "C4bfm", "primary", s4[0], s4[1], "T7 dump")
    for name, mem, how in ens_rows():
        s1, _, e1 = c1_ens(mem, how, force_sw=True); put("ensemble", name, "C1", "primary_sw", *s1, by_dom=False)
        for q, (e_pt, e_bt, _, mq) in e1.items():
            rr("ensemble", name, "C1", "statewide_basis", q, e_pt, e_bt, None, ["statewide"], "K-R1 common basis; members " + ",".join(mq))
        e_pt, e_bt, s4, _, mk = c4_ens(mem, how, totals_rule=(name == "E5_all_p5tot"), force_sw=True); put("ensemble", name, "C4bfm", "primary_sw", *s4, by_dom=False)
        rr("ensemble", name, "C4bfm", "statewide_basis", "index 2050/2025 vs FIA trend", e_pt, e_bt, None, ["statewide"], "K-R1 common basis; members " + ",".join(mk))
    if rng is None:   # second code path inputs (mode 700): E9_all member pair values on P* and pair domains
        d = pd.DataFrame({"pair_id": ids.values, "in_Pstar": Pstar, "domain": [None] * len(ids)})
        for k in ENS["E9_all"] + ["osm_mc", "acd_mc", "fvs_gc"]:   # v2.3: E5_recal members too
            for q in QK(k):
                d[f"{k}_{q}"] = MOD[k][q]
        d.to_parquet(rout / "c2_E9_all_members.parquet")
    np.savez(out.with_suffix(".npz"), **Z)
    pd.DataFrame(RAT).to_csv(str(out) + "_ratios.csv", index=False, float_format="%.6g")
    pd.DataFrame(COV).to_csv(str(out) + "_coverage.csv", index=False)
    Path(str(out) + "_checks.json").write_text(json.dumps(dict(member_repro=CHK, phi_state=float(phi[K]),
        max_abs_diff=float(np.nanmax([max(c["abs_diff_pt"], c["max_abs_diff_bt"]) for c in CHK])), all_present=all(c["present"] for c in CHK),
        shuffle_seed=cfg.get("shuffle_seed")), indent=1, default=float))
