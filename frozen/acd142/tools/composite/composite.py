#!/usr/bin/env python3
# lineage: source tools/composite/composite.py, original md5 766872923e81531185e08ecd6886a266
# path roots, site names and scheduler ids replaced by PME_* variables or placeholders by reproduce/lineage/rewrite_frozen.py; logic otherwise unchanged; see reproduce/lineage/frozen_rewrite.tsv
"""PERSEUS-ME composite T7: Model Performance Index (docs/PERSEUS_ME_COMPOSITE_PLAN.md).

Five pillars on 0 to 100 points (P1 accuracy, P2 hindcast, P3 biological realism, P4 harvest sensitivity, P5 projection
plausibility), weighted mean over evaluated pillars, coverage tiers, letter grades, T4 bootstrap propagated to the MPI,
ranking sensitivity. Runs the T4 scorer (unchanged, same seed) with the --dump-draws hook into $R/composite/work, twice,
and checks that the two pipelines agree. Writes aggregates only to $R/composite/release.
"""
import json, os, shutil, sys, time, filecmp
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "tools/score")); sys.path.insert(0, str(ROOT / "tools/composite"))
R = Path((__import__("os").environ.get("PME_HOME", __import__("os").path.expanduser("~/perseus_me")) + "/me_state"))
W = dict(P1=30.0, P2=20.0, P3=20.0, P4=15.0, P5=15.0)
PILLARS = tuple(W)
PNAME = dict(P1="Accuracy", P2="Hindcast", P3="Biological realism", P4="Harvest sensitivity", P5="Projection plausibility")
ENG = [("fvs", "default"), ("fvs", "fvsmodern_bayes"), ("fvs", "study_recal"), ("fvs", "acd_default"), ("acd141", "acd_v141"),
       ("osm", "segmented"), ("cem", "engine_seeded_v2"), ("cbm_gated", "FVS_FIAW_NEW"), ("cbm_af", "papa2023"),
       ("landis", "registered_tables"), ("fia_curves", "hybrid_fits")]
INSAMPLE = {("fvs", "fvsmodern_bayes"), ("fvs", "study_recal")}
BK_ARM = {("fvs", "default"): ("fvs", "default"), ("fvs", "fvsmodern_bayes"): ("fvs", "fvsmodern_bayes"),
          ("fvs", "study_recal"): ("fvs", "study_recal"), ("fvs", "acd_default"): ("fvs", "acd_default"),
          ("acd141", "acd_v141"): ("acd141", "acd_v141_csi14"), ("osm", "segmented"): ("osm", "continuous"),
          ("cem", "engine_seeded_v2"): ("cem", "no_harvest_baseline"), ("cbm_gated", "FVS_FIAW_NEW"): ("cbm_gated", "yield_curves"),
          ("cbm_af", "papa2023"): ("cbm_af", "yield_curves"), ("landis", "registered_tables"): ("landis", "no_harvest"),
          ("fia_curves", "hybrid_fits"): ("fia_curves", "hybrid_fits")}
SCEN = ("no_harvest", "conservation", "bau_fia_matched", "intensive", "biomass")
TIER_COV = 0.65; P3_MIN_COV = 0.5; ERR_ZERO = 0.50
SRC = dict(C1="score/release/component_scores.csv (C1); draws from tools/score/score.py --dump-draws",
           C2="score/release/component_scores.csv (C2); draws from tools/score/score.py --dump-draws",
           C3="score/release/component_scores.csv (C3); draws from tools/score/score.py --dump-draws",
           C4="score/release/component_scores.csv (C4, frozen bau)",
           C4bfm="rerun/plot_values (restricted per plot) or rerun/release/trajectory_all.csv; FIA trend from T4",
           P3="bakuzis/release/bakuzis_scores.csv", P4="rerun/release/harvest_response.csv")


def pts(S):
    """mean |ln ratio| -> points: typical error exp(S) - 1; 0 error 100 points, ERR_ZERO or more 0 points"""
    return 100.0 * np.maximum(0.0, 1.0 - (np.exp(np.asarray(S, float)) - 1.0) / ERR_ZERO)


def grade(m):
    return "" if not np.isfinite(m) else "A" if m >= 85 else "B" if m >= 70 else "C" if m >= 55 else "D" if m >= 40 else "F"


def avg_rank(x):
    return pd.Series(x).rank(method="average").values


def spearman(x, y):
    rx, ry = avg_rank(x), avg_rank(y)
    if np.std(rx) == 0 or np.std(ry) == 0:
        return np.nan
    return float(round(np.corrcoef(rx, ry)[0, 1], 12))


def kendall_tau_b(x, y):
    x = np.asarray(x, float); y = np.asarray(y, float); ok = np.isfinite(x) & np.isfinite(y); x, y = x[ok], y[ok]
    n = len(x); c = d = tx = ty = 0
    for i in range(n):
        for j in range(i + 1, n):
            a = np.sign(x[i] - x[j]); b = np.sign(y[i] - y[j])
            if a == 0 and b == 0:
                continue
            if a == 0:
                tx += 1
            elif b == 0:
                ty += 1
            elif a == b:
                c += 1
            else:
                d += 1
    den = np.sqrt((c + d + tx) * (c + d + ty))
    return float((c - d) / den) if den > 0 else np.nan


# ---------------------------------------------------------------------------------------------------- inputs
def load_draws(npz):
    Z = np.load(npz); D = {}; E = {}
    for k in Z.files:
        p = k.split("|")
        if p[0] == "S" and p[-1] == "pt":
            key = tuple(p[1:5]); D[key] = (float(Z[k][0]), Z["|".join(p[:5]) + "|bt"], bool(Z["|".join(p[:5]) + "|by_domain"][0]))
        elif p[0] == "E":
            E[(p[1], p[2])] = Z[k]
    return D, E, Z


def bakuzis():
    b = pd.read_csv(R / "bakuzis/release/bakuzis_scores.csv")
    b["total"] = b.groups_evaluated + b.groups_not_evaluated; b["passed"] = b.groups_evaluated - b.groups_flagged
    out = {}
    for (e, a), g in b.groupby(["engine", "arm"]):
        for r5 in (False, True):
            h = g if r5 else g[~g.relation.str.startswith("R5")]
            ev = h.groups_evaluated.sum()
            out[(e, a, r5)] = dict(realism=h.passed.sum() / ev if ev else np.nan, coverage=ev / h.total.sum(), evaluated=int(ev),
                                   passed=int(h.passed.sum()), total=int(h.total.sum()))
    return out


def harvest():
    h = pd.read_csv(R / "rerun/release/harvest_response.csv"); out = {}
    for (e, a), g in h.groupby(["engine", "arm"]):
        g = g.set_index("scenario").reindex(list(SCEN))
        for y in (2050, 2075):
            rem = g[f"cum_removals_{y}_TgC"].values; ag = g[f"ag_live_{y}_TgC"].values; ok = np.isfinite(rem) & np.isfinite(ag)
            rho = spearman(rem[ok], ag[ok]) if ok.sum() >= 4 else np.nan
            out[(e, a, y)] = dict(rho=rho, n=int(ok.sum()),
                                  dc_bfm=float(g.loc["bau_fia_matched", f"c_change_per_removed_{y}"]) if "bau_fia_matched" in g.index else np.nan)
    return out


# ---------------------------------------------------------------------------------------------------- scoring
def score_all(D, E, BK, HV, B, opt=None):
    """one row per engine arm: pillar points (point and draws), coverage, MPI. opt keys: weights, drop, r5, insample, p4_year,
    p5_frozen, acd_sicond, nofol"""
    o = dict(weights=W, drop=None, r5=False, insample=False, p4_year=2075, p5_frozen=False, acd_sicond=False, nofol=False)
    o.update(opt or {}); w = o["weights"]
    rows, det = [], []
    for ea in ENG:
        eng, arm = ea; P = {}; note = []
        # P1
        c1 = D.get((eng, arm, "C1", "no_foliage_correction")) if o["nofol"] else None
        c1 = c1 or D[(eng, arm, "C1", "primary")]
        c2 = D.get((eng, arm, "C2", "primary"))
        use2 = c2 is not None and (o["insample"] or ea not in INSAMPLE)
        if use2:
            s_pt = (0.35 * c1[0] + 0.25 * c2[0]) / 0.60; s_bt = (0.35 * c1[1] + 0.25 * c2[1]) / 0.60; comp = "C1+C2"
        else:
            s_pt, s_bt, comp = c1[0], c1[1], "C1"
            if c2 is not None:
                note.append("P1 C2 in sample, excluded")
        P["P1"] = (pts(s_pt), pts(s_bt), s_pt, comp + ("" if c1[2] else " statewide"), SRC["C1"] + ("; " + SRC["C2"] if use2 else ""))
        # P2
        c3 = D.get((eng, arm, "C3", "primary"))
        if c3 is not None and (o["insample"] or ea not in INSAMPLE):
            P["P2"] = (pts(c3[0]), pts(c3[1]), c3[0], "C3 h10,h20", SRC["C3"])
        else:
            P["P2"] = None; note.append("P2 C3 in sample, excluded" if c3 is not None else "P2 no hindcast runner")
        # P3
        bk = BK_ARM[ea]
        if ea == ("acd141", "acd_v141") and o["acd_sicond"]:
            bk = ("acd141", "acd_v141_sicond")
        r = BK.get((bk[0], bk[1], o["r5"]))
        if r and r["coverage"] >= P3_MIN_COV and np.isfinite(r["realism"]):
            v = 100.0 * r["realism"]; P["P3"] = (v, np.full(B, v), r["realism"], f"{bk[1]} cov {r['coverage']:.4f}", SRC["P3"])
        else:
            P["P3"] = None; note.append(f"P3 Bakuzis coverage {r['coverage']:.4f} < {P3_MIN_COV}" if r else "P3 not run")
        # P4
        hv = HV.get((eng, arm, o["p4_year"]))
        if hv and np.isfinite(hv["rho"]):
            v = 100.0 * (1.0 - hv["rho"]) / 2.0; P["P4"] = (v, np.full(B, v), hv["rho"], f"rho {o['p4_year']}, n {hv['n']}", SRC["P4"])
        else:
            P["P4"] = None; note.append("P4 no removals (cannot harvest)")
        # P5
        k = (eng, arm, "C4", "primary") if o["p5_frozen"] else (eng, arm, "C4bfm", "primary")
        c4 = D.get(k)
        if c4 is not None and not (eng == "fia_curves" and not o["p5_frozen"]):
            P["P5"] = (pts(c4[0]), pts(c4[1]), c4[0], ("frozen bau" if o["p5_frozen"] else "bau_fia_matched") + ("" if c4[2] else " statewide"),
                       SRC["C4" if o["p5_frozen"] else "C4bfm"])
        else:
            P["P5"] = None; note.append("P5 no bau_fia_matched (cannot harvest)")
        if o["drop"]:
            P[o["drop"]] = None
        ev = [p for p in PILLARS if P[p] is not None]
        ws = sum(w[p] for p in ev)
        m_pt = sum(w[p] * P[p][0] for p in ev) / ws if ws else np.nan
        m_bt = sum(w[p] * P[p][1] for p in ev) / ws if ws else np.full(B, np.nan)
        cov = ws / sum(w.values())
        row = dict(engine=eng, arm=arm)
        for p in PILLARS:
            if P[p] is None:
                row.update({p: np.nan, f"{p}_lo95": np.nan, f"{p}_hi95": np.nan})
            else:
                lo, hi = np.percentile(P[p][1], [2.5, 97.5]); row.update({p: float(P[p][0]), f"{p}_lo95": lo, f"{p}_hi95": hi})
            det.append(dict(engine=eng, arm=arm, pillar=p, pillar_name=PNAME[p], evaluated=P[p] is not None,
                            input_value=P[p][2] if P[p] else np.nan,
                            input_kind={"P1": "S mean |ln(model/FIA)|", "P2": "S mean |ln(model/FIA)|", "P3": "realism share passed",
                                        "P4": "Spearman rho", "P5": "S mean |ln(index/FIA trend index)|"}[p],
                            typical_error=float(np.exp(P[p][2]) - 1) if P[p] and p in ("P1", "P2", "P5") else np.nan,
                            points=float(P[p][0]) if P[p] else np.nan, points_lo95=row[f"{p}_lo95"], points_hi95=row[f"{p}_hi95"],
                            basis=P[p][3] if P[p] else "", note="; ".join(n for n in note if n.startswith(p)), source=P[p][4] if P[p] else ""))
        lo, hi = (np.percentile(m_bt, [2.5, 97.5]) if ws else (np.nan, np.nan))
        row.update(coverage=cov, MPI=m_pt, MPI_lo95=lo, MPI_hi95=hi, pillars_evaluated=",".join(ev), notes="; ".join(note), _bt=m_bt)
        rows.append(row)
    T = pd.DataFrame(rows)
    T["tier"] = np.where(T.coverage >= TIER_COV - 1e-12, 1, 2)
    T["tier_label"] = np.where(T.tier == 1, "complete", "incomplete")
    T["grade"] = [grade(m) for m in T.MPI]
    T["rank_in_tier"] = np.nan; T["P_rank1"] = np.nan
    for t in (1, 2):
        m = (T.tier == t) & T.MPI.notna()
        T.loc[m, "rank_in_tier"] = T.loc[m, "MPI"].rank(ascending=False, method="min")
        if m.sum():
            Sb = np.stack(T.loc[m, "_bt"].values, 1); win = np.nanargmax(Sb, 1)
            T.loc[m, "P_rank1"] = [(win == i).mean() for i in range(m.sum())]
    T["rank_all"] = T.MPI.rank(ascending=False, method="min")
    return T, pd.DataFrame(det)


def run(tag, rel, work):
    import score
    t0 = time.time()
    t4out = work / f"t4_{tag}"; npz = work / f"draws_{tag}.npz"
    score.main(["--out", str(t4out), "--dump-draws", str(npz)])
    D, E, Z = load_draws(npz); B = len(next(iter(D.values()))[1])
    BK = bakuzis(); HV = harvest()
    H, det = score_all(D, E, BK, HV, B)
    rel.mkdir(parents=True, exist_ok=True)
    cols = ["engine", "arm"] + [c for p in PILLARS for c in (p, f"{p}_lo95", f"{p}_hi95")] + \
        ["coverage", "MPI", "MPI_lo95", "MPI_hi95", "grade", "tier", "tier_label", "rank_in_tier", "P_rank1", "pillars_evaluated", "notes"]
    H.sort_values(["tier", "MPI"], ascending=[True, False])[cols].to_csv(rel / "mpi_scores.csv", index=False, float_format="%.6g")
    # pillar details: headline rows, P3 with R5 and both acd141 arms, P4 (b), P5 by domain
    extra = []
    for (e, a, r5), v in sorted(BK.items()):
        extra.append(dict(engine=e, arm=a, pillar="P3", pillar_name="Biological realism (Bakuzis arm)", evaluated=v["coverage"] >= P3_MIN_COV,
                          input_value=v["realism"], input_kind="realism share passed", points=100 * v["realism"],
                          basis=f"{'R5 included' if r5 else 'R5 excluded (A1)'}; evaluated {v['evaluated']} of {v['total']}, passed {v['passed']}, coverage {v['coverage']:.4f}",
                          source=SRC["P3"]))
    for (e, a, y), v in sorted(HV.items()):
        extra.append(dict(engine=e, arm=a, pillar="P4", pillar_name=f"Harvest sensitivity {y}", evaluated=np.isfinite(v["rho"]),
                          input_value=v["rho"], input_kind="Spearman rho", points=100 * (1 - v["rho"]) / 2 if np.isfinite(v["rho"]) else np.nan,
                          basis=f"P4(b) dC per unit removed, bau_fia_matched vs no_harvest, {y}: {v['dc_bfm']:.4g}; finite and positive "
                                f"{bool(np.isfinite(v['dc_bfm']) and v['dc_bfm'] > 0)}; reported, not scored", source=SRC["P4"]))
    bfm = pd.read_csv(str(npz).replace(".npz", "_bfm_by_domain.csv"))
    for r in bfm.itertuples():
        extra.append(dict(engine=r.engine, arm=r.arm, pillar="P5", pillar_name="Projection plausibility by domain", domain=r.domain_label,
                          evaluated=True, input_value=r.e, input_kind="ln(index/FIA trend index)", points=np.nan,
                          basis=f"bau_fia_matched 2050 index {r.index_model:.5g} (95% {r.index_lo95:.4g} to {r.index_hi95:.4g}); FIA trend index "
                                f"{r.index_fia_trend:.5g}; area weight {r.area_weight:.4g}", source=r.source))
    pd.concat([det.assign(domain="", variant="headline"), pd.DataFrame(extra).assign(variant="detail")], ignore_index=True)\
        .to_csv(rel / "pillar_details.csv", index=False, float_format="%.6g")
    shutil.copy(str(npz).replace(".npz", "_bfm_by_domain.csv"), rel / "p5_bau_fia_matched_index_by_domain.csv")
    # sensitivity
    alts = [("headline", {}), ("equal_weights", dict(weights={p: 1.0 for p in PILLARS}))] + \
           [(f"drop_{p}", dict(drop=p)) for p in PILLARS] + \
           [("P3_R5_included", dict(r5=True)), ("in_sample_included", dict(insample=True)), ("P4_at_2050", dict(p4_year=2050)),
            ("P5_frozen_bau", dict(p5_frozen=True)), ("P3_acd141_sicond", dict(acd_sicond=True)), ("P1_no_foliage_correction", dict(nofol=True))]
    S = []; t1 = H[H.tier == 1].set_index(["engine", "arm"]).index
    Hm = H.set_index(["engine", "arm"]).MPI
    for nm, op in alts:
        A, _ = score_all(D, E, BK, HV, B, op); Am = A.set_index(["engine", "arm"]).MPI
        tau_all = kendall_tau_b(Hm.values, Am.reindex(Hm.index).values)
        tau_t1 = kendall_tau_b(Hm.reindex(t1).values, Am.reindex(t1).values)
        for r in A.itertuples():
            S.append(dict(alternative=nm, engine=r.engine, arm=r.arm, MPI=r.MPI, MPI_lo95=r.MPI_lo95, MPI_hi95=r.MPI_hi95, coverage=r.coverage,
                          tier=r.tier, grade=r.grade, rank_in_tier=r.rank_in_tier, rank_all=r.rank_all, P_rank1=r.P_rank1,
                          kendall_tau_all_vs_headline=tau_all, kendall_tau_tier1_vs_headline=tau_t1))
    pd.DataFrame(S).to_csv(rel / "weight_sensitivity.csv", index=False, float_format="%.6g")
    # nondeterminism
    ND = []
    osr = pd.read_csv(R / "rerun/release/osm_replicates.csv")
    x = osr[(osr.scenario == "bau_fia_matched") & (osr.year.astype(str) == "2050") & (osr.quantity.str.startswith("ag_live"))][["osm_c1", "osm_c1_rep2", "osm_c1_rep3"]].values[0]
    s_osm = float((x.max() - x.min()) / x.mean())
    cr = pd.read_csv(R / "rerun/release/cbm_af_replicates.csv").set_index(pd.read_csv(R / "rerun/release/cbm_af_replicates.csv").columns[0])
    idx = (cr.loc[2050] / cr.loc[2025]).drop("spread_rel"); s_af = float((idx.max() - idx.min()) / idx.mean())
    for (eng, arm), s, src in ((("osm", "segmented"), s_osm, "rerun/release/osm_replicates.csv (ag_live bau_fia_matched 2050, three runs)"),
                               (("cbm_af", "papa2023"), s_af, "rerun/release/cbm_af_replicates.csv (frozen bau index 2050/2025, five runs)")):
        e0 = E[(eng, arm)]; base = H.set_index(["engine", "arm"]).loc[(eng, arm)]
        for sgn in (+1, -1):
            e1 = e0 + np.log(1 + sgn * s)
            S1 = float(np.sum(np.abs(e1) * Z["aw"]) / Z["aw"].sum()) if len(e1) > 1 else float(abs(e1[0]))
            Dm = dict(D); Dm[(eng, arm, "C4bfm", "primary")] = (S1, D[(eng, arm, "C4bfm", "primary")][1], len(e1) > 1)
            A, _ = score_all(Dm, E, BK, HV, B); a = A.set_index(["engine", "arm"]).loc[(eng, arm)]
            ND.append(dict(engine=eng, arm=arm, relative_spread=s, shift=sgn * s, P5_headline=base.P5, P5_shifted=a.P5, MPI_headline=base.MPI,
                           MPI_shifted=a.MPI, MPI_change=a.MPI - base.MPI, rank_in_tier_headline=base.rank_in_tier, rank_in_tier_shifted=a.rank_in_tier,
                           source=src, note="P1 (C1 from one cbm_af gate run) has no replicate; not assessed" if eng == "cbm_af" else ""))
    pd.DataFrame(ND).to_csv(rel / "nondeterminism.csv", index=False, float_format="%.6g")
    # acceptance (a)
    cs = pd.read_csv(R / "score/release/component_scores.csv")
    rep = []
    for r in cs[cs.engine != "null_model"].itertuples():
        k = (r.engine, r.arm, r.component, r.variant)
        if k in D:
            rep.append(dict(key="/".join(k), t4=r.S_c, ours=D[k][0], rel=abs(D[k][0] - r.S_c) / abs(r.S_c) if r.S_c else abs(D[k][0])))
    rep = pd.DataFrame(rep)
    same = {f: filecmp.cmp(t4out / f, R / "score/release" / f, shallow=False)
            for f in ("component_scores.csv", "composite_rank.csv", "rank_probabilities.csv", "scores_by_engine_domain.csv",
                      "projection_index_by_domain.csv", "domain_summary.csv", "reproduction_checks.csv")}
    tr = pd.read_csv(R / "rerun/release/trajectory_all.csv"); tr = tr[(tr.scenario == "bau_fia_matched") & (tr.year == 2050)].set_index(["engine", "arm"])
    sw = bfm[bfm.domain == "statewide"].set_index(["engine", "arm"])
    tr_chk = {f"{e}/{a}": dict(ours=float(sw.loc[(e, a)].index_model), t5=float(tr.loc[(e, a)].index_vs_own_2025),
                               rel=float(abs(sw.loc[(e, a)].index_model / tr.loc[(e, a)].index_vs_own_2025 - 1))) for e, a in sw.index}
    bk_chk = pd.read_csv(R / "bakuzis/release/engine_summary.csv")
    bk_diff = max(abs(BK[(r.engine, r.arm, True)]["realism"] - r.realism_score) for r in bk_chk.itertuples())
    acc = dict(tag=tag, draws=B, wall_s=round(time.time() - t0, 1),
               a_component_reproduction=dict(compared=len(rep), max_rel=float(rep.rel.max()), passed=bool((rep.rel < 1e-5).all())),
               a_t4_release_byte_identical=dict(files=same, passed=all(same.values())),
               b_bfm_statewide_index_vs_t5_trajectory=dict(cells=tr_chk, max_rel=max(v["rel"] for v in tr_chk.values())),
               b_bakuzis_realism_R5_included_vs_engine_summary=dict(max_abs_diff=float(bk_diff), passed=bool(bk_diff < 5e-5)))
    return H, acc


if __name__ == "__main__":
    work = R / "composite/work"; rel = R / "composite/release"
    work.mkdir(parents=True, exist_ok=True); os.chmod(work, 0o700); rel.mkdir(parents=True, exist_ok=True)
    H1, acc = run("a", rel, work)
    H2, acc2 = run("b", work / "rel_b", work)
    za, zb = np.load(work / "draws_a.npz"), np.load(work / "draws_b.npz")
    draws_same = set(za.files) == set(zb.files) and all(np.array_equal(za[k], zb[k], equal_nan=za[k].dtype.kind == "f") for k in za.files)
    files_same = {f: filecmp.cmp(rel / f, work / "rel_b" / f, shallow=False) for f in
                  ("mpi_scores.csv", "pillar_details.csv", "weight_sensitivity.csv", "nondeterminism.csv")}
    acc["c_bootstrap_reproducible"] = dict(draws_identical=bool(draws_same), files_identical=files_same,
                                           passed=bool(draws_same and all(files_same.values())))
    import score
    acc["d_leak_scan"] = score.leak_scan(rel, R, (__import__("os").environ.get("PME_HOME", __import__("os").path.expanduser("~/perseus_me")) + "/pairs"))
    (rel / "acceptance.json").write_text(json.dumps(acc, indent=1, default=float))
    pd.set_option("display.width", 250)
    print(json.dumps({k: v for k, v in acc.items() if k != "b_bfm_statewide_index_vs_t5_trajectory"}, indent=1, default=float)[:4000])
    print(H1.sort_values(["tier", "MPI"], ascending=[True, False]).drop(columns=["_bt"]).to_string(float_format=lambda v: f"{v:.4g}"))
