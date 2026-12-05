#!/usr/bin/env python3
"""PERSEUS-ME v2.3 track D scorer: component C5 (observed post-harvest dynamics), docs/PERSEUS_ME_V23_D_PREREG.md section 5.

C2 arithmetic of tools/score/score.py on the treated pairs: per forest type group domain (score.py domains, 2024 area
weights) the ratio of pair means model / observed for gross, mortality, net (gate_pairs.pair_table model rates), e = ln with
the score.py floor, cells under 30 pairs not scored, S = area weighted mean over scored domains of the mean |e| over
quantities; statewide view S = mean over quantities of |e| statewide. Points = 100 max(0, 1 - (exp(S) - 1) / 0.5).
Bootstrap: 1,000 draws, pair multiplicities within domain from default_rng(SeedSequence(20261103).spawn(5)[4]).
Release response (reported): RR = treated mean gross / cell weighted untreated mean gross (cells domain x start AGB class),
untreated = the C2 holdout pairs with registered engine values; untreated multiplicities from the same generator after the
treated draws. Writes OUT_c5_{tag}.npz (S|engine|arm|C5|variant|pt, |bt, |by_domain), _ratios.csv, _points.csv,
_release_response.csv, _coverage.csv, _checks.json. Aggregates only.
usage: score_c5.py CFG_JSON TAG [--shuffle-seed N]
"""
import argparse, json, sys
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
for p in ("tools/score", "workflow/scripts", "engines/fvs"):
    sys.path.insert(0, str(ROOT / p))
import score as S  # noqa: E402
import gate_pairs as GP  # noqa: E402

QS = ("gross_growth", "mortality", "net_growth")
OBSV = {"a1b": ("obs_gg_a1", "obs_mort", "obs_net_a1b"), "pair_rule": ("obs_gg", "obs_mort", "obs_net"),
        "fia_std": ("obs_gg_std", "obs_mort", "obs_net_std")}
CLS = [0, 25, 50, 75, 100, 150, np.inf]


def points(s):
    return 100.0 * np.maximum(0.0, 1.0 - (np.exp(s) - 1.0) / 0.5)


def domains_and_weights(R, cfgp):
    import yaml
    cfg = yaml.safe_load(Path(cfgp).read_text()); E = cfg["evalid"]; inv = Path(R) / "inventory"
    ft = pd.read_csv(cfg["ref_forest_type"]["path"]); ft2grp = dict(zip(ft.VALUE.astype(int), ft.TYPGRPCD.astype(int)))
    cur = S.fia_current(inv, E["current"]); grm = S.fia_grm(inv, E["grm"])
    grp = S.plot_group(cur["CD"], ft2grp)
    nrem = grp[grp.index.isin(grm["remeasured"])].value_counts()
    kept = sorted(int(g) for g, n in nrem.items() if n >= cfg["domains"]["min_remeasured_plots"] and g != 999)
    domains = [str(g) for g in kept] + ["other"]
    dom = grp.map(lambda g: str(g) if g in kept else "other")
    bd1 = S.BD(inv, E["current"], 2, np.random.default_rng(0))
    A_pt = bd1.point(S.dom_matrix(bd1, cur["area"], dom, domains)); K = len(domains)
    return ft2grp, kept, domains, A_pt[:K] / A_pt[:K].sum()


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("cfg"); ap.add_argument("tag"); ap.add_argument("--shuffle-seed", type=int, default=None)
    a = ap.parse_args()
    cfg = json.loads(Path(a.cfg).read_text()); R = Path(cfg["run_root"]); out = Path(cfg["out"]); out.mkdir(parents=True, exist_ok=True)
    B = int(cfg.get("draws", 1000))
    rs = np.random.default_rng(a.shuffle_seed) if a.shuffle_seed is not None else None
    shuf = (lambda d: d.iloc[rs.permutation(len(d))]) if rs is not None else (lambda d: d)
    ft2grp, kept, domains, aw = domains_and_weights(R, cfg["score_cfg"]); K = len(domains)
    dmap = lambda x: (lambda g: str(g) if g in kept else "other")(ft2grp.get(int(x), 999) if pd.notna(x) else 999)
    P = shuf(pd.read_csv(cfg["treated_pairs"], dtype={"pair_id": str, "t1_id": str})).sort_values("pair_id").reset_index(drop=True)
    n = len(P); dd = P.FORTYPCD.map(dmap).values
    Dm = np.column_stack([(dd == k) for k in domains] + [np.ones(n, bool)]).astype(float)
    gen = np.random.default_rng(np.random.SeedSequence(int(cfg["seed"])).spawn(5)[4])
    Mp = np.zeros((B, n), np.int32)
    for k in domains:
        ix = np.where(dd == k)[0]
        if len(ix):
            dr = gen.integers(0, len(ix), (B, len(ix)))
            for b in range(B):
                Mp[b, ix] += np.bincount(dr[b], minlength=len(ix)).astype(np.int32)
    # untreated comparison pool (release response): C2 holdout pairs, A1 observed gross
    import pairs as PG
    PB = PG.prepare(pd.read_csv(cfg["untreated_pairs"], dtype={"pair_id": str, "t1_id": str}))
    PB = shuf(PB[PB.half == "hold"]).sort_values("pair_id").reset_index(drop=True)
    A1 = pd.read_parquet(cfg["a1_pairs"]); a1 = dict(zip(A1.pair_id.str.strip(), A1.obs_gg_a1))
    PB["obs_gg_a1"] = PB.pair_id.str.strip().map(a1).values
    du = PB.FORTYPCD.map(dmap).values; nu = len(PB)
    Mu = np.zeros((B, nu), np.int32)
    for k in domains:
        ix = np.where(du == k)[0]
        if len(ix):
            dr = gen.integers(0, len(ix), (B, len(ix)))
            for b in range(B):
                Mu[b, ix] += np.bincount(dr[b], minlength=len(ix)).astype(np.int32)
    ct = np.array([f"{d}|{c}" for d, c in zip(dd, pd.cut(P.B1_Mgha, CLS, right=False, labels=False))])
    cu = np.array([f"{d}|{c}" for d, c in zip(du, pd.cut(PB.B1_Mgha, CLS, right=False, labels=False))])
    cells = sorted(set(ct) & set(cu)); tin = np.isin(ct, cells)
    Ct = np.column_stack([ct == c for c in cells]).astype(float) * tin[:, None]; Cu = np.column_stack([cu == c for c in cells]).astype(float)

    def rr(yt, yu, Mt=None, Mu_=None):
        """treated mean / cell weighted untreated mean, point (Mt None) or bootstrap (B,)"""
        if Mt is None:
            nt = Ct.sum(0); w = nt / nt.sum(); mu = (yu[:, None] * Cu).sum(0) / Cu.sum(0)
            return float((yt * tin).sum() / tin.sum() / (w * mu).sum())
        nt = Mt @ Ct; w = nt / nt.sum(1, keepdims=True)
        with np.errstate(invalid="ignore", divide="ignore"):
            mu = (Mu_ @ (yu[:, None] * Cu)) / (Mu_ @ Cu)
        mu = np.where(np.isfinite(mu), mu, 0.0); w = np.where((Mu_ @ Cu) > 0, w, 0.0); w = w / w.sum(1, keepdims=True)
        return (Mt @ (yt * tin)) / (Mt @ tin.astype(float)) / (w * mu).sum(1)
    Z, RAT, PTS, COV, RRR = {}, [], [], [], []
    yo = P.obs_gg_a1.values.astype(float); yuo = PB.obs_gg_a1.values.astype(float)
    rr_o_pt = rr(yo, yuo); rr_o_bt = rr(yo, yuo, Mp, Mu)
    RRR.append(dict(row="observed", rr=rr_o_pt, rr_lo95=np.percentile(rr_o_bt, 2.5), rr_hi95=np.percentile(rr_o_bt, 97.5),
                    treated_pairs=int(tin.sum()), treated_pairs_dropped_no_cell=int((~tin).sum()), untreated_pairs=nu, cells=len(cells)))
    # observed means (statewide, unweighted pair means) for magnitude checks
    obs_means = {v: {q: float(P[c].mean()) for q, c in zip(QS, cols)} for v, cols in OBSV.items()}
    obs_means["untreated_holdout_registered"] = {q: float(PB[c].mean()) for q, c in zip(QS, ("obs_gg", "obs_mort", "obs_net"))}
    obs_means["untreated_holdout_a1_gross"] = float(np.nanmean(yuo))
    obs_means["treated_residual_B1_Mgha"] = float(P.B1_Mgha.mean()); obs_means["untreated_holdout_B1_Mgha"] = float(PB.B1_Mgha.mean())

    def ln(m, f):
        with np.errstate(divide="ignore", invalid="ignore"):
            return np.where(f > 0, np.log(np.maximum(m, S.FLOOR * f) / f), np.nan)

    def wmean(x):   # (..., Q, K) -> area weighted over finite domain cells, then mean over quantities
        w = np.broadcast_to(aw, x.shape); v = np.isfinite(x)
        return np.nanmean(np.nansum(np.where(v, x * w, 0), -1) / np.where(v, w, 0).sum(-1), -1)
    for run in cfg["runs"]:
        eng, arm, f = run["engine"], run["arm"], run["rows"]
        x = pd.read_csv(f, dtype={"pair_id": str}); x = x[x.arm == run.get("rows_arm", arm)]
        T, nf = GP.pair_table(shuf(x), P[["pair_id", "B1_Mgha", "obs_gg", "obs_mort", "obs_net", "obs_surv"]])
        pos = pd.Series(np.arange(n), index=P.pair_id.values)
        m = np.full((n, 3), np.nan); j = pos.reindex(T.pair_id.values).values
        assert not np.isnan(j.astype(float)).any()
        m[j.astype(int)] = T[["fvs_gg", "fvs_mort_r", "fvs_net"]].values.astype(float)
        cov = np.isfinite(m[:, 2])
        COV.append(dict(engine=eng, arm=arm, treated_pairs=n, with_model_value=int(cov.sum()), failed_or_missing=int(n - cov.sum())))
        for samp, smask in (("all", np.ones(n, bool)), ("prereg_sample", ~P.t40.astype(bool).values)):
            for var, cols in OBSV.items():
                c = cov & smask; Dc = Dm * c[:, None]; nc = Dc.sum(0); E_pt, E_bt = [], []
                for i, (q, oc) in enumerate(zip(QS, cols)):
                    mq = np.where(c, m[:, i], 0.0); oq = np.where(c, P[oc].values.astype(float), 0.0)
                    m_pt = (mq[:, None] * Dc).sum(0) / nc; o_pt = (oq[:, None] * Dc).sum(0) / nc
                    m_bt = (Mp @ (mq[:, None] * Dc)) / (Mp @ Dc); o_bt = (Mp @ (oq[:, None] * Dc)) / (Mp @ Dc)
                    e_pt = ln(m_pt, o_pt); e_bt = ln(m_bt, o_bt)
                    e_pt[:K][nc[:K] < S.MIN_UNITS] = np.nan; e_bt[:, :K][:, nc[:K] < S.MIN_UNITS] = np.nan
                    E_pt.append(e_pt); E_bt.append(e_bt)
                    for jj, d in enumerate(domains + ["statewide"]):
                        ok = np.isfinite(e_bt[:, jj])
                        lo, hi = np.exp(np.percentile(e_bt[ok, jj], [2.5, 97.5])) if ok.any() else (np.nan, np.nan)
                        RAT.append(dict(engine=eng, arm=arm, sample=samp, observed=var, quantity=q, domain=d, pairs=int(nc[jj]),
                                        model_mean=m_pt[jj], observed_mean=o_pt[jj], ratio=float(np.exp(e_pt[jj])) if np.isfinite(e_pt[jj]) else np.nan,
                                        ratio_lo95=lo, ratio_hi95=hi))
                Ept = np.abs(np.array(E_pt)); Ebt = np.abs(np.stack(E_bt, 1))          # (Q, K+1), (B, Q, K+1)
                for view, s_pt, s_bt in (("by_domain", float(wmean(Ept[None, :, :K])[0]), wmean(Ebt[:, :, :K])),
                                         ("statewide", float(Ept[:, K].mean()), Ebt[:, :, K].mean(1))):
                    vname = var + ("" if view == "by_domain" else "_statewide") + ("" if samp == "all" else "_prereg_sample")
                    k = f"S|{eng}|{arm}|C5|{vname}"
                    Z[k + "|pt"] = np.array([s_pt]); Z[k + "|bt"] = np.asarray(s_bt, float); Z[k + "|by_domain"] = np.array([view == "by_domain"])
                    pb = points(s_bt)
                    PTS.append(dict(engine=eng, arm=arm, variant=vname, view=view, sample=samp, observed=var, S=s_pt,
                                    S_lo95=np.percentile(s_bt, 2.5), S_hi95=np.percentile(s_bt, 97.5), points=float(points(s_pt)),
                                    points_lo95=np.percentile(pb, 2.5), points_hi95=np.percentile(pb, 97.5),
                                    domains_scored=int(np.isfinite(Ept[:, :K]).all(0).sum()) if view == "by_domain" else 1,
                                    pairs=int(c.sum()), in_sample=run.get("in_sample", ""), headline=(vname == "a1b")))
        # release response, model: treated runs vs the engine's registered untreated holdout pair rows
        if run.get("untreated_rows"):
            u = pd.read_csv(run["untreated_rows"], dtype={"pair_id": str}); u = u[u.arm == run.get("untreated_arm", arm)] if "arm" in u else u
            Tu, _ = GP.pair_table(shuf(u), PB[["pair_id", "B1_Mgha", "obs_gg", "obs_mort", "obs_net", "obs_surv"]])
            mu_ = pd.Series(Tu.fvs_gg.values, index=Tu.pair_id.values).reindex(PB.pair_id.values).values
            okt = np.isfinite(m[:, 0]); oku = np.isfinite(mu_)
            if okt.all() and oku.all():
                r_pt = rr(m[:, 0], mu_); r_bt = rr(m[:, 0], mu_, Mp, Mu)
                q_bt = r_bt / rr_o_bt
                RRR.append(dict(row=f"{eng}.{arm}", rr=r_pt, rr_lo95=np.percentile(r_bt, 2.5), rr_hi95=np.percentile(r_bt, 97.5),
                                rr_model_over_observed=r_pt / rr_o_pt, rmo_lo95=np.percentile(q_bt, 2.5), rmo_hi95=np.percentile(q_bt, 97.5),
                                treated_pairs=int(tin.sum()), untreated_pairs=nu, cells=len(cells)))
            else:
                RRR.append(dict(row=f"{eng}.{arm}", note=f"not computed: treated missing {int((~okt).sum())}, untreated missing {int((~oku).sum())}"))
    tag = a.tag
    np.savez(out / f"c5_{tag}.npz", **Z)
    pd.DataFrame(RAT).to_csv(out / f"c5_{tag}_ratios.csv", index=False, float_format="%.12g")
    pd.DataFrame(PTS).to_csv(out / f"c5_{tag}_points.csv", index=False, float_format="%.12g")
    pd.DataFrame(RRR).to_csv(out / f"c5_{tag}_release_response.csv", index=False, float_format="%.12g")
    pd.DataFrame(COV).to_csv(out / f"c5_{tag}_coverage.csv", index=False)
    dom_n = {d: int((dd == d).sum()) for d in domains}
    (out / f"c5_{tag}_checks.json").write_text(json.dumps(dict(domains=domains, area_weights=[float(x) for x in aw], treated_pairs_by_domain=dom_n,
        domains_scored_min30=[d for d in domains if dom_n[d] >= S.MIN_UNITS], treated_pairs=n, untreated_holdout_pairs=nu, draws=B,
        seed=int(cfg["seed"]), generator="default_rng(SeedSequence(seed).spawn(5)[4]); treated draws then untreated draws",
        shuffle_seed=a.shuffle_seed, observed_means=obs_means, release_cells=len(cells)), indent=1, default=float))
    print(pd.DataFrame(PTS)[lambda d: d.variant.isin(["a1b", "a1b_statewide"])][["engine", "arm", "variant", "S", "points", "points_lo95", "points_hi95"]].to_string())


if __name__ == "__main__":
    main()
