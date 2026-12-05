#!/usr/bin/env python3
"""Hindcast 1999 H1 aggregation (docs/HINDCAST_1999_PLAN.md): paired design based ratios projected / observed by
engine, arm, chain set, horizon bin and quantity, and acceptance checks (a) to (c).

Reads the restricted folder (chains, observed trees, bundle, values/<engine>__<arm>.parquet for every engine and arm of
the config). Writes release/hindcast_h1.csv (aggregates only, no identifiers, rows under min_plots chains suppressed) and
release/acceptance_h1.json. Plot level values stay in the restricted folder.
"""
import argparse, hashlib, json, os, re, subprocess, sys, time
from pathlib import Path
import numpy as np
import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "workflow" / "scripts")); sys.path.insert(0, str(ROOT / "engines" / "fvs"))
import fiaest  # noqa: E402

LB_TG = 0.45359237e-9
LBAC_MGHA = 0.45359237e-3 * 2.4710538   # lb/ac to Mg/ha
STOCKS = ("agb_stock", "agc_stock", "agb_stock_survivor")
QUANTS = STOCKS + ("gross_growth", "mortality", "net_growth", "gross_growth_survivor", "mortality_survivor", "net_growth_survivor")


def md5(p):
    return hashlib.md5(Path(p).read_bytes()).hexdigest()


def adj_factor(dia, micr, subp, macr, brk):
    a = np.where(dia < 5.0, micr, subp)
    return np.where(pd.notna(brk) & (dia >= brk), macr, a)


def observed(V, T, S):
    """per chain and visit observed quantities (lb/ac, components per year) and the visit 1 tree weights"""
    st = S.set_index("STRATUM_CN")
    ch = V[V.visit == 1].set_index("chain_id")
    cs = V.groupby("chain_id").STRATUM_CN.first()
    T = T.copy()
    T["_m"] = T.chain_id.map(cs).map(st.ADJ_FACTOR_MICR).values; T["_s"] = T.chain_id.map(cs).map(st.ADJ_FACTOR_SUBP).values
    T["_M"] = T.chain_id.map(cs).map(st.ADJ_FACTOR_MACR).values
    T["_brk"] = T.chain_id.map(ch.MACRO_BREAKPOINT_DIA).values if "MACRO_BREAKPOINT_DIA" in ch else np.nan
    T["adj"] = adj_factor(T.DIA.fillna(0).values, T._m.values, T._s.values, T._M.values, T._brk.values)
    T["live"] = (T.STATUSCD == 1) & (T.DIA >= 1) & T.DRYBIO_AG.notna() & T.TPA_UNADJ.notna()
    w1 = T[(T.visit == 1) & T.live].set_index("CN")
    W = pd.DataFrame({"w1": w1.TPA_UNADJ * w1.adj, "cf1": (w1.CARBON_AG / w1.DRYBIO_AG).fillna(0.0), "b1": w1.DRYBIO_AG})
    T["w1"] = T.root_cn.map(W.w1)
    lin = T.w1.notna()
    prev = T[T.live].set_index("CN")[["DRYBIO_AG", "TPA_UNADJ", "adj", "visit"]]
    T["b_prev"] = T.PREV_TRE_CN.map(prev.DRYBIO_AG); T["tpa_prev"] = T.PREV_TRE_CN.map(prev.TPA_UNADJ)
    T["adj_prev"] = T.PREV_TRE_CN.map(prev.adj); T["v_prev"] = T.PREV_TRE_CN.map(prev.visit)
    pl = T.b_prev.notna() & (T.v_prev == T.visit - 1)
    e = T.live * 1.0
    T["stock"] = np.where(T.live, T.DRYBIO_AG * T.TPA_UNADJ * T.adj, 0.0)
    T["cstock"] = np.where(T.live, T.CARBON_AG.fillna(0) * T.TPA_UNADJ * T.adj, 0.0)
    T["stock_s"] = np.where(T.live & lin, T.DRYBIO_AG * T.w1, 0.0)
    T["surv"] = np.where(T.live & pl, (T.DRYBIO_AG - T.b_prev) * T.TPA_UNADJ * T.adj, 0.0)
    T["ingr"] = np.where(T.live & ~pl & T.RECONCILECD.isin([1, 2]), T.DRYBIO_AG * T.TPA_UNADJ * T.adj, 0.0)
    T["mort"] = np.where((T.STATUSCD == 2) & pl, T.b_prev * T.tpa_prev * T.adj_prev, 0.0)
    T["surv_s"] = np.where(T.live & pl & lin, (T.DRYBIO_AG - T.b_prev) * T.w1, 0.0)
    T["mort_s"] = np.where((T.STATUSCD == 2) & pl & lin, T.b_prev * T.w1, 0.0)
    O = T.groupby(["chain_id", "visit"])[["stock", "cstock", "stock_s", "surv", "ingr", "mort", "surv_s", "mort_s"]].sum().reset_index()
    O = O.merge(V[["chain_id", "visit", "REMPER"]], on=["chain_id", "visit"], how="right").fillna(
        {c: 0.0 for c in ["stock", "cstock", "stock_s", "surv", "ingr", "mort", "surv_s", "mort_s"]})
    r = O.REMPER.where(O.visit > 1)
    O["agb_stock"] = O.stock; O["agc_stock"] = O.cstock; O["agb_stock_survivor"] = O.stock_s
    O["gross_growth"] = (O.surv + O.ingr) / r; O["mortality"] = O.mort / r; O["net_growth"] = O.gross_growth - O.mortality
    O["gross_growth_survivor"] = O.surv_s / r; O["mortality_survivor"] = O.mort_s / r
    O["net_growth_survivor"] = O.gross_growth_survivor - O.mortality_survivor
    return O[["chain_id", "visit"] + list(QUANTS)], W, T


def projected(P, W):
    """per chain and visit projected quantities from a values file (tpa, b per visit 1 record)"""
    P = P.merge(W[["w1", "cf1"]].rename_axis("tree_cn").reset_index(), on="tree_cn", how="left")
    tpa1 = P[P.visit == 1].set_index("tree_cn").tpa
    P["k"] = P.w1 / P.tree_cn.map(tpa1)                 # adjustment factor of the record (w1 / visit 1 TPA)
    P = P.sort_values(["chain_id", "tree_cn", "visit"])
    g = P.groupby(["chain_id", "tree_cn"], sort=False)
    P["tpa_prev"] = g.tpa.shift(1); P["b_prev"] = g.b.shift(1); P["off_prev"] = g.offset.shift(1)
    P["stock"] = P.tpa * P.b * P.k; P["cstock"] = P.stock * P.cf1
    P["surv"] = P.tpa * (P.b - P.b_prev) * P.k; P["mort"] = (P.tpa_prev - P.tpa) * P.b_prev * P.k
    Q = P.groupby(["chain_id", "visit"]).agg(stock=("stock", "sum"), cstock=("cstock", "sum"), surv=("surv", "sum"),
                                             mort=("mort", "sum"), offset=("offset", "first"), off_prev=("off_prev", "first")).reset_index()
    L = Q.offset - Q.off_prev
    out = pd.DataFrame({"chain_id": Q.chain_id, "visit": Q.visit, "offset": Q.offset, "agb_stock": Q.stock, "agc_stock": Q.cstock,
                        "agb_stock_survivor": Q.stock, "gross_growth": Q.surv / L, "mortality": Q.mort / L})
    out["net_growth"] = out.gross_growth - out.mortality
    for q in ("gross_growth", "mortality", "net_growth"):
        out[q + "_survivor"] = out[q]
    out.loc[out.visit == 1, ["gross_growth", "mortality", "net_growth", "gross_growth_survivor", "mortality_survivor", "net_growth_survivor"]] = np.nan
    return out


def bin_of(off, bins):
    if off == 0:
        return "h00"
    for k, (lo, hi) in bins.items():
        if lo <= off <= hi:
            return k
    return "other"


def verdict(r, lo, hi, band):
    if not np.isfinite(r):
        return "not_scored"
    if not (band[0] <= r <= band[1]):
        return "fail"
    return "indeterminate" if (lo < band[0] or hi > band[1]) else "pass"


def in_sample_flags(cfg, V, h1):
    import pairs as PG
    P, _, _, _ = PG.build_pairs(cfg["fia_root"], "ME", (2000, 2024), tie_rule="condid")
    P = PG.prepare(P)
    fit = {(a.strip(), b.strip()) for a, b, h in zip(P.pair_id, P.t1_id, P.half) if h == "fit"}
    allp = {(a.strip(), b.strip()) for a, b in zip(P.pair_id, P.t1_id)}
    d = V[V.chain_id.isin(h1) & V.valid_primary].sort_values(["chain_id", "visit"])
    d["prev"] = d.groupby("chain_id").PLT_CN.shift(1)
    per = d[d.prev.notna()]
    kf = [(a, b) in fit for a, b in zip(per.PLT_CN, per.prev)]
    ka = [(a, b) in allp for a, b in zip(per.PLT_CN, per.prev)]
    n_fit_chains = int(per[kf].chain_id.nunique())
    return dict(periods=len(per), periods_gate_pairs=int(sum(ka)), periods_fit_half=int(sum(kf)), chains=len(h1),
                chains_with_fit_half_period=n_fit_chains)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--restricted", required=True); ap.add_argument("--cfg", required=True)
    ap.add_argument("--values", required=True); ap.add_argument("--release", required=True)
    ap.add_argument("--tag", default="h1"); ap.add_argument("--min-chains", type=int, default=30)
    ap.add_argument("--skip-insample", action="store_true")
    a = ap.parse_args()
    t0 = time.time()
    cfg = yaml.safe_load(Path(a.cfg).read_text())
    Rd = Path(a.restricted); B = Rd / "inventory_1999_2003"; rel = Path(a.release); rel.mkdir(parents=True, exist_ok=True)
    ev = int(cfg["design"]["evalid"]); bins = cfg["horizon_bins"]; z = float(cfg["z"])
    V = pd.read_parquet(Rd / "chains.parquet")
    pl = pd.read_parquet(B / "plots.parquet")
    V["MACRO_BREAKPOINT_DIA"] = V.PLT_CN.map(dict(zip(pl.CN, pl.MACRO_BREAKPOINT_DIA)))
    S = pd.read_parquet(B / "strata.parquet"); S = S[S.EVALID == ev]
    T = pd.read_parquet(Rd / "obs_trees.parquet")
    nvp = V[V.valid_primary].groupby("chain_id").visit.max(); nvs = V[V.valid_strict].groupby("chain_id").visit.max()
    inD = set(V[V.v2_in_design].chain_id)
    h1 = sorted(set(nvp[nvp >= 2].index) & inD)
    O, W, Tx = observed(V[V.chain_id.isin(h1)], T[T.chain_id.isin(h1)], S)
    unit = V[V.visit == 2].set_index("chain_id").PLT_CN          # design unit key: the visit 2 plot in 230803
    D = fiaest.Design(B, ev)
    sets = {"primary": lambda k: set(nvp[nvp >= k].index) & set(h1),
            "strict": lambda k: set(nvs[nvs >= max(k, 2)].index) & set(h1),
            "fixed_panel": lambda k: set(nvp[nvp >= 5].index) & set(h1)}
    SETS = {(cs, k): fn(k) for cs, fn in sets.items() for k in range(1, 8)}
    OFF = {}
    for cid, d in V[V.chain_id.isin(h1)].sort_values(["chain_id", "visit"]).groupby("chain_id"):
        o, yp = 0, None
        for r in d.itertuples():
            if r.visit > 1:
                o += max(1, int(round(r.REMPER)) if pd.notna(r.REMPER) and r.REMPER > 0 else int(r.INVYR - yp))
            OFF[(cid, r.visit)] = o; yp = r.INVYR
    acc = {}
    # (a) visit 1 stock of the H1 set from the bundle tree table and the bundle design, against the raw FIA CSVs
    bt = pd.read_parquet(B / "trees.parquet")
    v1 = V[(V.visit == 1) & V.chain_id.isin(h1)]
    raw = pd.read_csv(Path(cfg["fia_root"], "ME_TREE.csv"), usecols=["PLT_CN", "STATUSCD", "DIA", "DRYBIO_AG", "TPA_UNADJ"],
                      dtype={"PLT_CN": str}, low_memory=False)
    raw = raw[raw.PLT_CN.isin(set(v1.PLT_CN))]
    rs = pd.read_csv(Path(cfg["fia_root"], "ME_POP_STRATUM.csv"), dtype={"CN": str}, usecols=["CN", "EVALID", "ADJ_FACTOR_SUBP", "ADJ_FACTOR_MICR"])
    rs = rs[rs.EVALID == ev].set_index("CN")
    def v1_total(tt, strata_adj):
        tt = tt[(tt.STATUSCD == 1) & (tt.DIA >= 1) & tt.DRYBIO_AG.notna() & tt.TPA_UNADJ.notna()].copy()
        cid = tt.PLT_CN.map(dict(zip(v1.PLT_CN, v1.chain_id)))
        sc = cid.map(V.groupby("chain_id").STRATUM_CN.first())
        tt["adj"] = np.where(tt.DIA < 5, sc.map(strata_adj.ADJ_FACTOR_MICR), sc.map(strata_adj.ADJ_FACTOR_SUBP))
        y = (tt.DRYBIO_AG * tt.TPA_UNADJ * tt.adj).groupby(cid).sum()
        return y.rename(index=unit)
    yb = v1_total(bt[bt.PLT_CN.isin(set(v1.PLT_CN))], S.set_index("STRATUM_CN"))
    yr = v1_total(raw, rs)
    tb, seb = D.total(yb); tr_, _ = D.total(yr)
    acc["a_visit1_stock"] = dict(chains=len(h1), bundle_total_Tg=tb * LB_TG, bundle_se_Tg=seb * LB_TG, raw_csv_total_Tg=tr_ * LB_TG,
                                 rel_diff=abs(tb - tr_) / tr_, obs_table_total_Tg=D.total(O[O.visit == 1].set_index("chain_id").agb_stock.rename(index=unit))[0] * LB_TG,
                                 passed=bool(abs(tb - tr_) / tr_ < 1e-9))
    ins = {}
    if not a.skip_insample:
        ins = in_sample_flags(cfg, V, h1)
    rows, zero = [], {}
    for eng, E in cfg["engines"].items():
        for arm in E.get("arms", []):
            f = Path(a.values) / f"{eng}__{arm}.parquet"
            if not f.exists():
                rows.append(dict(engine=eng, arm=arm, chain_set="all", horizon_bin="all", quantity="all", note="not_run")); continue
            meta = json.loads((Path(a.values) / f"{eng}__{arm}_meta.json").read_text())
            Pv = pd.read_parquet(f)
            ok = set(Pv.chain_id)
            # chains with no visit 1 tree have no rows; they project to zero and are kept
            Pr = projected(Pv, W)
            if arm in ("study_recal",):
                flag = f"in_sample; FIA remeasurement fit data overlap these chains; recal fit half periods {ins.get('periods_fit_half', 'NA')} in {ins.get('chains_with_fit_half_period', 'NA')} chains"
            elif arm == "fvsmodern_bayes":
                flag = "in_sample; posterior fitted on FIA remeasured trees of ME NH VT, plot list not recorded"
            else:
                flag = "unknown"
            M = O.merge(Pr, on=["chain_id", "visit"], how="left", suffixes=("_o", "_p"))
            failed = set(h1) - ok - set(V[(V.visit == 1)].chain_id[~V[V.visit == 1].chain_id.isin(set(Tx[(Tx.visit == 1) & Tx.live].chain_id))])
            M = M[~M.chain_id.isin(failed)]
            M["offset"] = [OFF.get((c, v), np.nan) for c, v in zip(M.chain_id, M.visit)]
            off = Pv.groupby(["chain_id", "visit"]).offset.first()
            mism = int(sum(abs(OFF.get(k, -99) - o) > 0 for k, o in off.items()))
            for c in [c for c in M.columns if c.endswith("_p")]:
                M[c] = M[c].fillna(0.0).where(M.visit == 1, M[c].fillna(0.0)) if c.startswith(STOCKS) else M[c]
            M["bin"] = [bin_of(o, bins) for o in M.offset]
            # (b) zero year
            z0 = M[M.visit == 1]
            rd = (z0.agb_stock_p - z0.agb_stock_o).abs() / z0.agb_stock_o.where(z0.agb_stock_o > 0)
            zero[f"{eng}__{arm}"] = dict(chains=len(z0), max_rel_diff_chain=float(rd.max()),
                                         rel_diff_total=float(abs(z0.agb_stock_p.sum() - z0.agb_stock_o.sum()) / z0.agb_stock_o.sum()),
                                         chains_failed=len(failed), failure_notes=meta.get("failure_notes"), offset_mismatches=mism,
                                         chains_without_visit1_trees=len(set(h1) - ok - failed))
            for cs, fn in sets.items():
                for hb in ["h00"] + list(bins):
                    for q in QUANTS:
                        if hb == "h00" and q not in ("agb_stock", "agc_stock"):
                            continue
                        sub = M[M.bin == hb]
                        k_ok = [c for c, v in zip(sub.chain_id, sub.visit) if c in SETS[(cs, v)]]
                        sub = sub[sub.chain_id.isin(set(k_ok))]
                        n = int(sub.chain_id.nunique())
                        band = cfg["bands"]["stock" if q in STOCKS else "component"]
                        r0 = dict(engine=eng, arm=arm, chain_set=cs, horizon_bin=hb, quantity=q, n_chains=n, in_sample_flag=flag,
                                  band_lo=band[0], band_hi=band[1])
                        if n < a.min_chains:
                            rows.append({**r0, "verdict_vs_band": "suppressed_lt_min_chains"}); continue
                        y = sub.set_index("chain_id")[q + "_p"].rename(index=unit); x = sub.set_index("chain_id")[q + "_o"].rename(index=unit)
                        R, se, ty, tx = D.ratio(y, x)
                        dd = (y - x).values * (LBAC_MGHA if q in STOCKS else LBAC_MGHA)   # per chain, Mg/ha (per yr for components)
                        lo, hi = R - z * se, R + z * se
                        rows.append({**r0, "ratio": R, "lo95": lo, "hi95": hi, "se": se, "mean_elapsed_yr": float(sub.offset.mean()),
                                     "proj_total_Tg": ty * LB_TG, "obs_total_Tg": tx * LB_TG,
                                     "unit": "Tg dry biomass" if q in ("agb_stock", "agb_stock_survivor") else ("Tg C" if q == "agc_stock" else "Tg dry biomass per yr"),
                                     "verdict_vs_band": verdict(R, lo, hi, band),
                                     "bias_mgha": float(np.mean(dd)), "rmse_mgha": float(np.sqrt(np.mean(dd ** 2))),
                                     "obs_mean_mgha": float(np.mean(x.values) * LBAC_MGHA)})
    out = pd.DataFrame(rows)
    cols = ["engine", "arm", "chain_set", "horizon_bin", "quantity", "ratio", "lo95", "hi95", "n_chains", "in_sample_flag", "verdict_vs_band",
            "se", "mean_elapsed_yr", "proj_total_Tg", "obs_total_Tg", "unit", "band_lo", "band_hi"]
    out = out.reindex(columns=cols + [c for c in out.columns if c not in cols])
    out.to_csv(rel / f"hindcast_{a.tag}.csv", index=False, float_format="%.6g")
    # T3 release table: aboveground live carbon by horizon (bias and RMSE per chain, Mg C/ha, unweighted over chains)
    h = out[(out.quantity == "agc_stock") & out.ratio.notna()].copy()
    h = h.rename(columns={"horizon_bin": "horizon", "bias_mgha": "bias", "rmse_mgha": "rmse"})
    h["bias_unit"] = "Mg C ha-1 (projected minus observed, mean over chains)"
    h[["engine", "arm", "horizon", "n_chains", "ratio", "lo95", "hi95", "bias", "rmse", "chain_set", "mean_elapsed_yr", "obs_mean_mgha",
       "proj_total_Tg", "obs_total_Tg", "verdict_vs_band", "in_sample_flag", "bias_unit"]].to_csv(rel / "h1_by_horizon.csv", index=False,
                                                                                                    float_format="%.6g")
    acc["b_zero_year"] = zero
    acc["in_sample_study_recal"] = ins
    # (c) leak scan: any bundle CN in the release folder or in the committed files of the repo
    cns = set(pl.CN.astype(str)) | set(bt.CN.astype(str)) | set(pl.PREV_PLT_CN.dropna().astype(str))
    files = [p for p in rel.rglob("*") if p.is_file()]
    files += [ROOT / f for f in subprocess.run(["git", "-C", str(ROOT), "ls-files"], capture_output=True, text=True).stdout.split()]
    hits = []
    for p in files:
        try:
            txt = p.read_text(errors="ignore")
        except Exception:
            continue
        if any(t in cns for t in re.findall(r"\d{10,}", txt)):
            hits.append(str(p))
    acc["c_leak_scan"] = dict(files_scanned=len(files), identifiers=len(cns), files_with_identifier=hits, passed=not hits)
    acc["wall_s"] = round(time.time() - t0, 1)
    (rel / f"acceptance_{a.tag}.json").write_text(json.dumps(acc, indent=1, default=float))
    print(json.dumps({k: acc[k] for k in ("a_visit1_stock", "c_leak_scan")}, indent=1, default=float))
    print(out[out.chain_set == "primary"][["arm", "horizon_bin", "quantity", "ratio", "lo95", "hi95", "n_chains", "verdict_vs_band"]].to_string())


if __name__ == "__main__":
    main()
