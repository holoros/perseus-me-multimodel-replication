#!/usr/bin/env python3
"""H1 aggregation for every plot engine (docs/PERSEUS_ME_HINDCAST_ALL_ADDENDUM.md).

Observed quantities, design, bins, chain sets, suppression and the ratio, bias and RMSE arithmetic are those of
tools/hindcast/aggregate_h1.py (imported; its observed() and projected() are used unchanged). Added: observed survivor
carbon (CARBON_AG x visit 1 expansion of the live trees of a visit 1 lineage), chain level engine values interpolated
linearly in elapsed years to each visit offset, the CEM scale step, two comparison bases (recruits_included True: full
stand; False: survivors), the reproduction check against T3 and the chain count check.

Reads the restricted folder; writes release/hindcast_all.csv, release/h1_by_horizon_all.csv, release/acceptance_all.json
(aggregates only, no identifiers, rows under 30 chains suppressed). Prints aggregates only.
"""
import argparse, json, re, subprocess, sys, time
from pathlib import Path
import numpy as np
import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parents[2]
for p in ("workflow/scripts", "engines/fvs", "tools/hindcast"):
    sys.path.insert(0, str(ROOT / p))
import fiaest  # noqa: E402
import aggregate_h1 as AG  # noqa: E402

LB_TG, LBAC_MGHA = AG.LB_TG, AG.LBAC_MGHA
QS = ("agb_stock", "agc_stock")


def chain_level(P, offs, hmax):
    """chain level grid values (chain_id, offset, agb_full, agc_full, agb_surv, agc_surv) -> per chain and visit, by linear
    interpolation in elapsed years; visits beyond the grid are NaN"""
    out = []
    G = dict(tuple(P.sort_values(["chain_id", "offset"]).groupby("chain_id")))
    for (cid, v), o in offs.items():
        g = G.get(cid)
        if g is None:
            continue
        x = g.offset.values.astype(float)
        if o > min(x.max(), hmax) or o < x.min():
            out.append((cid, v) + (np.nan,) * 4); continue
        out.append((cid, v) + tuple(float(np.interp(o, x, g[c].values)) for c in ("agb_full", "agc_full", "agb_surv", "agc_surv")))
    return pd.DataFrame(out, columns=["chain_id", "visit", "agb_stock", "agc_stock", "agb_stock_survivor", "agc_stock_survivor"])


def score(eng, arm, M, sets, SETS, bins, unit, D, z, cfg, flag, min_chains):
    """rows by chain set, bin, quantity and basis (aggregate_h1.main arithmetic)"""
    rows = []
    bases = [(True, "agb_stock", "agb_stock"), (True, "agc_stock", "agc_stock"),
             (False, "agb_stock", "agb_stock_survivor"), (False, "agc_stock", "agc_stock_survivor")]
    for cs in sets:
        for hb in ["h00"] + list(bins):
            sub = M[M.bin == hb]
            k_ok = [c for c, v in zip(sub.chain_id, sub.visit) if c in SETS[(cs, v)]]
            sub = sub[sub.chain_id.isin(set(k_ok))]
            for rec, q, col in bases:
                s2 = sub[sub[col + "_p"].notna()]
                n = int(s2.chain_id.nunique())
                band = cfg["bands"]["stock"]
                r0 = dict(engine=eng, arm=arm, chain_set=cs, horizon_bin=hb, quantity=q, recruits_included=rec, n_chains=n,
                          in_sample_flag=flag, band_lo=band[0], band_hi=band[1])
                if n < min_chains:
                    rows.append({**r0, "verdict_vs_band": "suppressed_lt_min_chains"}); continue
                y = s2.set_index("chain_id")[col + "_p"].rename(index=unit); x = s2.set_index("chain_id")[col + "_o"].rename(index=unit)
                R, se, ty, tx = D.ratio(y, x)
                dd = (y - x).values * LBAC_MGHA
                lo, hi = R - z * se, R + z * se
                rows.append({**r0, "ratio": R, "lo95": lo, "hi95": hi, "se": se, "mean_elapsed_yr": float(s2.offset.mean()),
                             "proj_total_Tg": ty * LB_TG, "obs_total_Tg": tx * LB_TG, "unit": "Tg C" if q == "agc_stock" else "Tg dry biomass",
                             "verdict_vs_band": AG.verdict(R, lo, hi, band), "bias_mgha": float(np.mean(dd)),
                             "rmse_mgha": float(np.sqrt(np.mean(dd ** 2))), "obs_mean_mgha": float(np.mean(x.values) * LBAC_MGHA)})
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--restricted", required=True); ap.add_argument("--cfg", required=True)
    ap.add_argument("--values", required=True); ap.add_argument("--release", required=True)
    ap.add_argument("--min-chains", type=int, default=30)
    a = ap.parse_args()
    t0 = time.time()
    cfg = yaml.safe_load(Path(a.cfg).read_text())
    Rd = Path(a.restricted); B = Rd / "inventory_1999_2003"; rel = Path(a.release); rel.mkdir(parents=True, exist_ok=True)
    vals = Path(a.values)
    ev = int(cfg["design"]["evalid"]); bins = cfg["horizon_bins"]; z = float(cfg["z"]); hmax = int(cfg["horizon_max_years"])
    V = pd.read_parquet(Rd / "chains.parquet"); pl = pd.read_parquet(B / "plots.parquet")
    V["MACRO_BREAKPOINT_DIA"] = V.PLT_CN.map(dict(zip(pl.CN, pl.MACRO_BREAKPOINT_DIA)))
    S = pd.read_parquet(B / "strata.parquet"); S = S[S.EVALID == ev]
    T = pd.read_parquet(Rd / "obs_trees.parquet")
    nvp = V[V.valid_primary].groupby("chain_id").visit.max(); nvs = V[V.valid_strict].groupby("chain_id").visit.max()
    inD = set(V[V.v2_in_design].chain_id)
    h1 = sorted(set(nvp[nvp >= 2].index) & inD)
    O, W, Tx = AG.observed(V[V.chain_id.isin(h1)], T[T.chain_id.isin(h1)], S)
    Tx["cs_"] = np.where(Tx.live & Tx.w1.notna(), Tx.CARBON_AG.fillna(0) * Tx.w1, 0.0)
    O = O.merge(Tx.groupby(["chain_id", "visit"]).cs_.sum().rename("agc_stock_survivor").reset_index(), on=["chain_id", "visit"], how="left")
    O["agc_stock_survivor"] = O.agc_stock_survivor.fillna(0.0)
    t1 = Tx[(Tx.visit == 1) & Tx.live]
    un_b = (t1.DRYBIO_AG * t1.TPA_UNADJ).groupby(t1.chain_id).sum(); un_c = (t1.CARBON_AG.fillna(0) * t1.TPA_UNADJ).groupby(t1.chain_id).sum()
    o1 = O[O.visit == 1].set_index("chain_id")
    unit = V[V.visit == 2].set_index("chain_id").PLT_CN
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
    no_t1 = set(V[(V.visit == 1)].chain_id[~V[V.visit == 1].chain_id.isin(set(Tx[(Tx.visit == 1) & Tx.live].chain_id))])
    acc, rows = {}, []

    def frame(Pr, failed):
        M = O.merge(Pr, on=["chain_id", "visit"], how="left", suffixes=("_o", "_p"))
        M = M[~M.chain_id.isin(failed)].copy()
        M["offset"] = [OFF.get((c, v), np.nan) for c, v in zip(M.chain_id, M.visit)]
        M["bin"] = [AG.bin_of(o, bins) for o in M.offset]
        return M

    def zero(M, extra=None):
        z0 = M[M.visit == 1]
        rd = (z0.agb_stock_p - z0.agb_stock_o).abs() / z0.agb_stock_o.where(z0.agb_stock_o > 0)
        out = dict(chains=int(len(z0)), max_rel_diff_chain=float(rd.max()), chains_compared=int(rd.notna().sum()),
                   passed=bool(rd.max() <= 1e-6))
        return {**out, **(extra or {})}

    def fvs_frame(Pv):
        Pr = AG.projected(Pv, W)
        Pr["agc_stock_survivor"] = Pr.agc_stock
        failed = set(h1) - set(Pv.chain_id) - no_t1
        M = frame(Pr, failed)
        for c in [c for c in M.columns if c.endswith("_p") and c.startswith(QS)]:
            M[c] = M[c].fillna(0.0)
        return M, failed

    # ---- engines ------------------------------------------------------------------------------------------------------
    t3_rows = None
    for eng, E in cfg["engines"].items():
        flag = E["in_sample"]
        for arm in E["arms"]:
            if eng == "fvs":
                f = vals / f"fvs__{arm}.parquet"
                if not f.exists():
                    rows.append(dict(engine=eng, arm=arm, note="not_run")); continue
                M, failed = fvs_frame(pd.read_parquet(f))
                acc.setdefault("zero_year", {})[f"{eng}__{arm}"] = zero(M, dict(chains_failed=len(failed)))
                rows += score(eng, arm + "_rerun", M, sets, SETS, bins, unit, D, z, cfg, flag, a.min_chains)
                if arm == "default":   # T3 values through the same code (reproduction check)
                    M3, _ = fvs_frame(pd.read_parquet(Path(cfg["t3_values"]) / "fvs__default.parquet"))
                    t3_rows = pd.DataFrame(score(eng, "default_t3_values", M3, ["primary"], SETS, bins, unit, D, z, cfg, flag, a.min_chains))
                continue
            if eng == "cem":
                f = vals / f"cem__{arm}.csv"
                if not f.exists():
                    rows.append(dict(engine=eng, arm=arm, note="not_run")); continue
                C = pd.read_csv(f, dtype={"PLT_CN": str})
                p1 = V[V.visit == 1].set_index("PLT_CN").chain_id
                C["chain_id"] = C.PLT_CN.map(p1)
                C = C[C.chain_id.isin(set(h1))]
                st = C[C.cycle == C.cycle.min()].set_index("chain_id")
                # addendum: a chain with any forest condition of its visit 1 plot missing from the CEM output is not scored
                cdf = pd.read_parquet(B / "conds.parquet"); cdf = cdf[cdf.COND_STATUS_CD == 1]
                nf = cdf.groupby("PLT_CN").size().rename(index=p1).reindex(st.index).fillna(0)
                miss = set(st.index[st.n_cond.values < nf.values])
                C = C[~C.chain_id.isin(miss)]; st = st.drop(index=list(miss))
                g0 = pd.DataFrame({"chain_id": st.index, "offset": 0, "agb_full": st.pre.values,
                                   "agc_full": un_c.reindex(st.index).fillna(0.0).values})
                g = pd.DataFrame({"chain_id": C.chain_id, "offset": 5 * C.cycle, "agb_full": C.agb, "agc_full": C.agc})
                P = pd.concat([g0, g]); P["agb_surv"] = np.nan; P["agc_surv"] = np.nan
                kb = (o1.agb_stock / un_b).reindex(P.chain_id).values; kc = (o1.agc_stock / un_c).reindex(P.chain_id).values
                P["agb_full"] = P.agb_full * np.nan_to_num(kb, nan=1.0); P["agc_full"] = P.agc_full * np.nan_to_num(kc, nan=1.0)
                ok = set(st.index)
                n_cyc = C.groupby("chain_id").cycle.nunique()
                extra = dict(chains_missing_forest_condition=len(miss), chains_in_archive_scored=len(ok), cycles=sorted(int(x) for x in C.cycle.unique()),
                             chains_incomplete_cycles=int((n_cyc < C.cycle.nunique()).sum()),
                             sims=[int(C.n_sims.min()), int(C.n_sims.max())], unmatched_rows=int(C.unmatched_rows.sum()),
                             start_vs_unadjusted_max_rel=float(((st.pre - un_b.reindex(st.index)).abs() / un_b.reindex(st.index).where(lambda s: s > 0)).max()))
                Pq = P[P.chain_id.isin(set(n_cyc[n_cyc == C.cycle.nunique()].index))]
            else:
                f = vals / f"{eng}__{arm}__chain.parquet"
                if not f.exists():
                    rows.append(dict(engine=eng, arm=arm, note="not_run")); continue
                Pq = pd.read_parquet(f); extra = json.loads((vals / f"{eng}__{arm}_meta.json").read_text())
                extra = {k: extra[k] for k in ("chains", "chains_ok", "chains_failed", "chains_no_t1_trees", "failure_notes") if k in extra}
            Pr = chain_level(Pq, {k: v for k, v in OFF.items() if k[0] in set(Pq.chain_id)}, hmax)
            beyond = int(Pr.agb_stock.isna().sum())
            failed = set(h1) - set(Pq.chain_id)
            M = frame(Pr, failed)
            if eng == "cem":
                M["agb_stock_survivor_p"] = np.nan; M["agc_stock_survivor_p"] = np.nan
                z0 = M[M.visit == 1]
                rdz = (z0.agb_stock_p - z0.agb_stock_o).abs() / z0.agb_stock_o.where(z0.agb_stock_o > 0)
                acc.setdefault("zero_year", {})[f"{eng}__{arm}"] = dict(chains=int(len(z0)), chains_not_projected=len(failed),
                    max_rel_diff_chain_after_scale=float(rdz.max()), passed=bool(extra["start_vs_unadjusted_max_rel"] <= 1e-6),
                    visits_beyond_grid=beyond, **extra)
            else:
                acc.setdefault("zero_year", {})[f"{eng}__{arm}"] = zero(M, dict(chains_not_projected=len(failed), visits_beyond_grid=beyond, **extra))
            rows += score(eng, arm, M, sets, SETS, bins, unit, D, z, cfg, flag, a.min_chains)
    out = pd.DataFrame(rows)
    cols = ["engine", "arm", "chain_set", "horizon_bin", "quantity", "recruits_included", "ratio", "lo95", "hi95", "n_chains",
            "in_sample_flag", "verdict_vs_band", "se", "mean_elapsed_yr", "proj_total_Tg", "obs_total_Tg", "unit", "band_lo", "band_hi"]
    out = out.reindex(columns=cols + [c for c in out.columns if c not in cols])
    out.to_csv(rel / "hindcast_all.csv", index=False, float_format="%.10g")
    h = out[(out.quantity == "agc_stock") & out.ratio.notna()].copy()
    h = h.rename(columns={"horizon_bin": "horizon", "bias_mgha": "bias", "rmse_mgha": "rmse"})
    h["bias_unit"] = "Mg C ha-1 (projected minus observed, mean over chains)"
    h[["engine", "arm", "horizon", "n_chains", "ratio", "lo95", "hi95", "bias", "rmse", "chain_set", "mean_elapsed_yr", "obs_mean_mgha",
       "proj_total_Tg", "obs_total_Tg", "verdict_vs_band", "in_sample_flag", "bias_unit", "recruits_included"]].to_csv(
        rel / "h1_by_horizon_all.csv", index=False, float_format="%.10g")

    # ---- acceptance -------------------------------------------------------------------------------------------------
    t3c = json.loads(Path(cfg["t3_release"], "chain_counts.json").read_text()); nc = json.loads((rel / "chain_counts.json").read_text())
    diff = sorted(k for k in set(t3c) | set(nc) if k not in ("generated", "wall_s") and t3c.get(k) != nc.get(k))
    prim = out[(out.chain_set == "primary") & (out.quantity == "agc_stock") & (out.recruits_included == True) & (out.engine == "fvs")]  # noqa: E712
    nh = {hb: int(prim[prim.horizon_bin == hb].n_chains.iloc[0]) for hb in ("h00", "h10", "h20")} if len(prim) else {}
    acc["chain_counts"] = dict(keys_differing_from_t3=diff, h1_chains=len(h1), n_chains_primary=nh,
                               passed=not diff and nh == {"h00": 1732, "h10": 1360, "h20": 913})
    if t3_rows is not None:
        t3 = pd.read_csv(Path(cfg["t3_release"], "h1_by_horizon.csv"))
        t3 = t3[(t3.engine == "fvs") & (t3.arm == "default") & (t3.chain_set == "primary")].set_index("horizon")
        new = t3_rows[(t3_rows.quantity == "agc_stock") & (t3_rows.recruits_included == True)].set_index("horizon_bin")  # noqa: E712
        rr = out[(out.engine == "fvs") & (out.arm == "default_rerun") & (out.chain_set == "primary") & (out.quantity == "agc_stock")
                 & (out.recruits_included == True)].set_index("horizon_bin")  # noqa: E712
        rep = {}
        for hb in ("h10", "h20"):
            r = {}
            for c3, cn in (("ratio", "ratio"), ("lo95", "lo95"), ("hi95", "hi95"), ("bias", "bias_mgha"), ("rmse", "rmse_mgha"), ("n_chains", "n_chains")):
                v3, vn, vr = float(t3.loc[hb, c3]), float(new.loc[hb, cn]), float(rr.loc[hb, cn])
                r[c3] = dict(t3_release=v3, new_aggregator_t3_values=vn, new_aggregator_rerun=vr,
                             six_sig_equal=f"{vn:.6g}" == f"{v3:.6g}", abs_diff_t3_release=abs(vn - v3), abs_diff_rerun_vs_t3_values=abs(vr - vn))
            rep[hb] = r
        acc["reproduction_fvs_default"] = dict(by_horizon=rep, passed=all(x["six_sig_equal"] and x["abs_diff_rerun_vs_t3_values"] <= 1e-6
                                                                           for r in rep.values() for x in r.values()))
    cns = set(pl.CN.astype(str)) | set(pd.read_parquet(B / "trees.parquet").CN.astype(str)) | set(pl.PREV_PLT_CN.dropna().astype(str))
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
    acc["leak_scan"] = dict(files_scanned=len(files), identifiers=len(cns), files_with_identifier=hits, passed=not hits)
    acc["wall_s"] = round(time.time() - t0, 1)
    (rel / "acceptance_all.json").write_text(json.dumps(acc, indent=1, default=float))
    print(json.dumps({k: acc[k] for k in ("chain_counts", "leak_scan") if k in acc}, indent=1, default=float))
    print(json.dumps({k: {kk: v[kk] for kk in ("max_rel_diff_chain", "passed") if kk in v} for k, v in acc["zero_year"].items()}, default=float))
    if "reproduction_fvs_default" in acc:
        print("reproduction passed", acc["reproduction_fvs_default"]["passed"])
    p = out[(out.chain_set == "primary") & (out.quantity == "agc_stock") & out.ratio.notna()]
    print(p[["engine", "arm", "recruits_included", "horizon_bin", "n_chains", "ratio", "lo95", "hi95", "bias_mgha", "rmse_mgha"]].to_string())


if __name__ == "__main__":
    main()
