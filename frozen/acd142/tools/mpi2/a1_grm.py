#!/usr/bin/env python3
"""MPI v2 pair gate amendment A1 (docs/PERSEUS_ME_MPI2_PLAN.md section 2): observed gross growth of every pair (t2 plot)
by FIA GRM accounting, all live forest land microplot basis, raw (TPA_UNADJ, no adjustment factor, as pairs_built.csv):
gross = GRM net + GRM mortality, the arithmetic of tools/score/score.py fia_grm and tools/gaterecon/recon.py grm_plot.
Fallback: a pair without GRM rows or without a positive t2 REMPER keeps its registered observed gross.
Writes OUT/a1_pairs.parquet (mode 700 folder; per pair values) and prints aggregates only.
Usage: a1_grm.py FIA_ROOT PAIRS_BUILT OUT GATERECON_OBS_PLOT
"""
import json, os, sys
from pathlib import Path
import numpy as np
import pandas as pd

LBAC2MGHA = 0.45359237e-3 * 2.4710538


def rd(f, cols, keep=None, key=None, dtype=None):
    out = []
    for ch in pd.read_csv(f, usecols=cols, dtype=dtype, chunksize=2_000_000, low_memory=False):
        out.append(ch if keep is None else ch[ch[key].isin(keep)])
    return pd.concat(out, ignore_index=True)


def grm_pairs(F, plots):
    """per t2 plot: grm_net, grm_mort, grm_gross (lb ac-1 yr-1, raw), n_grm_rows, REMPER"""
    F = Path(F)
    pl = pd.read_csv(F / "ME_PLOT.csv", usecols=["CN", "REMPER"], dtype={"CN": str}, low_memory=False)
    pl["CN"] = pl.CN.str.strip(); pl["REMPER"] = pd.to_numeric(pl.REMPER, errors="coerce"); pl = pl[pl.CN.isin(plots)]
    s = {"TRE_CN": str, "PLT_CN": str}
    gc = rd(F / "ME_TREE_GRM_COMPONENT.csv", ["TRE_CN", "PLT_CN", "MICR_COMPONENT_AL_FOREST", "MICR_SUBPTYP_GRM_AL_FOREST",
             "MICR_TPAGROW_UNADJ_AL_FOREST", "MICR_TPAMORT_UNADJ_AL_FOREST"], dtype=s)
    gc["PLT_CN"] = gc.PLT_CN.str.strip(); gc["TRE_CN"] = gc.TRE_CN.str.strip(); gc = gc[gc.PLT_CN.isin(plots)]
    ids = set(gc.TRE_CN)
    mi = rd(F / "ME_TREE_GRM_MIDPT.csv", ["TRE_CN", "DRYBIO_AG"], dtype={"TRE_CN": str}); mi["TRE_CN"] = mi.TRE_CN.str.strip()
    mi = mi[mi.TRE_CN.isin(ids)].rename(columns={"DRYBIO_AG": "MID_AG"})
    be = rd(F / "ME_TREE_GRM_BEGIN.csv", ["TRE_CN", "DRYBIO_AG"], dtype={"TRE_CN": str}); be["TRE_CN"] = be.TRE_CN.str.strip()
    be = be[be.TRE_CN.isin(ids)].rename(columns={"DRYBIO_AG": "BEGIN_AG"})
    tr = rd(F / "ME_TREE.csv", ["CN", "PREV_TRE_CN", "DRYBIO_AG"], dtype={"CN": str, "PREV_TRE_CN": str})
    tr["CN"] = tr.CN.str.strip(); tr["PREV_TRE_CN"] = tr.PREV_TRE_CN.str.strip()
    t2 = tr[tr.CN.isin(ids)].rename(columns={"CN": "TRE_CN", "DRYBIO_AG": "END_AG"})
    pv = tr[tr.CN.isin(set(t2.PREV_TRE_CN.dropna()))][["CN", "DRYBIO_AG"]].rename(columns={"CN": "PREV_TRE_CN", "DRYBIO_AG": "PREV_AG"})
    g = gc.merge(mi, on="TRE_CN", how="left").merge(be, on="TRE_CN", how="left").merge(t2, on="TRE_CN", how="left")
    g = g.merge(pv, on="PREV_TRE_CN", how="left").merge(pl.rename(columns={"CN": "PLT_CN"}), on="PLT_CN", how="left")
    for c in ("MICR_SUBPTYP_GRM_AL_FOREST", "MICR_TPAGROW_UNADJ_AL_FOREST", "MICR_TPAMORT_UNADJ_AL_FOREST", "MID_AG", "BEGIN_AG", "END_AG", "PREV_AG"):
        g[c] = pd.to_numeric(g[c], errors="coerce")
    comp = g.MICR_COMPONENT_AL_FOREST.fillna("").astype(str); sp = g.MICR_SUBPTYP_GRM_AL_FOREST
    gadj = np.where(sp.isin([1, 2, 3]), 1.0, 0.0)        # raw: recon.grm_plot(raw=True) sets every positive factor to 1
    nz = lambda x: x.fillna(0.0)
    mort = comp.str.match("^MORTALITY") * nz(g.MICR_TPAMORT_UNADJ_AL_FOREST) * gadj * nz(g.MID_AG)
    endv = np.where(comp.isin(["SURVIVOR", "INGROWTH"]) | comp.str.match("^REVERSION"), nz(g.END_AG),
                    np.where(comp.str.match("^(CUT|DIVERSION)"), nz(g.MID_AG), 0.0))
    begv = np.where(comp.isin(["SURVIVOR", "CUT1", "DIVERSION1", "MORTALITY1"]), np.where(g.BEGIN_AG.notna(), g.BEGIN_AG, nz(g.PREV_AG)), 0.0)
    net = np.where(g.REMPER.notna() & (g.REMPER > 0), nz(g.MICR_TPAGROW_UNADJ_AL_FOREST) * gadj * (endv - begv) / g.REMPER, 0.0)
    ym = pd.Series(np.asarray(mort, float)).groupby(g.PLT_CN.values).sum(); yn = pd.Series(net).groupby(g.PLT_CN.values).sum()
    out = pd.DataFrame({"grm_mort": ym, "grm_net": yn}).fillna(0.0)
    out["grm_gross"] = out.grm_net + out.grm_mort
    out["n_grm_rows"] = g.groupby("PLT_CN").size().reindex(out.index).fillna(0).astype(int)
    out = out.reindex(sorted(plots))
    out["REMPER"] = pl.set_index("CN").REMPER.reindex(out.index).values
    out["n_grm_rows"] = out.n_grm_rows.fillna(0).astype(int)
    return out


def main(F, pairs_built, out, obs_plot):
    out = Path(out); out.mkdir(parents=True, exist_ok=True); os.chmod(out, 0o700)
    PB = pd.read_csv(pairs_built, dtype={"pair_id": str, "t1_id": str})
    PB["pid"] = PB.pair_id.str.strip()
    G = grm_pairs(F, set(PB.pid))
    X = PB[["pair_id", "pid", "obs_gg", "obs_mort", "obs_net", "REMPER"]].merge(G.drop(columns="REMPER"), left_on="pid", right_index=True, how="left")
    rem = G.REMPER.reindex(X.pid).values
    X["has_grm"] = (X.n_grm_rows.fillna(0) > 0).values & np.isfinite(rem) & (rem > 0)
    for c in ("grm_gross", "grm_mort", "grm_net"):
        X[c + "_mgha"] = X[c] * LBAC2MGHA
    X["obs_gg_a1"] = np.where(X.has_grm, X.grm_gross_mgha, X.obs_gg)
    X["a1_source"] = np.where(X.has_grm, "grm", "fallback_registered")
    X.drop(columns="pid").to_parquet(out / "a1_pairs.parquet", index=False); os.chmod(out / "a1_pairs.parquet", 0o600)
    # acceptance (b): the 1,696 pair plots in the 232403 GRM evaluation against track D (raw GRM gross, lb ac-1 yr-1)
    O = pd.read_parquet(obs_plot); O = O[O.in_pairs]; O["pid"] = O.PLT_CN.astype(str).str.strip()
    m = O.merge(X[["pid", "grm_gross", "grm_mort", "grm_net"]], on="pid", how="left", suffixes=("_d", ""))
    rel = (m.grm_gross - m.grm_gross_r).abs() / m.grm_gross_r.abs().where(m.grm_gross_r != 0, 1.0)
    acc = dict(pairs_total=len(X), pairs_with_grm=int(X.has_grm.sum()), pairs_fallback=int((~X.has_grm).sum()),
               trackD_plots=len(O), trackD_plots_matched=int(m.grm_gross.notna().sum()),
               trackD_mean_grm_gross_mgha=float(m.grm_gross_r.mean() * LBAC2MGHA), ours_mean_grm_gross_mgha=float(m.grm_gross.mean() * LBAC2MGHA),
               abs_diff_mean_mgha=float(abs(m.grm_gross.mean() - m.grm_gross_r.mean()) * LBAC2MGHA),
               max_rel_diff_per_plot=float(rel.max()),
               max_rel_diff_per_plot_mort=float(((m.grm_mort - m.grm_mort_r).abs() / m.grm_mort_r.abs().where(m.grm_mort_r != 0, 1.0)).max()),
               mean_registered_obs_gg_trackD_plots=float(X.set_index("pid").obs_gg.reindex(O.pid).mean()))
    acc["passed"] = bool(acc["trackD_plots_matched"] == acc["trackD_plots"] and acc["abs_diff_mean_mgha"] <= 1e-6 and acc["max_rel_diff_per_plot"] <= 1e-9)
    (out / "a1_acceptance.json").write_text(json.dumps(acc, indent=1))
    print(json.dumps(acc, indent=1))


if __name__ == "__main__":
    main(*sys.argv[1:5])
