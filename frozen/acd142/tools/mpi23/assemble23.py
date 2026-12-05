#!/usr/bin/env python3
# lineage: source tools/mpi23/assemble23.py, original md5 ff48f06d4c629be7e70823743ef64b48
# path roots, site names and scheduler ids replaced by PME_* variables or placeholders by reproduce/lineage/rewrite_frozen.py; logic otherwise unchanged; see reproduce/lineage/frozen_rewrite.tsv
"""MPI v2.3 assembly (track K3, docs/PERSEUS_ME_MPI23_PREREG.md). Common basis (headline) and registered by domain views of
every row (originals, cross-fitted recalibrated rows, variants, ensembles) through mpi2.score_all2 with the K-R1 rules, one
ranked table per view with P(rank 1); C5-for-P4 sensitivity; fia_curves increment rule sensitivity; switch-off reproduction
of the v2.2 K-R1 tables (v23=False on the mpi22 work files); row shuffle; leak scan. Aggregates only reach release/.
Usage: assemble23.py"""
import json, sys
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
for p in ("tools/score", "tools/composite", "tools/mpi2", "tools/mpi21", "tools/mpi22", "tools/mpi23"):
    sys.path.insert(0, str(ROOT / p))
import composite as C  # noqa: E402
import mpi2 as M2  # noqa: E402
import mpi21 as M21  # noqa: E402
import assemble22 as A22  # noqa: E402
import ext22 as X22  # noqa: E402
import ext23 as X23  # noqa: E402

R = C.R; G = R / "mpi23"; W = G / "work"; REL = G / "release"; PIL = list(C.PILLARS); SCEN = C.SCEN
CFG = json.loads((R / "mpi21/work/mpi21_cfg.json").read_text())
INS0 = set(M2.INSAMPLE)
NEWR = [("osm", "segmented_mortcal"), ("acd141", "acd_v141_mortcal"), ("fvs", "default_growcal")]
CONT, SEG = ("osm", "continuous_only"), ("osm", "segmented_only")
VARROWS = [("cem", "cem_v3"), ("fvs", "default_estab"), ("fvs", "acd_default_estab"), CONT, SEG]
SW_ONLY = {"landis", "cbm_gated", "cbm_af", "fia_curves"}
F = R / "v23_f"; AF = json.loads((R / "v23_trackA/release/A_cfg_fragment.json").read_text())
LABEL = {("osm", "segmented_mortcal"): "recalibrated, cross-fitted", ("acd141", "acd_v141_mortcal"): "recalibrated, cross-fitted",
         ("fvs", "default_growcal"): "recalibrated, cross-fitted", ("acd141", "acd_v141site"): "variant: plot site and thinning",
         ("cem", "cem_v3"): "variant: CEM v3 (track E amendment 1), C1 C2 C3 only", ("fvs", "default_estab"): "variant: stump sprouting on (strp; no ingrowth)",
         ("fvs", "acd_default_estab"): "variant: stump sprouting on (strp; no ingrowth)", CONT: "variant: OSM continuous configuration only",
         SEG: "variant: OSM segmented configuration only", ("fia_curves", "hybrid_fits"): "original; harvest by the track A level rule"}


def harvest(X, seed=None, v23=True, fia_rule="level"):
    rep = []; HVt, _, af = M2.harvest_v2(CFG, rep)
    if v23:
        rows = pd.read_csv(AF["P4"]["rows"][fia_rule])
        HVt = pd.concat([HVt[~((HVt.engine == "fia_curves") & (HVt.arm == "hybrid_fits"))], rows[HVt.columns.intersection(rows.columns)]], ignore_index=True)
        for arm in ("default_estab", "acd_default_estab"):
            gr = M2.grid_rows([F / "scen/scenarios/raw", F / "scen/bau_fia_matched/raw"], arm)
            HVt = M2.put_rows(HVt, "fvs", arm, gr)
        hv = M2.hv_from(HVt)
        for (e, a, y), v in list(hv.items()):
            pass
    if seed is not None:
        HVt = HVt.iloc[np.random.default_rng(seed).permutation(len(HVt))].reset_index(drop=True)
    MAP = {**X.ORIG, **X.NEWR}; h = HVt.copy(); hv0 = M2.hv_from(HVt)
    for name, mem, how in X.ens_rows():
        mk = [k for k in mem if np.isfinite(hv0.get((MAP[k][0], MAP[k][1], 2075), {}).get("rho", np.nan))]
        rows = {}
        for sc in SCEN:
            g = [HVt[(HVt.engine == MAP[k][0]) & (HVt.arm == MAP[k][1]) & (HVt.scenario == sc)] for k in mk]
            assert all(len(x) == 1 for x in g), (name, sc)
            rows[sc] = {o: float(X.comb([x[c].iloc[0] for x in g], how)) for o, c in (("ag50", "ag_live_2050_TgC"), ("ag75", "ag_live_2075_TgC"),
                                                                                ("rem50", "cum_removals_2050_TgC"), ("rem75", "cum_removals_2075_TgC"))}
        h = M2.put_rows(h, "ensemble", name, rows)
    return h, af


def add_single_config(D, HV):
    """track C construction (tools/v23_trackC/assemble_c.py add_single_config, with_seg_c2 False)"""
    o = ("osm", "segmented")
    for (e, a, c, v), val in list(D.items()):
        if (e, a) != o:
            continue
        if c in ("C2", "C3"):
            D[(CONT[0], CONT[1], c, v)] = val
        if c in ("C1", "C4bfm"):
            D[(SEG[0], SEG[1], c, v)] = val
    for v in ("primary", "primary_sw"):
        D[(CONT[0], CONT[1], "C1", v)] = D[("osm", "continuous", "C1", "primary_sw")]
    for (e, a, y), val in list(HV.items()):
        if (e, a) == o:
            HV[(SEG[0], SEG[1], y)] = val


def options(X, v23):
    o = A22.opts22()
    ens = [("ensemble", e) for e in list(X.ENS) + list(X.SENS)]
    o["bk_extra"] = {k: v for k, v in o["bk_extra"].items() if k[0] != "ensemble"}
    o["bk_extra"].update({ea: ea for ea in ens})
    if v23:
        o["fia_curves_p5"] = True
        o["bk_extra"].update({("fvs", "default_estab"): ("fvs", "default"), ("fvs", "acd_default_estab"): ("fvs", "acd_default"), CONT: ("osm", "continuous")})
        o["rows"] = M2.BASE + M2.NEW + VARROWS + ens
    else:
        o["rows"] = M2.BASE + M2.NEW + ens
    return o


def load(tag, work, v23=True, fia_rule="level"):
    X = X23 if v23 else X22
    D, _, Z = C.load_draws(work / f"draws_{tag}.npz"); B = len(next(iter(D.values()))[1])
    Dj, _, _ = C.load_draws(work / f"complete_{tag}.npz"); Dk, _, _ = C.load_draws(work / (f"mpi23_{tag}.npz" if v23 else f"mpi22_{tag}.npz"))
    HVt, af = harvest(X, None if tag == "a" else 20261104, v23, fia_rule)
    i_af = af["bau_fia_matched"]["ag50"] / af["bau_fia_matched"]["ag25"]; IFp, IFb = Z["IF2050_pt"], Z["IF2050_bt"]; Kd = len(Z["domains"])
    D2 = dict(D); D2[(M21.AF[0], M21.AF[1], "C4bfm", "primary")] = (float(abs(np.log(i_af / IFp[Kd]))), np.abs(np.log(i_af / IFb[:, Kd])), False)
    D22 = dict(D2); D22.update(Dj); D22.update(Dk)
    if v23 and fia_rule != "level":   # fia_curves increment rule sensitivity: track A draws on the same streams
        Zi = np.load(AF["P5"]["draws"]["incr"])
        for v in (("primary", "primary_sw") if Zi["S|fia_curves|hybrid_fits|C4bfm|primary|bt"].shape[0] == B else ()):
            k = f"S|fia_curves|hybrid_fits|C4bfm|{v}"
            D22[("fia_curves", "hybrid_fits", "C4bfm", v)] = (float(Zi[k + "|pt"][0]), Zi[k + "|bt"], bool(Zi[k + "|by_domain"][0]))
    BK = M2.bakuzis(R / "mpi21/bakuzis_v2/release/bakuzis_scores.csv"); BKe = M2.bakuzis(work / f"bk_{tag}/release/bakuzis_scores.csv")
    BK.update({k: v for k, v in BKe.items() if k[0] == "ensemble"})
    HV = M2.hv_from(HVt)
    if v23:
        add_single_config(D22, HV)
    M2.INSAMPLE = (INS0 - set(NEWR)) if v23 else INS0
    return dict(D22=D22, BK=BK, BKe=BKe, HV=HV, HVt=HVt, B=B, Z=Z, X=X, v23=v23)


def score(A, common):
    D = dict(A["D22"])
    if common:
        for (e, a, c, v), val in A["D22"].items():
            if v.endswith("_sw") and c in ("C1", "C4bfm"):
                D[(e, a, c, v[:-3])] = val
    o = options(A["X"], A["v23"])
    H, det = M2.score_all2(D, A["BK"], A["HV"], A["B"], o)
    return H, det, D, o


def prank(H, rows):
    X = H[[(e, a) in set(rows) for e, a in zip(H.engine, H.arm)] & H.MPI.notna().values]
    win = np.nanargmax(np.stack(X._bt.values, 1), 1)
    return {(e, a): float((win == i).mean()) for i, (e, a) in enumerate(zip(X.engine, X.arm))}


def views(A):
    X = A["X"]; out = {}
    for name, common in (("common basis", True), ("by domain", False)):
        H, det, D, o = score(A, common)
        H["row_group"] = ["ensemble" if (e == "ensemble" and a in X.ENS) else "ensemble sensitivity" if e == "ensemble" else
                          ("original arm" if (e, a) in set(C.ENG) else ("recalibrated, cross-fitted" if (e, a) in set(NEWR) and A["v23"] else rg))
                          for e, a, rg in zip(H.engine, H.arm, H.row_group)]
        if A["v23"]:
            nod = [(e, a) for e, a in zip(H.engine, H.arm) if e in SW_ONLY or (e == "ensemble" and any(k in ("landis", "cbmg", "cbma", "fia") for k in
                   (X.ENS.get(a) or X.ENS[X.SENS[a][0]]))) or (e, a) == CONT]
            if not common:
                H = H[[(e, a) not in set(nod) for e, a in zip(H.engine, H.arm)]].copy()
            ranked = [(e, a) for e, a, g in zip(H.engine, H.arm, H.row_group) if g != "ensemble sensitivity"]
        else:   # v2.2 K-R1 rank sets (assemble_r1.main)
            v1 = list(C.ENG); ensh = [("ensemble", e) for e in X.ENS]
            if common:
                ranked = v1 + ensh
            else:
                nodom = {"E9_all", "E8_no_fia", "E9_all_median", "E8_no_fia_median"}
                ranked = [ea for ea in v1 if ea[0] not in SW_ONLY] + [("ensemble", e) for e in X.ENS if e not in nodom]
                H = H[[not (e in SW_ONLY or (e == "ensemble" and a in nodom)) for e, a in zip(H.engine, H.arm)]].copy()
        p = prank(H, ranked)
        H["P_rank1_view"] = [p.get((e, a), np.nan) for e, a in zip(H.engine, H.arm)]
        singles = [r for r in ranked if r[0] != "ensemble"]
        ps = prank(H, singles)
        H["P_rank1_singles"] = [ps.get((e, a), np.nan) for e, a in zip(H.engine, H.arm)]
        H["P_rank1_alone_vs_view_singles"] = [prank(H, singles + [(e, a)])[(e, a)] if (e == "ensemble" and np.isfinite(m)) else np.nan
                                              for e, a, m in zip(H.engine, H.arm, H.MPI)]
        H["view"] = name; H["row_label"] = [LABEL.get((e, a), "") for e, a in zip(H.engine, H.arm)]
        out[name] = (H, D, o)
    return out


def c5_sensitivity(A, V):
    """C5 points replace P4 (weight 15) for every row with C5; pillar draws from assemble22.pil on the scored D"""
    Z5 = np.load(R / "v23_D/release/c5_a.npz"); E5 = np.load(W / "c5ens/c5_a.npz") if (W / "c5ens/c5_a.npz").exists() else None
    rows = []
    for name, (H, D, o) in V.items():
        var = "a1b_statewide" if name == "common basis" else "a1b"
        AA = dict(A); AA["D22"] = D
        for r in H.itertuples():
            src = E5 if r.engine == "ensemble" else Z5
            if src is None:
                continue
            k = f"S|{r.engine}|{r.arm}|C5|{var}"
            if k + "|pt" not in src.files:
                continue
            pt, bt = A22.pil(AA, (r.engine, r.arm), o) if r.engine != "ensemble" else pil_ens(AA, r, o)
            c5p, c5b = float(M2.pts(src[k + "|pt"][0])), M2.pts(src[k + "|bt"])
            if c5b.shape[0] != bt.shape[0]:
                continue
            pt2, bt2 = pt.copy(), bt.copy(); pt2[3] = c5p; bt2[:, 3] = c5b
            m, mb = A22.mpi(pt), A22.mpi(bt); m2, mb2 = A22.mpi(pt2), A22.mpi(bt2)
            rows.append(dict(view=name, engine=r.engine, arm=r.arm, C5_variant=var, C5_points=c5p, C5_lo95=np.percentile(c5b, 2.5), C5_hi95=np.percentile(c5b, 97.5),
                             P4_registered=pt[3], MPI_registered=m, MPI_registered_check=r.MPI, MPI_C5_for_P4=m2, MPI_C5_lo95=np.percentile(mb2, 2.5),
                             MPI_C5_hi95=np.percentile(mb2, 97.5)))
    return pd.DataFrame(rows)


def pil_ens(AA, r, o):
    return A22.pil(AA, (r.engine, r.arm), o)


def main():
    REL.mkdir(parents=True, exist_ok=True); acc = {}
    # ---------------- switch off: v2.2 K-R1 tables from the mpi22 work files with every v2.3 switch off
    M22W = R / "mpi22/work"; A0 = load("a", M22W, v23=False); V0 = views(A0)
    for name, f in (("common basis", "mpi22r1_common_basis_scores.csv"), ("by domain", "mpi22r1_by_domain_scores.csv")):
        rel = pd.read_csv(R / "mpi22/release" / f).set_index(["engine", "arm"]); H = V0[name][0].set_index(["engine", "arm"]).loc[rel.index]
        cols = PIL + ["MPI", "MPI_lo95", "MPI_hi95", "coverage", "P_rank1_view"]
        x, y = H[cols].values.astype(float), rel[cols].values.astype(float)
        rs_ = pd.read_csv(R / "mpi22/release" / f, dtype=str).set_index(["engine", "arm"]).loc[rel.index, cols].fillna("")
        mine = pd.DataFrame([[("" if not np.isfinite(v) else "%.6g" % v) for v in row] for row in x], index=rel.index, columns=cols)
        acc[f"switch_off_vs_{f}"] = dict(rows=len(rel), max_abs_diff=float(np.nanmax(np.abs(x - y))), max_rel_diff=float(np.nanmax(np.abs(x - y) / np.maximum(1e-9, np.abs(y)))),
                                         nan_pattern_equal=bool((np.isnan(x) == np.isnan(y)).all()), printed_6g_identical=bool((mine.values == rs_.values).all()),
                                         n_cells_not_identical=int((mine.values != rs_.values).sum()))
    # ---------------- v2.3
    A = load("a", W); S = load("s", W); V = views(A); VS = views(S)
    for name in V:
        a = V[name][0].set_index(["engine", "arm"]); s = VS[name][0].set_index(["engine", "arm"]).loc[a.index]
        c = PIL + ["MPI", "MPI_lo95", "MPI_hi95", "coverage", "P_rank1_view"]
        acc[f"row_shuffle_{name}"] = dict(max_abs_diff=float(np.nanmax(np.abs(a[c].values.astype(float) - s[c].values.astype(float)))),
                                         nan_equal=bool((np.isnan(a[c].values.astype(float)) == np.isnan(s[c].values.astype(float))).all()))
    k23 = json.loads((W / "mpi23_a_checks.json").read_text())
    acc["hook_checks"] = dict(n=len(k23["member_repro"]), all_present=k23["all_present"], rows=[dict(check=c["check"], engine=c["engine"], arm=c["arm"], component=c["component"],
                              abs_diff_pt=c["abs_diff_pt"], max_abs_diff_bt=c["max_abs_diff_bt"]) for c in k23["member_repro"]])
    # existing v2.2 keys of this run vs the track C run (same inputs except the v2.3 additions)
    zc, zk = np.load(R / "v23_C/work/score/mpi22_a.npz"), np.load(W / "mpi23_a.npz")
    common_k = [k for k in zc.files if k in zk.files and zc[k].dtype.kind == "f" and zc[k].shape == zk[k].shape]
    diff = sorted({k.rsplit("|", 1)[0] for k in common_k if np.nanmax(np.abs(zc[k] - zk[k])) > 1e-12})
    expected = {f"S|ensemble|{e}|C4bfm|{v}" for e in ("E9_all", "E9_all_median") for v in ("primary", "primary_sw")}   # fia_curves now a P5 member
    acc["v22_keys_vs_trackC_run"] = dict(keys=len(common_k), missing_in_v23=len([k for k in zc.files if k not in zk.files]), differing=diff,
                                         only_expected_differ=bool(set(diff) <= expected),
                                         max_abs_diff_other=float(max([np.nanmax(np.abs(zc[k] - zk[k])) for k in common_k if k.rsplit("|", 1)[0] not in expected] or [0.0])))
    order = {"original arm": 0, "recalibrated, cross-fitted": 1, "recalibrated / variant arm": 2, "ensemble": 3, "ensemble sensitivity": 4}
    cols = ["view", "row_group", "row_label", "engine", "arm"] + [c for p in PIL for c in (p, f"{p}_lo95", f"{p}_hi95")] + \
        ["coverage", "MPI", "MPI_lo95", "MPI_hi95", "grade", "tier", "P_rank1_view", "P_rank1_singles", "P_rank1_alone_vs_view_singles", "pillars_evaluated", "notes"]
    for name, f in (("common basis", "mpi23_common_basis_scores.csv"), ("by domain", "mpi23_by_domain_scores.csv")):
        H = V[name][0]; H.assign(_g=H.row_group.map(order).fillna(2)).sort_values(["_g", "MPI"], ascending=[True, False])[cols].to_csv(REL / f, index=False, float_format="%.6g")
    # fia_curves increment rule sensitivity
    Ai = load("a", W, fia_rule="incr"); Vi = views(Ai); si = []
    for name in Vi:
        h = Vi[name][0]; si.append(h[(h.engine == "fia_curves") | (h.engine == "ensemble")][["view", "engine", "arm", "P4", "P5", "MPI", "MPI_lo95", "MPI_hi95", "P_rank1_view"]].assign(alternative="fia_curves increment-held rule"))
    pd.concat(si).to_csv(REL / "mpi23_sensitivity_fia_incr.csv", index=False, float_format="%.6g")
    C5 = c5_sensitivity(A, V); C5.to_csv(REL / "mpi23_c5_for_p4.csv", index=False, float_format="%.6g")
    acc["c5_registered_mpi_check_max_abs_diff"] = float((C5.MPI_registered - C5.MPI_registered_check).abs().max()) if len(C5) else None
    p3 = pd.read_csv(W / "bk_a/p3_coverage.csv"); p3.to_csv(REL / "mpi23_ensemble_p3_members.csv", index=False)
    import score
    acc["leak_scan"] = score.leak_scan(REL, R, (__import__("os").environ.get("PME_HOME", __import__("os").path.expanduser("~/perseus_me")) + "/pairs"))
    (REL / "acceptance_mpi23.json").write_text(json.dumps(acc, indent=1, default=float))
    pd.set_option("display.width", 250)
    print(json.dumps({k: v for k, v in acc.items() if k != "hook_checks"}, indent=1, default=float)[:3000])
    print("hook checks max", max(max(r["abs_diff_pt"], r["max_abs_diff_bt"]) for r in acc["hook_checks"]["rows"] if not r["check"].startswith("v2.3 establishment")))
    for r in acc["hook_checks"]["rows"]:
        if r["check"].startswith("v2.3"):
            print(r)
    for name in V:
        H = V[name][0]
        print(H.assign(_g=H.row_group.map(order).fillna(2)).sort_values(["_g", "MPI"], ascending=[True, False])[["engine", "arm", "P1", "P2", "P3", "P4", "P5", "MPI", "MPI_lo95", "MPI_hi95", "grade", "coverage", "tier", "P_rank1_view"]].to_string(float_format=lambda v: f"{v:.3g}"))
    print(C5.to_string(float_format=lambda v: f"{v:.3g}"))


if __name__ == "__main__":
    main()
