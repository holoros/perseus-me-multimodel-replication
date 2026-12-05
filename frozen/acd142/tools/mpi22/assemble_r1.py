#!/usr/bin/env python3
# lineage: source tools/mpi22/assemble_r1.py, original md5 b68b0fa8d4f79f9c207182351c4ca546
# path roots, site names and scheduler ids replaced by PME_* variables or placeholders by reproduce/lineage/rewrite_frozen.py; logic otherwise unchanged; see reproduce/lineage/frozen_rewrite.tsv
"""MPI v2.2 amendment K-R1 (docs/PERSEUS_ME_MPI22_AMENDMENT_KR1.md): common basis view (C1 and P5 statewide for every row and
ensemble) as the headline; the registered by domain view for rows with domains; ensemble P3 provenance and coverage
reconciliation; medians of E5, E8, E9 in both views; pillar dominance against OSM; gap decomposition and weight space on the
common basis; regression of the registered view against the pre K-R1 release; row shuffle. Runs after assemble22.py.
Usage: assemble_r1.py"""
import json, sys
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE))
import assemble22 as A22  # noqa: E402
from assemble22 import C, M2, PIL, opts22, prank, load, stress, COLS  # noqa: E402
from ext22 import ORIG, ENS, SENS, P3MEM  # noqa: E402

R = C.R; G = R / "mpi22"; W = G / "work"; REL = G / "release"
SW_ONLY = {"landis", "cbm_gated", "cbm_af", "fia_curves"}
NODOM_ENS = {"E9_all", "E8_no_fia", "E9_all_median", "E8_no_fia_median"}


def common(A):
    """D with every C1 / C4bfm entry replaced by its statewide basis entry (same keys score_all2 reads)"""
    D = dict(A["D22"]); n = 0
    for (e, a, c, v), val in A["D22"].items():
        if v.endswith("_sw") and c in ("C1", "C4bfm"):
            D[(e, a, c, v[:-3])] = val; n += 1
    A2 = dict(A); A2["D22"] = D
    A2["H"], A2["det"] = M2.score_all2(D, A["BK"], A["HV"], A["B"], opts22())
    return A2, n


def label(H):
    g = []
    for e, a, rg in zip(H.engine, H.arm, H.row_group):
        g.append("ensemble" if (e == "ensemble" and a in ENS) else "ensemble sensitivity" if e == "ensemble" else rg)
    return g


def view(A, rows_rank, name):
    H = A["H"].copy(); H["row_group"] = label(H)
    p = prank(H, rows_rank)
    H["P_rank1_view"] = [p.get((e, a), np.nan) for e, a in zip(H.engine, H.arm)]
    H["P_rank1_alone_vs_view_singles"] = [prank(H, [r for r in rows_rank if r[0] != "ensemble"] + [(e, a)])[(e, a)] if (e == "ensemble" and np.isfinite(m)) else np.nan
                                          for e, a, m in zip(H.engine, H.arm, H.MPI)]
    H["view"] = name
    return H


def p3info(A):
    cov = pd.read_csv(W / "bk_a/p3_coverage.csv").set_index("ensemble"); out = {}
    for e in list(ENS) + list(SENS):
        bk = A["BK"].get(("ensemble", e, "noR5"))
        out[e] = dict(p3_members=cov.loc[e, "p3_members"].replace("fvsd", "fvs default").replace("fvsa", "fvs acd_default"),
                      members_without_p3=cov.loc[e, "members_without_scored_p3"] if isinstance(cov.loc[e, "members_without_scored_p3"], str) else "",
                      p3_label="P3 from the E5 members only" if set(ENS.get(e, ENS.get(SENS.get(e, ("", ""))[0], []))) - P3MEM else "P3 from all members",
                      p3_relation_coverage=bk["coverage"], p3_relations_evaluated=bk["evaluated"], p3_relations_total=bk["total"],
                      p3_cell_share=float(cov.loc[e, "cells"]) / 881.0, p3_cells=int(cov.loc[e, "cells"]),
                      p3_member_share=len([k for k in (ENS.get(e) or ENS[SENS[e][0]]) if k in P3MEM]) / len(ENS.get(e) or ENS[SENS[e][0]]))
    return out


def dominance(H):
    o = H[(H.engine == "osm") & (H.arm == "segmented")].iloc[0]; rows = []
    for r in H.itertuples():
        if (r.engine, r.arm) == ("osm", "segmented"):
            continue
        cmp_ = [(getattr(r, p), o[p]) for p in PIL]
        ok = all(np.isfinite(x) and x >= y - 1e-9 for x, y in cmp_ if np.isfinite(y))
        if ok:
            rows.append(dict(engine=r.engine, arm=r.arm, **{f"{p}_row": getattr(r, p) for p in PIL}, **{f"{p}_OSM": o[p] for p in PIL},
                             note="at or above OSM on every pillar OSM has: any positive weight vector ranks it at or above OSM, so the Dirichlet share is uninformative"))
    return pd.DataFrame(rows)


def main():
    acc = {}
    A = load("a"); Sx = load("s")
    Ac, n_sw = common(A); Sc, _ = common(Sx); acc["common_basis_entries_replaced"] = n_sw
    # regression: registered view equals the pre K-R1 release for the rows that existed
    old = pd.read_csv(A22.ROOT / "docs/mpi22/mpi22_scores.csv").set_index(["engine", "arm"])
    hr = A["H"].set_index(["engine", "arm"]).loc[old.index]
    acc["registered_view_vs_pre_KR1_release_max_rel_diff"] = float(np.nanmax(np.abs(hr[["MPI", "MPI_lo95", "MPI_hi95"] + PIL].values.astype(float)
                                                                               - old[["MPI", "MPI_lo95", "MPI_hi95"] + PIL].values) / np.maximum(1e-9, np.abs(old[["MPI", "MPI_lo95", "MPI_hi95"] + PIL].values))))
    v1 = [ea for ea in C.ENG]; ensh = [("ensemble", e) for e in ENS]
    Hc = view(Ac, v1 + ensh, "common basis (C1 and P5 statewide for every row)")
    dom_rows = [ea for ea in v1 if ea[0] not in SW_ONLY] + [("ensemble", e) for e in ENS if e not in NODOM_ENS]
    Hd = view(A, dom_rows, "registered by domain (rows with domains)")
    Hd = Hd[[not (e in SW_ONLY or (e == "ensemble" and a in NODOM_ENS)) for e, a in zip(Hd.engine, Hd.arm)]]
    info = p3info(A)
    for H in (Hc, Hd):
        for k in ("p3_label", "p3_members", "members_without_p3", "p3_relation_coverage", "p3_cell_share", "p3_member_share"):
            H[k] = [info[a][k] if e == "ensemble" else np.nan for e, a in zip(H.engine, H.arm)]
    order = {"v1 engine arm": 0, "ensemble": 1, "ensemble sensitivity": 2, "recalibrated / variant arm": 3}
    out_cols = ["view", "row_group", "engine", "arm"] + [c for p in PIL for c in (p, f"{p}_lo95", f"{p}_hi95")] + \
        ["coverage", "MPI", "MPI_lo95", "MPI_hi95", "grade", "tier", "P_rank1", "P_rank1_view", "P_rank1_alone_vs_view_singles", "pillars_evaluated", "notes",
         "p3_label", "p3_members", "members_without_p3", "p3_relation_coverage", "p3_cell_share", "p3_member_share"]
    for H, f in ((Hc, "mpi22r1_common_basis_scores.csv"), (Hd, "mpi22r1_by_domain_scores.csv")):
        H.assign(_g=H.row_group.map(order)).sort_values(["_g", "MPI"], ascending=[True, False])[out_cols].to_csv(REL / f, index=False, float_format="%.6g")
    # sensitivity: ensemble P3 not evaluated when the P3 cell share is below 0.5
    D3 = []
    for nm, AA in (("common basis", Ac), ("registered by domain", A)):
        BK = dict(AA["BK"]); drop = [e for e in info if info[e]["p3_cell_share"] < 0.5]
        for e in drop:
            for mode in ("noR5", "R5", "R5c"):
                BK.pop(("ensemble", e, mode), None)
        T, _ = M2.score_all2(AA["D22"], BK, AA["HV"], AA["B"], opts22())
        for r in T[T.engine == "ensemble"].itertuples():
            D3.append(dict(view=nm, alternative="ensemble P3 not evaluated when cell share < 0.5", arm=r.arm, MPI=r.MPI, MPI_lo95=r.MPI_lo95, MPI_hi95=r.MPI_hi95,
                           coverage=r.coverage, tier=r.tier, P3=r.P3))
    pd.DataFrame(D3).to_csv(REL / "mpi22r1_sensitivity_p3_cells.csv", index=False, float_format="%.6g")
    # medians
    med = pd.concat([H[H.arm.isin(["E5_all", "E5_all_median", "E8_no_fia", "E8_no_fia_median", "E9_all", "E9_all_median"])][["view", "arm"] + PIL + ["MPI", "MPI_lo95", "MPI_hi95", "grade", "coverage"]]
                     for H in (Hc, Hd)])
    med.to_csv(REL / "mpi22r1_medians.csv", index=False, float_format="%.6g")
    # dominance and stress on the common basis
    DM = pd.concat([dominance(Hc).assign(view="common basis"), dominance(Hd).assign(view="registered by domain")], ignore_index=True)
    DM.to_csv(REL / "mpi22r1_pillar_dominance.csv", index=False, float_format="%.6g")
    he = Hc[(Hc.engine == "ensemble") & Hc.arm.isin(list(ENS))]; top = ("ensemble", he.sort_values("MPI", ascending=False).arm.iloc[0])
    GD, WS, ext_max = stress(Ac, top)
    dom_top = bool(((DM.view == "common basis") & (DM.engine == top[0]) & (DM.arm == top[1])).any())
    WS["evidence_value"] = "uninformative: the ensemble is at or above OSM on every pillar (pillar dominance)" if dom_top else "informative"
    GD.to_csv(REL / "mpi22r1_stress_gap_decomposition.csv", index=False, float_format="%.4f"); WS.to_csv(REL / "mpi22r1_stress_weight_space.csv", index=False, float_format="%.4f")
    acc["stress_common_basis"] = dict(top_ensemble=top[1], pillar_extraction_max_diff=ext_max, top_dominates_OSM=dom_top)
    # row shuffle on the changed values
    Hs = Sc["H"].set_index(["engine", "arm"]).loc[Ac["H"].set_index(["engine", "arm"]).index]
    cols_n = PIL + ["MPI", "MPI_lo95", "MPI_hi95", "coverage"]
    acc["row_shuffle_common_basis_max_abs_diff"] = float(np.nanmax(np.abs(Ac["H"][cols_n].values.astype(float) - Hs[cols_n].values.astype(float))))
    acc["row_shuffle_common_basis_passed"] = acc["row_shuffle_common_basis_max_abs_diff"] < 1e-9
    import score
    acc["leak_scan"] = score.leak_scan(REL, R, (__import__("os").environ.get("PME_HOME", __import__("os").path.expanduser("~/perseus_me")) + "/pairs"))
    (REL / "acceptance_kr1.json").write_text(json.dumps(acc, indent=1, default=float))
    pd.set_option("display.width", 250)
    print(json.dumps(acc, indent=1, default=float)[:2500])
    for H in (Hc, Hd):
        print(H.assign(_g=H.row_group.map(order)).sort_values(["_g", "MPI"], ascending=[True, False])[["arm", "P1", "P2", "P3", "P4", "P5", "MPI", "MPI_lo95", "MPI_hi95", "grade", "coverage", "tier", "P_rank1_view"]].to_string(float_format=lambda v: f"{v:.3g}"))
    print(GD.to_string(float_format=lambda v: f"{v:.2f}")); print(WS.to_string()); print(DM[["view", "engine", "arm"]].to_string())


if __name__ == "__main__":
    main()
