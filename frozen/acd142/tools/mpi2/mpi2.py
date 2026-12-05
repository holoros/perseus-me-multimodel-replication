#!/usr/bin/env python3
# lineage: source tools/mpi2/mpi2.py, original md5 e30e4ee384cfb0396eca980d8d1bbebf
# path roots, site names and scheduler ids replaced by PME_* variables or placeholders by reproduce/lineage/rewrite_frozen.py; logic otherwise unchanged; see reproduce/lineage/frozen_rewrite.tsv
"""PERSEUS-ME Model Performance Index v2 (docs/PERSEUS_ME_MPI2_PLAN.md).

Same index as v1 (tools/composite/composite.py), new data: P2 for osm, acd141 and cem (track A), fixed cbm rows (track C),
pair gate amendment A1 on the C2 observed gross (track D), labelled recalibrated and variant rows (tracks B and C).
Pipeline: (a) v1 reproduction (composite.run unchanged, and this scorer in v1 mode against composite.score_all),
the T4 scorer with the mpi2 hook twice (draws a and b), headline and sensitivities, release tables. Aggregates only.
Usage: mpi2.py CONFIG_JSON
"""
import filecmp, json, os, shutil, sys, time
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
for p in ("tools/score", "tools/composite", "tools/mpi2"):
    sys.path.insert(0, str(ROOT / p))
import composite as C  # noqa: E402

R = C.R; W = C.W; PILLARS = C.PILLARS; PNAME = C.PNAME; SCEN = C.SCEN
BASE = list(C.ENG)
NEW = [("osm", "segmented_mortcal"), ("acd141", "acd_v141_mortcal"), ("fvs", "default_growcal"), ("acd141", "acd_v141site")]
MORTCAL = set(NEW[:3])
INSAMPLE = set(C.INSAMPLE) | MORTCAL
BK_ARM = dict(C.BK_ARM); BK_ARM[("acd141", "acd_v141site")] = ("acd141", "acd_v141site")
ROWNOTE = {("osm", "segmented_mortcal"): "recalibrated: OSM mortality x 0.8807 (track B)",
           ("acd141", "acd_v141_mortcal"): "recalibrated: AcadianGY 14.1 mortality x 0.6368 (track B)",
           ("fvs", "default_growcal"): "recalibrated: FVS-NE default, BAIMULT 0.8985 (track B)",
           ("acd141", "acd_v141site"): "variant: AcadianGY 14.1 with plot SICOND site and thinning term (track C)"}
CF = float(json.loads((R / "release_perseus/carbon_factor.json").read_text())["carbon_factor"])
AGP = ["SoftwoodMerch", "SoftwoodFoliage", "SoftwoodOther", "HardwoodMerch", "HardwoodFoliage", "HardwoodOther"]
SRC2 = dict(C.SRC)
SRC2.update(C2a1="T4 C2 with observed gross by amendment A1 (mpi2/plotlevel/a1, GRM); draws from tools/score/score.py --mpi2-ext",
            C2a1b="T4 C2 with observed gross by amendment A1 and observed net by A1b (GRM, MPI v2.1 F1); draws from tools/score/score.py --mpi2-ext",
            C3x="hindcast_all (track A) per chain values, T4 C3 arithmetic by domain; draws from tools/score/score.py --mpi2-ext",
            P3v2="fixes/bakuzis_v2/release/bakuzis_scores.csv (score_v2, R5c rows excluded)",
            P4v2="rerun/release/harvest_response.csv with fixes/release/c3_cbm_gated_randsort.csv (cbm_gated), fixes/c2/runA (cbm_af seeded), "
                 "fixes/release/c1_acd141_site.csv (acd_v141site), mpi2/scen (recalibrated arms)")


def pts(S, zero=0.50):
    return 100.0 * np.maximum(0.0, 1.0 - (np.exp(np.asarray(S, float)) - 1.0) / zero)


# ---------------------------------------------------------------------------------------------------- inputs
def bakuzis(path):
    b = pd.read_csv(path)
    b["total"] = b.groups_evaluated + b.groups_not_evaluated; b["passed"] = b.groups_evaluated - b.groups_flagged
    out = {}
    for (e, a), g in b.groupby(["engine", "arm"]):
        r5c = g.relation.str.startswith("R5c"); r5 = g.relation.str.startswith("R5") & ~r5c
        for mode, h in (("noR5", g[~r5 & ~r5c]), ("R5", g[~r5c]), ("R5c", g[~r5])):
            ev = h.groups_evaluated.sum()
            out[(e, a, mode)] = dict(realism=h.passed.sum() / ev if ev else np.nan, coverage=ev / h.total.sum(), evaluated=int(ev),
                                     passed=int(h.passed.sum()), total=int(h.total.sum()))
    return out


def hv_from(h):
    """composite.harvest arithmetic on a harvest_response style table"""
    out = {}
    for (e, a), g in h.groupby(["engine", "arm"]):
        g = g.set_index("scenario").reindex(list(SCEN))
        for y in (2050, 2075):
            rem = g[f"cum_removals_{y}_TgC"].values; ag = g[f"ag_live_{y}_TgC"].values; ok = np.isfinite(rem) & np.isfinite(ag)
            rho = C.spearman(rem[ok], ag[ok]) if ok.sum() >= 4 else np.nan
            out[(e, a, y)] = dict(rho=rho, n=int(ok.sum()), dc_bfm=float(g.loc["bau_fia_matched", f"c_change_per_removed_{y}"]))
    return out


def af_rows(d):
    """cbm_af scenario rows from run folders (rerun_tables.py cbm_af block arithmetic): ag_live and cumulative removals, Tg C"""
    out = {}
    for mid in SCEN:
        P = pd.read_csv(Path(d) / mid / "pools.csv"); H = pd.read_csv(Path(d) / mid / "harvest.csv")
        P["year"] = 2006 + P.timestep; H["year"] = 2006 + H.timestep
        ag = {y: float(P[P.year == y][AGP].sum(axis=1).iloc[0]) / 1e6 for y in (2025, 2050, 2075)}
        per = pd.Series({int(y): v for y, v in zip(H.year, H.ag_removed_tC) if 2026 <= y <= 2075}, dtype=float).sort_index()
        out[mid] = dict(ag25=ag[2025], ag50=ag[2050], ag75=ag[2075], rem50=float(per[per.index <= 2050].sum()) * 1e-6,
                        rem75=float(per[per.index <= 2075].sum()) * 1e-6)
    return out


def grid_rows(dirs, arm):
    """tree list and FVS scenario rows (rerun_tables.py grid_engine and add_rem arithmetic): {scenario: ag50, ag75, rem50, rem75, ag25}"""
    out = {}
    for d in dirs:
        T = pd.read_csv(Path(d) / "trajectory.csv"); Rm = pd.read_csv(Path(d) / "scenario_removals.csv")
        for scen, g in T[(T.pool == "ag_live") & (T.arm == arm)].groupby("scenario"):
            g = g.set_index("year").value * CF
            r = Rm[(Rm.arm == arm) & (Rm.scenario == scen)]
            s = pd.Series({int(p.split("-")[1]): v for p, v in zip(r.period, r.removals_tg_yr)}, dtype=float).sort_index()
            five = len(s) > 1 and all(np.diff(s.index.values) == 5)
            cum = lambda y: float((s[s.index <= y] * (5 if five else 1)).sum()) * CF  # noqa: E731
            out.setdefault(scen, dict(ag25=float(g[2025]), ag50=float(g[2050]), ag75=float(g[2075]), rem50=cum(2050), rem75=cum(2075)))
    return out


def put_rows(h, eng, arm, rows):
    h = h[~((h.engine == eng) & (h.arm == arm))].copy(); add = []
    nh = rows["no_harvest"]
    for mid in SCEN:
        if mid not in rows:
            continue
        r = rows[mid]
        add.append(dict(engine=eng, arm=arm, scenario=mid, ag_live_2050_TgC=r["ag50"], ag_live_2075_TgC=r["ag75"],
                        cum_removals_2050_TgC=r["rem50"], cum_removals_2075_TgC=r["rem75"],
                        c_change_per_removed_2050=(nh["ag50"] - r["ag50"]) / r["rem50"] if r["rem50"] > 0 else np.nan,
                        c_change_per_removed_2075=(nh["ag75"] - r["ag75"]) / r["rem75"] if r["rem75"] > 0 else np.nan,
                        note="recomputed (MPI v2)"))
    return pd.concat([h, pd.DataFrame(add)], ignore_index=True)


def harvest_v2(cfg, rep):
    h0 = pd.read_csv(R / "rerun/release/harvest_response.csv"); h = h0.copy()
    # cbm_gated randsort rows (track C fix C3)
    c3 = pd.read_csv(R / "fixes/release/c3_cbm_gated_randsort.csv")
    for mid in ("conservation", "intensive", "biomass"):
        rr = c3[(c3.scenario == mid) & (c3.version == "randsort")]
        m = (h.engine == "cbm_gated") & (h.scenario == mid)
        vals = dict(cum_removals_2050_TgC=rr.cum_ag_removed_2025_2050_TgC.dropna().iloc[0], cum_removals_2075_TgC=rr.cum_ag_removed_2025_2075_TgC.dropna().iloc[0],
                    ag_live_2050_TgC=rr.ag_live_2050_TgC.dropna().iloc[0], ag_live_2075_TgC=rr.ag_live_2075_TgC.dropna().iloc[0])
        for k, v in vals.items():
            h.loc[m, k] = float(v)
        nh = h[(h.engine == "cbm_gated") & (h.scenario == "no_harvest")].iloc[0]
        for y in (2050, 2075):
            h.loc[m, f"c_change_per_removed_{y}"] = (nh[f"ag_live_{y}_TgC"] - h.loc[m, f"ag_live_{y}_TgC"]) / h.loc[m, f"cum_removals_{y}_TgC"]
        h.loc[m, "note"] = "randsort rows (fixes/release/c3_cbm_gated_randsort.csv)"
    h_unseeded = h.copy()
    # cbm_af: check the arithmetic on the released unseeded runs, then the seeded runs (track C fix C2)
    un = af_rows(R / "rerun/cbm_af"); g = h0[h0.engine == "cbm_af"].set_index("scenario")
    rep.append(dict(check="cbm_af rows recomputed from rerun/cbm_af vs harvest_response.csv (max rel)", value=max(
        abs(un[m][k] / g.loc[m, c] - 1) for m in SCEN for k, c in (("ag50", "ag_live_2050_TgC"), ("ag75", "ag_live_2075_TgC"),
                                                                   ("rem50", "cum_removals_2050_TgC"), ("rem75", "cum_removals_2075_TgC")) if g.loc[m, c] > 0)))
    af = af_rows(R / "fixes/c2/runA"); h = put_rows(h, "cbm_af", "papa2023", af)
    # tree list grid arithmetic checked on the released rows
    for eng, arm, dirs in (("acd141", "acd_v141", [R / "rerun/acd141_c1/scenarios"]), ("osm", "segmented", [R / "rerun/osm_c1/scenarios"]),
                           ("fvs", "default", [R / "rerun/fvs/scenarios/raw", R / "rerun/fvs/bau_fia_matched_c1/raw"])):
        gr = grid_rows(dirs, arm); g = h0[(h0.engine == eng) & (h0.arm == arm)].set_index("scenario")
        rep.append(dict(check=f"grid rows recomputed vs harvest_response.csv, {eng} {arm} (max rel)", value=max(
            abs(gr[m][k] / g.loc[m, c] - 1) for m in SCEN for k, c in (("ag50", "ag_live_2050_TgC"), ("ag75", "ag_live_2075_TgC"),
                                                                       ("rem50", "cum_removals_2050_TgC"), ("rem75", "cum_removals_2075_TgC")) if g.loc[m, c] > 0)))
    # acd_v141site (track C fix C1, released run acd141site_c1)
    c1 = pd.read_csv(R / "fixes/release/c1_acd141_site.csv"); c1 = c1[c1.run == "acd141site_c1"]
    rows = {}
    for mid in SCEN:
        a_ = c1[(c1.section == "scenario_ag_live_TgC") & (c1.scenario == mid)].set_index("year").value_new.astype(float)
        a_.index = [str(int(float(x))) for x in a_.index]
        r_ = c1[(c1.section == "scenario_removals_TgC") & (c1.scenario == mid)].set_index("quantity").value_new.astype(float)
        rows[mid] = dict(ag25=float(a_["2025"]), ag50=float(a_["2050"]), ag75=float(a_["2075"]), rem50=float(r_["cum_removals_2025_2050_TgC"]),
                         rem75=float(r_["cum_removals_2025_2075_TgC"]))
    h = put_rows(h, "acd141", "acd_v141site", rows)
    # recalibrated arms (plan section 4), when both runs exist
    sc = cfg.get("scen", {})
    for key, v in sc.items():
        eng, arm = key.split("|")
        if all((Path(d) / "trajectory.csv").exists() for d in v["dirs"]):
            gr = grid_rows(v["dirs"], v["arm_in_runs"])
            if set(SCEN) <= set(gr):
                h = put_rows(h, eng, arm, gr)
    return h, h_unseeded, af



# ---------------------------------------------------------------------------------------------------- scoring
DEF = dict(weights=W, drop=None, p3mode="noR5", insample=False, p4_year=2075, p4_graded=False, p5_frozen=False, acd_sicond=False,
           nofol=False, c2var="a1", err_zero=0.50, p2_engines=None, rows=None, p3src=SRC2["P3v2"], p4src=SRC2["P4v2"],
           c1var=None, c3var=None, bk_extra=None)    # MPI v2.1 switches (tools/mpi21/mpi21.py); None = MPI v2


def score_all2(D, BK, HV, B, opt=None):
    o = dict(DEF); o.update(opt or {}); w = o["weights"]; z = o["err_zero"]; rows_ = o["rows"] or BASE + NEW
    rows, det = [], []
    for ea in rows_:
        eng, arm = ea; P = {}; note = []
        # P1
        v1c = (o["c1var"] or {}).get(ea, "primary")
        c1 = D.get((eng, arm, "C1", "no_foliage_correction" if v1c == "primary" else v1c + "_nofol")) if o["nofol"] else None
        c1 = c1 or D[(eng, arm, "C1", v1c)]
        c2 = D.get((eng, arm, "C2", o["c2var"]))
        use2 = c2 is not None and (o["insample"] or ea not in INSAMPLE)
        if use2:
            s_pt = (0.35 * c1[0] + 0.25 * c2[0]) / 0.60; s_bt = (0.35 * c1[1] + 0.25 * c2[1]) / 0.60; comp = "C1+C2"
        else:
            s_pt, s_bt, comp = c1[0], c1[1], "C1"
            if c2 is not None:
                note.append("P1 C2 in sample, excluded")
        a1 = use2 and o["c2var"] == "a1"; a1b = use2 and o["c2var"] == "a1b"
        P["P1"] = (pts(s_pt, z), pts(s_bt, z), s_pt, comp + ("" if c1[2] else " statewide") + (" (C2 gross by A1)" if a1 else "")
                   + (" (C2 gross by A1, net by A1b)" if a1b else "") + ("" if v1c == "primary" else f" (C1 {v1c})"),
                   SRC2["C1"] + ("; " + (SRC2["C2a1"] if a1 else SRC2["C2a1b"] if a1b else SRC2["C2"]) if use2 else ""))
        # P2
        var3 = "sicond" if (o["acd_sicond"] and ea == ("acd141", "acd_v141")) else (o["c3var"] or {}).get(ea, "primary")
        c3 = D.get((eng, arm, "C3", var3)) if (o["p2_engines"] is None or eng in o["p2_engines"]) else None
        if c3 is not None and (o["insample"] or ea not in INSAMPLE):
            P["P2"] = (pts(c3[0], z), pts(c3[1], z), c3[0], "C3 h10,h20" + ("" if eng == "fvs" else f" ({var3}, track A)"),
                       SRC2["C3"] if eng == "fvs" and arm != "default_growcal" else SRC2["C3x"])
        else:
            P["P2"] = None
            note.append("P2 C3 in sample, excluded" if c3 is not None else
                        ("P2 not run for this arm (plot site and thinning are not in the H1 runner)" if ea == ("acd141", "acd_v141site") else "P2 no hindcast runner"))
        # P3
        bk = BK_ARM.get(ea) or (o["bk_extra"] or {}).get(ea)
        if ea == ("acd141", "acd_v141") and o["acd_sicond"]:
            bk = ("acd141", "acd_v141_sicond")
        r = BK.get((bk[0], bk[1], o["p3mode"])) if bk else None
        if r and r["coverage"] >= C.P3_MIN_COV and np.isfinite(r["realism"]):
            v = 100.0 * r["realism"]; P["P3"] = (v, np.full(B, v), r["realism"], f"{bk[1]} cov {r['coverage']:.4f}", o["p3src"])
        else:
            P["P3"] = None
            note.append(f"P3 Bakuzis coverage {r['coverage']:.4f} < {C.P3_MIN_COV}" if r else ("P3 not run" if bk else "P3 no Bakuzis run for this arm"))
        # P4
        hv = HV.get((eng, arm, o["p4_year"]))
        if o["p4_graded"]:
            dc = (HV.get((eng, arm, 2075)) or {}).get("dc_bfm", np.nan)
            if np.isfinite(dc) and dc > 0:
                v = float(pts(abs(np.log(dc)))); P["P4"] = (v, np.full(B, v), dc, "graded: dC per unit removed 2075 vs 1.0", o["p4src"])
            else:
                P["P4"] = None; note.append("P4 no finite dC per unit removed")
        elif hv and np.isfinite(hv["rho"]):
            v = 100.0 * (1.0 - hv["rho"]) / 2.0; P["P4"] = (v, np.full(B, v), hv["rho"], f"rho {o['p4_year']}, n {hv['n']}", o["p4src"])
        else:
            P["P4"] = None; note.append("P4 scenarios not run for this arm" if ea in NEW else "P4 no removals (cannot harvest)")
        # P5
        k = (eng, arm, "C4", "primary") if o["p5_frozen"] else (eng, arm, "C4bfm", "primary")
        c4 = D.get(k)
        if c4 is not None and not (eng == "fia_curves" and not o["p5_frozen"] and not o.get("fia_curves_p5", False)):   # v2.3 track A switch, default off
            P["P5"] = (pts(c4[0], z), pts(c4[1], z), c4[0], ("frozen bau" if o["p5_frozen"] else "bau_fia_matched") + ("" if c4[2] else " statewide"),
                       SRC2["C4" if o["p5_frozen"] else "C4bfm"])
        else:
            P["P5"] = None
            note.append(("P5 scenarios not run for this arm" if not o["p5_frozen"] else "P5 no frozen bau for this arm") if ea in NEW
                        else "P5 no bau_fia_matched (cannot harvest)")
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
                                        "P4": "dC per unit removed" if o["p4_graded"] else "Spearman rho", "P5": "S mean |ln(index/FIA trend index)|"}[p],
                            typical_error=float(np.exp(P[p][2]) - 1) if P[p] and p in ("P1", "P2", "P5") else np.nan,
                            points=float(P[p][0]) if P[p] else np.nan, points_lo95=row[f"{p}_lo95"], points_hi95=row[f"{p}_hi95"],
                            basis=P[p][3] if P[p] else "", note="; ".join(n for n in note if n.startswith(p)), source=P[p][4] if P[p] else ""))
        lo, hi = (np.percentile(m_bt, [2.5, 97.5]) if ws else (np.nan, np.nan))
        row.update(coverage=cov, MPI=m_pt, MPI_lo95=lo, MPI_hi95=hi, pillars_evaluated=",".join(ev), notes="; ".join(note), _bt=m_bt)
        rows.append(row)
    T = pd.DataFrame(rows)
    T["tier"] = np.where(T.coverage >= C.TIER_COV - 1e-12, 1, 2)
    T["tier_label"] = np.where(T.tier == 1, "complete", "incomplete")
    T["grade"] = [C.grade(m) for m in T.MPI]
    base = np.array([(e, a) in set(BASE) for e, a in zip(T.engine, T.arm)])
    T["row_group"] = np.where(base, "v1 engine arm", "recalibrated / variant arm")
    T["rank_in_tier"] = np.nan; T["P_rank1"] = np.nan; T["rank_vs_base"] = np.nan; T["P_rank1_all_rows"] = np.nan
    for t in (1, 2):
        m = (T.tier == t) & T.MPI.notna() & base
        T.loc[m, "rank_in_tier"] = T.loc[m, "MPI"].rank(ascending=False, method="min")
        if m.sum():
            Sb = np.stack(T.loc[m, "_bt"].values, 1); win = np.nanargmax(Sb, 1)
            T.loc[m, "P_rank1"] = [(win == i).mean() for i in range(m.sum())]
        mn = (T.tier == t) & T.MPI.notna() & ~base
        for i in T.index[mn]:
            T.loc[i, "rank_vs_base"] = 1 + int((T.loc[m, "MPI"] > T.loc[i, "MPI"]).sum())
        ma = (T.tier == t) & T.MPI.notna()
        if mn.sum() and ma.sum():
            Sb = np.stack(T.loc[ma, "_bt"].values, 1); win = np.nanargmax(Sb, 1)
            T.loc[ma, "P_rank1_all_rows"] = [(win == i).mean() for i in range(ma.sum())]
    T["rank_all"] = np.nan
    T.loc[base, "rank_all"] = T.loc[base, "MPI"].rank(ascending=False, method="min")
    return T, pd.DataFrame(det)


V1_ALTS = [("headline", {}), ("equal_weights", dict(weights={p: 1.0 for p in PILLARS}))] + \
          [(f"drop_{p}", dict(drop=p)) for p in PILLARS] + \
          [("P3_R5_included", dict(r5=True)), ("in_sample_included", dict(insample=True)), ("P4_at_2050", dict(p4_year=2050)),
           ("P5_frozen_bau", dict(p5_frozen=True)), ("P3_acd141_sicond", dict(acd_sicond=True)), ("P1_no_foliage_correction", dict(nofol=True))]


def v1_check(D1, E1, D2, BK1, HV1, B):
    """this scorer in v1 mode (v1 rows, registered C2, P2 for fvs only, T6 Bakuzis, v1 harvest rows) on the v2 draws against
    composite.score_all on the v1 draws, for the v1 headline and every v1 alternative: largest absolute difference"""
    BKv1 = {(e, a, "R5" if r5 else "noR5"): v for (e, a, r5), v in BK1.items()}
    cols = ["P1", "P2", "P3", "P4", "P5", "P1_lo95", "P5_hi95", "coverage", "MPI", "MPI_lo95", "MPI_hi95", "rank_in_tier", "P_rank1"]
    out = {}
    for nm, op in V1_ALTS:
        A, _ = C.score_all(D1, E1, BK1, HV1, B, op)
        o2 = dict(rows=BASE, c2var="primary", p2_engines={"fvs"}, p3src=C.SRC["P3"], p4src=C.SRC["P4"]); o2.update({k: v for k, v in op.items() if k != "r5"})
        if op.get("r5"):
            o2["p3mode"] = "R5"
        M, _ = score_all2(D2, BKv1, HV1, B, o2)
        x = A[cols].values.astype(float); y = M[cols].values.astype(float)
        same_str = bool((A[["grade", "tier_label", "pillars_evaluated", "notes"]].values == M[["grade", "tier_label", "pillars_evaluated", "notes"]].values).all())
        out[nm] = dict(max_abs_diff=float(np.nanmax(np.abs(x - y))), nan_pattern_equal=bool((np.isnan(x) == np.isnan(y)).all()), strings_equal=same_str)
    return dict(alternatives=out, passed=all(v["max_abs_diff"] == 0.0 and v["nan_pattern_equal"] and v["strings_equal"] for v in out.values()))


def kt(a, b):
    return C.kendall_tau_b(a, b)


def run_v2(tag, cfg, work, rel):
    import score
    t0 = time.time()
    t4out = work / f"t4_{tag}"; npz = work / f"draws_{tag}.npz"
    score.main(["--out", str(t4out), "--dump-draws", str(npz), "--mpi2-ext", str(work / "ext_cfg.json")])
    D, E, Z = C.load_draws(npz); B = len(next(iter(D.values()))[1])
    rep = []
    HVt, HVt_un, af = harvest_v2(cfg, rep)
    HV = hv_from(HVt); HV_un = hv_from(HVt_un)
    BK = bakuzis(R / "fixes/bakuzis_v2/release/bakuzis_scores.csv")
    # cbm_af seeded P5 on the T4 FIA trend draws (statewide engine arithmetic of t4_hook)
    i_af = af["bau_fia_matched"]["ag50"] / af["bau_fia_matched"]["ag25"]
    IFp, IFb = Z["IF2050_pt"], Z["IF2050_bt"]; Kd = len(Z["domains"])
    D2 = dict(D); D2[("cbm_af", "papa2023", "C4bfm", "primary")] = (float(abs(np.log(i_af / IFp[Kd]))), np.abs(np.log(i_af / IFb[:, Kd])), False)
    H, det = score_all2(D2, BK, HV, B)
    rel.mkdir(parents=True, exist_ok=True)
    cols = ["row_group", "engine", "arm"] + [c for p in PILLARS for c in (p, f"{p}_lo95", f"{p}_hi95")] + \
        ["coverage", "MPI", "MPI_lo95", "MPI_hi95", "grade", "tier", "tier_label", "rank_in_tier", "P_rank1", "rank_vs_base", "P_rank1_all_rows",
         "pillars_evaluated", "notes"]
    Hs = H.assign(_g=(H.row_group != "v1 engine arm").astype(int)).sort_values(["_g", "tier", "MPI"], ascending=[True, True, False])
    Hs = Hs.assign(row_note=[ROWNOTE.get((e, a), "") for e, a in zip(Hs.engine, Hs.arm)])
    Hs[cols + ["row_note"]].to_csv(rel / "mpi2_scores.csv", index=False, float_format="%.6g")
    # pillar details
    extra = []
    for (e, a, mode), v in sorted(BK.items()):
        extra.append(dict(engine=e, arm=a, pillar="P3", pillar_name="Biological realism (Bakuzis arm, score_v2)", evaluated=v["coverage"] >= C.P3_MIN_COV,
                          input_value=v["realism"], input_kind="realism share passed", points=100 * v["realism"],
                          basis=f"{ {'noR5': 'R5 and R5c excluded (headline)', 'R5': 'R5 included', 'R5c': 'R5c in place of R5'}[mode]}; evaluated {v['evaluated']} of "
                                f"{v['total']}, passed {v['passed']}, coverage {v['coverage']:.4f}", source=SRC2["P3v2"]))
    for (e, a, y), v in sorted(HV.items()):
        r_ = HVt[(HVt.engine == e) & (HVt.arm == a)].set_index("scenario")
        extra.append(dict(engine=e, arm=a, pillar="P4", pillar_name=f"Harvest sensitivity {y}", evaluated=np.isfinite(v["rho"]),
                          input_value=v["rho"], input_kind="Spearman rho", points=100 * (1 - v["rho"]) / 2 if np.isfinite(v["rho"]) else np.nan,
                          basis=f"dC per unit removed, bau_fia_matched vs no_harvest, {y}: {v['dc_bfm']:.4g}; removals {y} by scenario "
                                + ", ".join(f"{s} {r_.loc[s, f'cum_removals_{y}_TgC']:.4g}" for s in SCEN if s in r_.index)
                                + "; ag_live " + ", ".join(f"{s} {r_.loc[s, f'ag_live_{y}_TgC']:.4g}" for s in SCEN if s in r_.index),
                          source=SRC2["P4v2"]))
    bfm = pd.read_csv(str(npz).replace(".npz", "_bfm_by_domain.csv"))
    for r in bfm.itertuples():
        extra.append(dict(engine=r.engine, arm=r.arm, pillar="P5", pillar_name="Projection plausibility by domain", domain=r.domain_label,
                          evaluated=True, input_value=r.e, input_kind="ln(index/FIA trend index)", points=np.nan,
                          basis=f"bau_fia_matched 2050 index {r.index_model:.5g} (95% {r.index_lo95:.4g} to {r.index_hi95:.4g}); FIA trend index "
                                f"{r.index_fia_trend:.5g}; area weight {r.area_weight:.4g}" + ("; superseded by the seeded run (headline)" if r.engine == "cbm_af" else ""),
                          source=r.source))
    extra.append(dict(engine="cbm_af", arm="papa2023", pillar="P5", pillar_name="Projection plausibility, seeded run (headline)", domain="statewide",
                      evaluated=True, input_value=float(np.log(i_af / IFp[Kd])), input_kind="ln(index/FIA trend index)", points=np.nan,
                      basis=f"bau_fia_matched 2050 index {i_af:.5g} (seeded, 2050 {af['bau_fia_matched']['ag50']:.6g} over 2025 {af['bau_fia_matched']['ag25']:.6g} Tg C); "
                            f"FIA trend index {IFp[Kd]:.5g}", source="fixes/c2/runA/bau_fia_matched/pools.csv"))
    pd.concat([det.assign(domain="", variant="headline"), pd.DataFrame(extra).assign(variant="detail")], ignore_index=True)\
        .to_csv(rel / "pillar_details.csv", index=False, float_format="%.6g")
    # sensitivities
    alts = [("headline", {}, D2, BK, HV), ("R5c_in_place_of_R5", dict(p3mode="R5c"), D2, BK, HV),
            ("registered_C2_gross", dict(c2var="primary"), D2, BK, HV), ("equal_weights", dict(weights={p: 1.0 for p in PILLARS}), D2, BK, HV),
            ("accuracy_floor_100pct", dict(err_zero=1.00), D2, BK, HV), ("graded_harvest_response", dict(p4_graded=True), D2, BK, HV)] + \
           [(f"drop_{p}", dict(drop=p), D2, BK, HV) for p in PILLARS] + \
           [("in_sample_included", dict(insample=True), D2, BK, HV), ("P4_at_2050", dict(p4_year=2050), D2, BK, HV),
            ("P5_frozen_bau", dict(p5_frozen=True), D2, BK, HV), ("acd141_sicond_P2_P3", dict(acd_sicond=True), D2, BK, HV),
            ("P1_no_foliage_correction", dict(nofol=True), D2, BK, HV), ("cbm_af_released_unseeded", {}, D, BK, HV_un)]
    S = []; Hm = H.set_index(["engine", "arm"]).MPI
    bidx = pd.MultiIndex.from_tuples(BASE); t1 = H[(H.tier == 1) & (H.row_group == "v1 engine arm")].set_index(["engine", "arm"]).index
    for nm, op, Dx, BKx, HVx in alts:
        A, _ = score_all2(Dx, BKx, HVx, B, op); Am = A.set_index(["engine", "arm"]).MPI
        tb = kt(Hm.reindex(bidx).values, Am.reindex(bidx).values); ta = kt(Hm.values, Am.reindex(Hm.index).values)
        tt = kt(Hm.reindex(t1).values, Am.reindex(t1).values)
        for r in A.itertuples():
            S.append(dict(alternative=nm, row_group=r.row_group, engine=r.engine, arm=r.arm, MPI=r.MPI, MPI_lo95=r.MPI_lo95, MPI_hi95=r.MPI_hi95,
                          coverage=r.coverage, tier=r.tier, grade=r.grade, rank_in_tier=r.rank_in_tier, rank_all=r.rank_all, P_rank1=r.P_rank1,
                          rank_vs_base=r.rank_vs_base, kendall_tau_v1_rows=tb, kendall_tau_all_rows=ta, kendall_tau_tier1_v1_rows=tt))
    pd.DataFrame(S).to_csv(rel / "sensitivity.csv", index=False, float_format="%.6g")
    # A1 table and reproduction rows from the hook (aggregates)
    exf = Path(str(npz).replace(".npz", "_mpi2_extra.json")); ex = json.loads(exf.read_text()) if exf.exists() else {}
    A1 = pd.DataFrame(ex.get("a1", []))
    if len(A1):
        piv = A1.pivot_table(index=["engine", "arm"], columns="observed", values=["ratio", "ratio_lo95", "ratio_hi95", "observed_gross_mgha"], aggfunc="first")
        piv.columns = [f"{a}|{b}" for a, b in piv.columns]
        A1o = A1[A1.observed == "registered pair rule gross"][["engine", "arm", "pairs", "model_gross_mgha", "source"]].merge(
            A1[A1.observed == "A1 GRM gross"][["engine", "arm", "pairs_fallback"]], on=["engine", "arm"], how="right")
        A1o = A1o.merge(piv.reset_index(), on=["engine", "arm"])
        A1o["in_sample"] = [(e, a) in MORTCAL for e, a in zip(A1o.engine, A1o.arm)]
        A1o.to_csv(rel / "a1_pairs.csv", index=False, float_format="%.6g")
    # v1 to v2 change table
    # exact v1 values: this scorer in v1 mode on the same draws (equal to composite.score_all, acceptance a); the v1 release CSV is
    # rounded to 6 significant digits, so it is only compared at that precision
    H1v, _ = score_all2(D, {(e, a, "R5" if r5 else "noR5"): v for (e, a, r5), v in C.bakuzis().items()}, C.harvest(), B,
                        dict(rows=BASE, c2var="primary", p2_engines={"fvs"}, p3src=C.SRC["P3"], p4src=C.SRC["P4"]))
    v1 = H1v.set_index(["engine", "arm"])
    v1csv = pd.read_csv(R / "composite/release/mpi_scores.csv").set_index(["engine", "arm"])
    rep.append(dict(check="v1 mode MPI vs composite/release/mpi_scores.csv (max abs, 6 significant digit file)",
                    value=float((v1.MPI - v1csv.MPI.reindex(v1.index)).abs().max())))
    reason = {"P1": "C2 observed gross by amendment A1 (GRM accounting)", "P2": "P2 now evaluated from the track A hindcast",
              "P3": "Bakuzis score_v2 table", "P4": {"cbm_gated": "randsort rows replace the superseded_sort3 frozen rows",
                                                     "cbm_af": "seeded cbm_af runs (track C) replace the unseeded T5 rows"},
              "P5": {"cbm_af": "seeded cbm_af bau_fia_matched run"}}
    CH = []
    for r in H[H.row_group == "v1 engine arm"].itertuples():
        o = v1.loc[(r.engine, r.arm)]; why = []
        for p in PILLARS:
            a_, b_ = o[p], getattr(r, p)
            if (np.isfinite(a_) != np.isfinite(b_)) or (np.isfinite(a_) and abs(a_ - b_) > 1e-9):
                rs = reason[p] if isinstance(reason[p], str) else reason[p].get(r.engine, "")
                why.append(f"{p} {'n.e.' if not np.isfinite(a_) else f'{a_:.1f}'} to {'n.e.' if not np.isfinite(b_) else f'{b_:.1f}'}: {rs}")
        CH.append(dict(engine=r.engine, arm=r.arm, **{f"{p}_v1": o[p] for p in PILLARS}, **{f"{p}_v2": getattr(r, p) for p in PILLARS},
                       coverage_v1=o.coverage, coverage_v2=r.coverage, MPI_v1=o.MPI, MPI_v2=r.MPI, MPI_change=r.MPI - o.MPI,
                       grade_v1=o.grade, grade_v2=r.grade, tier_v1=o.tier, tier_v2=r.tier, rank_in_tier_v1=o.rank_in_tier, rank_in_tier_v2=r.rank_in_tier,
                       P_rank1_v1=o.P_rank1, P_rank1_v2=r.P_rank1, reasons="; ".join(why) if why else "no pillar change"))
    for r in H[H.row_group != "v1 engine arm"].itertuples():
        CH.append(dict(engine=r.engine, arm=r.arm, **{f"{p}_v2": getattr(r, p) for p in PILLARS}, coverage_v2=r.coverage, MPI_v2=r.MPI,
                       grade_v2=r.grade, tier_v2=r.tier, reasons="new labelled row: " + ROWNOTE[(r.engine, r.arm)]))
    pd.DataFrame(CH).to_csv(rel / "v1_v2_changes.csv", index=False, float_format="%.6g")
    acc = dict(tag=tag, draws=B, wall_s=round(time.time() - t0, 1), rows_checks=rep, hook_repro=ex.get("repro", []),
               a1_pairs_fallback=ex.get("a1_pairs_fallback"))
    return H, D, E, Z, acc, npz


def main(cfgp):
    cfg = json.loads(Path(cfgp).read_text())
    work = R / "mpi2/work"; rel = R / "mpi2/release"
    work.mkdir(parents=True, exist_ok=True); os.chmod(work, 0o700); rel.mkdir(parents=True, exist_ok=True)
    (work / "ext_cfg.json").write_text(json.dumps(cfg["ext"], indent=1))
    acc = {}
    # (a1) v1 pipeline unchanged on the current code: byte identical release
    v1rel = work / "v1_rel"; Hv1, acc_v1 = C.run("v1", v1rel, work)
    acc["a_v1_release_byte_identical"] = {f: filecmp.cmp(v1rel / f, R / "composite/release" / f, shallow=False)
                                          for f in ("mpi_scores.csv", "pillar_details.csv", "weight_sensitivity.csv", "nondeterminism.csv")}
    acc["a_v1_release_byte_identical"]["passed"] = all(acc["a_v1_release_byte_identical"].values())
    acc["a_v1_t4_components"] = acc_v1["a_component_reproduction"]; acc["a_v1_t4_release_byte_identical"] = acc_v1["a_t4_release_byte_identical"]["passed"]
    # v2 twice
    out = {}
    for tag in ("a", "b"):
        relt = rel if tag == "a" else work / "rel_b"
        H, D, E, Z, a_, npz = run_v2(tag, cfg, work, relt); out[tag] = (H, a_, npz)
    # (a2) hook leaves every v1 draw unchanged; (a3) this scorer in v1 mode equals composite.score_all
    z1, z2 = np.load(work / "draws_v1.npz"), np.load(work / "draws_a.npz")
    acc["a_v1_draws_unchanged_by_hook"] = dict(v1_keys=len(z1.files), missing=[k for k in z1.files if k not in z2.files],
                                               differing=[k for k in z1.files if k in z2.files and not np.array_equal(z1[k], z2[k], equal_nan=z1[k].dtype.kind == "f")])
    acc["a_v1_draws_unchanged_by_hook"]["passed"] = not acc["a_v1_draws_unchanged_by_hook"]["missing"] and not acc["a_v1_draws_unchanged_by_hook"]["differing"]
    D1, E1, _ = C.load_draws(work / "draws_v1.npz"); D2, _, _ = C.load_draws(work / "draws_a.npz")
    acc["a_v2_scorer_in_v1_mode"] = v1_check(D1, E1, D2, C.bakuzis(), C.harvest(), len(next(iter(D1.values()))[1]))
    # (b) A1 reproduction of track D
    acc["b_a1_trackD"] = json.loads((R / "mpi2/plotlevel/a1/a1_acceptance.json").read_text())
    # (c) reproducible
    za, zb = np.load(work / "draws_a.npz"), np.load(work / "draws_b.npz")
    same = set(za.files) == set(zb.files) and all(np.array_equal(za[k], zb[k], equal_nan=za[k].dtype.kind == "f") for k in za.files)
    files = {f: filecmp.cmp(rel / f, work / "rel_b" / f, shallow=False) for f in
             ("mpi2_scores.csv", "pillar_details.csv", "sensitivity.csv", "a1_pairs.csv", "v1_v2_changes.csv")}
    acc["c_bootstrap_reproducible"] = dict(draws_identical=bool(same), files_identical=files, passed=bool(same and all(files.values())))
    # P3 inputs: score_v2 against T6 for the v1 arms (R5 included and excluded)
    b1, b2 = C.bakuzis(), bakuzis(R / "fixes/bakuzis_v2/release/bakuzis_scores.csv")
    acc["d_bakuzis_v2_vs_t6"] = {f"{e}/{a}/{'R5' if r5 else 'noR5'}": dict(t6=v["realism"], v2=b2[(e, a, 'R5' if r5 else 'noR5')]["realism"],
                                                                          t6_cov=v["coverage"], v2_cov=b2[(e, a, 'R5' if r5 else 'noR5')]["coverage"])
                                 for (e, a, r5), v in b1.items() if (e, a, 'R5' if r5 else 'noR5') in b2}
    import score
    acc["e_leak_scan"] = score.leak_scan(rel, R, (__import__("os").environ.get("PME_HOME", __import__("os").path.expanduser("~/perseus_me")) + "/pairs"))
    acc["run_a"] = out["a"][1]
    (rel / "acceptance.json").write_text(json.dumps(acc, indent=1, default=float))
    pd.set_option("display.width", 250)
    print(json.dumps({k: v for k, v in acc.items() if k not in ("d_bakuzis_v2_vs_t6", "run_a")}, indent=1, default=float)[:6000])
    print(json.dumps(acc["run_a"], indent=1, default=float)[:6000])
    H = out["a"][0]
    print(H.drop(columns=["_bt"]).to_string(float_format=lambda v: f"{v:.4g}"))


if __name__ == "__main__":
    main(sys.argv[1])
