"""Shared core of the tree list engines OSM (engines/osm) and AcadianGY 14.1 (engines/acd141).

PERSEUS-ME engines addendum (docs/PERSEUS_ME_ENGINES_ADDENDUM.md). Both engines start from the same frame as the FVS
engine (engines/fvs/run_gate.py build_frame: forest conditions of the AOI's current evaluation with their live trees of
DIA >= 1 in), use the same harvest schedules (engines/fvs/run_scenarios.py owner_regime and harvest_years, copied there
from the study runner; the PERSEUS rule slot assignment of run_scenarios.py), and the same biomass currency (each FIA
tree keeps its own NSVB DRYBIO_AG b0, scaled by the emulator f(D, H) / f(D0, H0) of run_gate.emulator; recruits are
valued with the absolute emulator of sprout_diag.fit_abs). This module holds the parts both engines share: stand
records, schedules, biomass accounting of a projected record table, design based totals and the contract outputs.

A projector returns, per stand and management, one record table per 5 year offset k = 0..10 with columns
rid (persistent record id), S (stems ha-1 before any cut at k), C (stems ha-1 cut at k), D (cm), H (m); and a map
rid -> (origin, spcd) where origin is the index of the stand's FIA tree (0..m-1) or -1 for a recruit.
"""
import json, os, sys
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
sys.path.insert(0, str(ROOT / "engines" / "fvs"))
from fiaest import Design  # noqa: E402
import run_gate as G  # noqa: E402
import run_scenarios as RS  # noqa: E402
import sprout_diag as SD  # noqa: E402
import counts as CNT  # noqa: E402
import fia_matched as FM  # noqa: E402

HA = 2.4710538          # acres per hectare (run_gate.AC_HA)
LB2TG, LBAC2MGHA = G.LB2TG, G.LBAC2MGHA
DENSE, CYLEN = 200.0, 5
DMIN = 2.54             # cm, FIA 1.0 in threshold: recruits count in ag_live from this diameter
MGMT = ["no_harvest", "conservation", "bau", "intensive", "biomass"]


def md5(p):
    return G.md5(p)


# ---- frame and stands ---------------------------------------------------------------------------------------------------
def frame(inv, aoi, H, seed, meta):
    """the FVS engine's frame (same conditions, tree lists, plot weights, emulator fits), plus per state absolute fits"""
    F = G.build_frame(Path(inv), aoi, H, 0, seed, meta)
    for st, d in F["states"].items():
        d["coef_abs"] = SD.fit_abs(pd.concat(list(d["tg"].values())))
    return F


def stands(F, extra=None):
    """one record per condition: ids, design keys and the FIA tree list (arrays). extra(r) adds engine attributes."""
    out = []
    for st, d in F["states"].items():
        for r in d["cd"].itertuples():
            t = d["tg"][r.stand_id]
            trt = [getattr(r, c, np.nan) for c in ("TRTCD1", "TRTCD2", "TRTCD3")]
            s = dict(stand_id=r.stand_id, STATE=st, PLT_CN=r.PLT_CN, inv_year=int(r.INVYR),
                     condprop=float(r.CONDPROP_UNADJ), cadj=float(r.cadj),
                     elev_ft=float(r.ELEV) if pd.notna(r.ELEV) else np.nan,
                     managed0=bool(any(pd.notna(x) and int(x) == 10 for x in trt)),
                     spcd=t.SPCD.astype(int).values, dia=t.DIA.astype(float).values, ht=t.HT.astype(float).values,
                     tpa=t.tpa_stand.astype(float).values, w=t.w.astype(float).values, b0=t.DRYBIO_AG.astype(float).values)
            if extra:
                s.update(extra(r))
            out.append(s)
    return out


# ---- schedules ------------------------------------------------------------------------------------------------------------
def schedules(F, sc, mgmt, fia_root, perseus=None, perseus_seed=20261102, min_n=30, meta=None, fia=None):
    """{stand_id: {mid: dict(entries=[offsets < horizon], fraction=f, y50=bool)}}; the regime and PERSEUS slot rules of
    engines/fvs/run_scenarios.py, unchanged (entries snap to the 5 year grid; an entry at the horizon is not executed)"""
    m = sc["meta"]; horizon, step = int(m["horizon_years"]), int(m["step_years"])
    regimes = {k: v for k, v in sc["owner_regimes"].items() if isinstance(v, dict)}; rule = sc["regime_scaling_rule"]
    mg = {x["id"]: x for x in sc["management"]}
    reg = {}
    for st, d in F["states"].items():
        oc = pd.read_csv(Path(os.path.expanduser(fia_root)) / f"{st}_COND.csv", usecols=["PLT_CN", "CONDID", "OWNGRPCD"],
                         dtype={"PLT_CN": str})
        cd = d["cd"].merge(oc, on=["PLT_CN", "CONDID"], how="left")
        for sid, g in zip(cd.stand_id, cd.OWNGRPCD):
            reg[sid] = RS.owner_regime(g)
        if meta is not None:
            meta.setdefault("owner_regime_conditions", {})[st] = CNT.suppress_counts(
                pd.Series([reg[s] for s in cd.stand_id]).value_counts().to_dict(), min_n)
    out = {s: {} for s in reg}
    plan = {}
    for mid in mgmt:
        for sid, rg in reg.items():
            offs, f, note = RS.harvest_years(mg[mid], regimes, rule, rg, horizon)
            out[sid][mid] = dict(entries=[y for y in offs if y < horizon], fraction=f, y50=horizon in offs)
            plan.setdefault(mid, {})[rg] = dict(scheduled=offs, executed=[y for y in offs if y < horizon], fraction=f, note=note)
    if perseus:
        rate, rem = perseus
        nslot = int(round(1.0 / rate)); ids = sorted(F["S"].stand_id)
        perm = np.random.default_rng(perseus_seed).permutation(len(ids))
        for i, sid in enumerate(ids):
            off = step * (1 + int(perm[i]) % nslot)
            out[sid]["perseus_rule"] = dict(entries=[off] if off < horizon else [], fraction=rem, y50=off >= horizon)
        plan["perseus_rule"] = dict(rate_per_period=rate, removal=rem, slots=nslot, seed=perseus_seed,
                                    schedule="stand rank r (seeded permutation of sorted stand ids) cut at offset 5 (1 + r mod slots); "
                                             "identical to engines/fvs/run_scenarios.py --perseus-rule")
    if fia:   # Amendment 3 bau_fia_matched (engines/fvs/fia_matched.py): the FVS schedule, one k_r for this engine
        sol = FM.solve(F, fia["aoi"], fia["inv"], reg, sc, fia["target_ha_yr"], horizon, step, fia.get("seed", FM.SEED), fia.get("ka"))
        for sid, rg in reg.items():
            offs, f = FM.stand_schedule(sol, sid, rg, fia["kr"], step)
            out[sid]["bau_fia_matched"] = dict(entries=[y for y in offs if y < horizon], fraction=f, y50=horizon in offs)
        plan["bau_fia_matched"] = FM.summary(sol, fia["kr"])
        fia["solution"] = sol
    if meta is not None:
        meta["harvest_plan_by_regime"] = plan
    return out


# ---- biomass accounting ---------------------------------------------------------------------------------------------------
class Valuer:
    """biomass (lb per tree) of records of one stand: FIA trees by the ratio emulator from their own b0 at the engine's
    year 0 size; recruits by the absolute emulator, zero below 2.54 cm"""

    def __init__(self, s, coef, coef_abs, D0, H0):
        self.b0 = s["b0"]; sp = s["spcd"]
        key = [x if x in coef else (-1 if x < 300 else -2) for x in sp]
        self.bb = np.array([coef[k][0] for k in key]); self.cc = np.array([coef[k][1] for k in key])
        self.D0, self.H0 = np.asarray(D0, float), np.asarray(H0, float)
        self.ca = coef_abs

    def __call__(self, origin, spcd, D, H):
        origin = np.asarray(origin, dtype=int); D = np.asarray(D, float); H = np.maximum(np.asarray(H, float), 0.1)
        B = np.zeros(len(D))
        o = origin >= 0
        if o.any():
            i = origin[o]
            B[o] = self.b0[i] * np.exp(self.bb[i] * (np.log(D[o]) - np.log(self.D0[i]))
                                       + self.cc[i] * (np.log(H[o]) - np.log(np.maximum(self.H0[i], 0.1))))
        r = (~o) & (D >= DMIN)
        if r.any():
            for j in np.where(r)[0]:
                k = int(spcd[j]); k = k if k in self.ca else (-1 if k < 300 else -2)
                a, b, c = self.ca[k]
                B[j] = np.exp(a + b * np.log(D[j] / 2.54) + c * np.log(H[j] / 0.3048))
        return B


def weights(s, origin):
    """plot level expansion per stems ha-1 of a record: FIA trees w / S0 (their own plot size adjustment, as FVS's
    w / T0), recruits CONDPROP x condition adjustment (the condition area basis)"""
    origin = np.asarray(origin, dtype=int)
    S0 = s["tpa"] * HA
    rec = s["condprop"] * s["cadj"] / HA
    return np.where(origin >= 0, s["w"][np.maximum(origin, 0)] / S0[np.maximum(origin, 0)], rec)


def year0_size(s, tab0):
    """D0, H0 of each FIA tree from the engine's year 0 table (stems weighted over sub-records of its rid)"""
    t = tab0[tab0.origin >= 0]
    g = t.assign(SD=t.S * t.D, SH=t.S * t.H).groupby("origin")[["S", "SD", "SH"]].sum()
    m = len(s["b0"])
    D0 = np.full(m, np.nan); H0 = np.full(m, np.nan)
    D0[g.index.values] = (g.SD / g.S).values; H0[g.index.values] = (g.SH / g.S).values
    return D0, H0


def series(s, tabs, val):
    """ag (after any cut at k) and removals at each offset k, lb plot level"""
    ag, rm = [], []
    for t in tabs:
        w = weights(s, t.origin.values); B = val(t.origin.values, t.spcd.values, t.D.values, t.H.values)
        ag.append(float((w * (t.S.values - t.C.values) * B).sum())); rm.append(float((w * t.C.values * B).sum()))
    return ag, rm


def gate_cycles(s, tabs, val, ncyc=2):
    """per cycle components of one stand (no harvest tables): stock, survivor growth (with ingrowth for records that
    held no biomass at the start), growth of dying trees to the midpoint, mortality at the midpoint and at the start"""
    res = []
    for k in range(1, ncyc + 1):
        a, b = tabs[k - 1], tabs[k]
        def agg(t):
            w = weights(s, t.origin.values); B = val(t.origin.values, t.spcd.values, t.D.values, t.H.values)
            x = pd.DataFrame(dict(rid=t.rid.values, S=t.S.values, SB=t.S.values * B, w=w))
            return x.groupby("rid").agg(S=("S", "sum"), SB=("SB", "sum"), w=("w", "first"))
        A, Bt = agg(a), agg(b)
        X = A.join(Bt, how="outer", lsuffix="_a", rsuffix="_b").fillna({"S_a": 0.0, "SB_a": 0.0, "S_b": 0.0, "SB_b": 0.0})
        X["w"] = X.w_a.fillna(X.w_b)
        Ba = np.where(X.S_a > 0, X.SB_a / X.S_a.where(X.S_a > 0, 1.0), 0.0)
        Bb = np.where(X.S_b > 0, X.SB_b / X.S_b.where(X.S_b > 0, 1.0), Ba)
        dead = np.maximum(X.S_a.values - X.S_b.values, 0.0)
        bmid = np.sqrt(Ba * Bb)
        surv = X.SB_b.values - X.S_b.values * Ba
        ing = np.where(Ba <= 0, X.SB_b.values, 0.0)
        w = X.w.values
        res.append(dict(year=CYLEN * k, stock=float((w * X.SB_b).sum()), surv_growth=float((w * surv).sum()),
                        ingrowth=float((w * ing).sum()), mort_dying_tree=float((w * dead * bmid).sum()),
                        mort_at_start=float((w * dead * Ba).sum()), gross=float((w * (surv + dead * (bmid - Ba))).sum()),
                        n_gain=int(((X.S_b.values > X.S_a.values * (1 + 1e-9)) & (X.S_a.values > 0)).sum())))
    return res


def stand_result(s, tabs_by_mgmt, val, sched, ncyc_gate=2):
    """per stand result: stock0, dens0, gate cycles from no_harvest, per management ag/rm series and the y50 fraction"""
    nh = tabs_by_mgmt["no_harvest"]
    out = dict(stand=s["stand_id"], ok=True, note="")
    out["stock0"] = float((s["w"] * s["b0"]).sum())
    out["dens0"] = float((s["tpa"] * s["b0"]).sum() * LBAC2MGHA)
    ag0 = series(s, nh[:1], val)[0][0]
    out["stock0_engine"] = ag0
    out["gate"] = gate_cycles(s, nh, val, ncyc_gate)
    out["mgmt"] = {}
    for mid, tabs in tabs_by_mgmt.items():
        if mid.startswith("_"):
            continue
        ag, rm = series(s, tabs, val)
        sc = sched.get(mid, dict(entries=[], fraction=0.0, y50=False))
        out["mgmt"][mid] = dict(ag=ag, rm=rm, y50f=sc["fraction"] if sc["y50"] else 0.0)
    if "_continuous" in tabs_by_mgmt:
        c = tabs_by_mgmt["_continuous"]
        out["gate_continuous"] = gate_cycles(s, c, val, ncyc_gate)
        out["continuous_ag"] = series(s, c, val)[0]
    return out


# ---- totals and outputs ---------------------------------------------------------------------------------------------------
def gate_rows(R, F, aoi, inv, engine, arm, run_id, key="gate", ncyc=2, ingrowth_note=""):
    """gate_components rows (run_gate.main arithmetic) from per stand results R"""
    Y = ncyc * CYLEN
    P = []
    for r in R:
        if not r["ok"] or key not in r:
            continue
        for x in r[key]:
            P.append(dict(stand=r["stand"], year=x["year"], stock=x["stock"], gross=x["gross"], mort=x["mort_dying_tree"],
                          mort0=x["mort_at_start"], ingr=x["ingrowth"], surv=x["surv_growth"], dens0=r["dens0"], stock0=r["stock0"]))
    P = pd.DataFrame(P).merge(F["S"][["stand_id", "PLT_CN", "STATE", "CONDPROP_UNADJ", "cadj"]], left_on="stand", right_on="stand_id")
    Gt = dict(stock0=0.0, stock10=0.0, gross=0.0, mort=0.0, mort0=0.0, ingr=0.0, surv=0.0, dnum=0.0, dden=0.0, n=0)
    scales = {}
    for st in aoi["states"]:
        des = Design(inv, aoi["evalids"][st]["current"]); Ps = P[P.STATE == st]; p5 = Ps[Ps.year == CYLEN]
        Tf = des.total(F["states"][st]["frame_stock"])[0]; Tr = des.total(p5.groupby("PLT_CN").stock0.sum())[0]
        sc = Tf / Tr if Tr else np.nan; scales[st] = sc
        Gt["stock0"] += Tf; Gt["stock10"] += sc * des.total(Ps[Ps.year == Y].groupby("PLT_CN").stock.sum())[0]
        for c in ("gross", "mort", "mort0", "ingr", "surv"):
            Gt[c] += sc * des.total(Ps.groupby("PLT_CN")[c].sum())[0] / Y
        dz = p5[p5.dens0 >= DENSE]
        Gt["dnum"] += des.total(Ps[Ps.stand.isin(dz.stand)].groupby("PLT_CN").gross.sum() / Y)[0]
        Gt["dden"] += des.total((dz.CONDPROP_UNADJ * dz.cadj).groupby(dz.PLT_CN).sum())[0]
        Gt["n"] += int(p5.stand.nunique())
    net = Gt["gross"] - Gt["mort"]
    rows = []

    def row(q, val, unit, defn, y0, y1, note=""):
        rows.append(dict(aoi_id=aoi["aoi_id"], engine=engine, arm=arm, run_id=run_id, config_md5=aoi["config_md5"], quantity=q,
                         definition=defn, year_start=y0, year_end=y1, value=val, unit=unit, foliage_included=False, n_units=Gt["n"],
                         note=note))
    row("stock", Gt["stock0"] * LB2TG, "Tg dry biomass", "ag_live", 0, 0, "FIA NSVB DRYBIO_AG of the initial tree list")
    row("gross_growth", Gt["gross"] * LB2TG, "Tg dry biomass yr-1", "survivor_growth_plus_dying_tree_growth_to_midpoint_plus_ingrowth",
        0, Y, ingrowth_note)
    row("mortality", Gt["mort"] * LB2TG, "Tg dry biomass yr-1", "dying_tree", 0, Y, "trees that die, valued at the cycle midpoint")
    row("mortality", Gt["mort0"] * LB2TG, "Tg dry biomass yr-1", "dying_tree_at_start", 0, Y, "start of cycle biomass")
    row("net_growth", net * LB2TG, "Tg dry biomass yr-1", "gross_minus_dying_tree", 0, Y)
    row("removals", 0.0, "Tg dry biomass yr-1", "no_harvest_gate_run", 0, Y)
    row("dense_gross_growth_rate", Gt["dnum"] / Gt["dden"] * LBAC2MGHA if Gt["dden"] else np.nan, "Mg dry biomass ha-1 yr-1",
        "stands >= 200 Mg/ha at start", 0, Y)
    row("net_closure", ((Gt["stock10"] - Gt["stock0"]) / Y - net) * LB2TG, "Tg dry biomass yr-1", "stock change minus net growth, about 0", 0, Y)
    row("diag_ingrowth", Gt["ingr"] * LB2TG, "Tg dry biomass yr-1", "recruits reaching 2.54 cm (part of gross_growth)", 0, Y)
    row("diag_survivor_growth", Gt["surv"] * LB2TG, "Tg dry biomass yr-1", "survivor growth including ingrowth", 0, Y)
    traj = [dict(scenario="gate_noharvest", climate="none", arm=arm, year=yy, pool="ag_live", value=v * LB2TG, unit="Tg dry biomass")
            for yy, v in ((0, Gt["stock0"]), (Y, Gt["stock10"]))]
    return rows, traj, scales


def scenario_tables(R, F, aoi, inv, mgmt, start, horizon, step=CYLEN, hx=False):
    """design based totals per management (G.expand: per state stock scale), per plot values (for the restricted folder)"""
    offs = list(range(0, horizon + 1, step)); out = {}
    S = F["S"][["stand_id", "PLT_CN", "STATE"]]
    for mid in mgmt:
        recs = [r for r in R if r["ok"] and mid in r["mgmt"]]
        if hx:   # T1 convention: the entry at the horizon is executed (proportional cut of every record, exactly as at
            recs = [horizon_executed(r, mid) for r in recs]   # earlier entries), 2075 reported after it
        P = pd.DataFrame([dict(stand=r["stand"], stock0=r["stock0"],
                               **{f"ag{o}": r["mgmt"][mid]["ag"][k] for k, o in enumerate(offs)},
                               **{f"pr{o}": float(np.sum(r["mgmt"][mid]["rm"][:k + 1])) for k, o in enumerate(offs)},
                               **{f"rm{o}": r["mgmt"][mid]["rm"][k] for k, o in enumerate(offs)},
                               agx50=r["mgmt"][mid]["ag"][-1] * (1 - r["mgmt"][mid]["y50f"]),
                               rmx50=r["mgmt"][mid]["ag"][-1] * r["mgmt"][mid]["y50f"]) for r in recs])
        P = P.merge(S, left_on="stand", right_on="stand_id")
        cols = [c for c in P.columns if c[:2] in ("ag", "pr", "rm") and (c[2:].isdigit() or c[2:] == "x50")]
        tot, scales = G.expand(P, F, aoi, inv, cols)
        out[mid] = dict(P=P, tot=tot, scales=scales, n=len(recs))
    return out


def horizon_executed(r, mid):
    """copy of a stand result whose management series executes the entry at the horizon: ag at the horizon x (1 - f), the
    removal ag x f added to the horizon step (agx50 and rmx50 then equal ag50 and the added removal)"""
    m = r["mgmt"][mid]; f = m["y50f"]
    if not f:
        return r
    ag, rm = list(m["ag"]), list(m["rm"]); x = ag[-1] * f
    ag[-1] -= x; rm[-1] += x
    return dict(r, mgmt=dict(r["mgmt"], **{mid: dict(m, ag=ag, rm=rm, y50f=0.0, y50_executed=True)}))


def write_plot_values(d, P, scales, engine, arm, mid, offs, start):
    """per plot ag_live (lb, plot level expansion, times the per state stock scale) into the restricted folder d (mode 700)"""
    d = Path(d); d.mkdir(parents=True, exist_ok=True); os.chmod(d, 0o700)
    gi = d / ".gitignore"
    if not gi.exists():
        gi.write_text("*\n")
    cols = [f"ag{o}" for o in offs]
    Y = P.groupby(["STATE", "PLT_CN"])[cols].sum().reset_index()
    sc = Y.STATE.map(scales).astype(float)
    Y[cols] = Y[cols].mul(sc, axis=0)
    Y = Y.rename(columns={f"ag{o}": str(start + o) for o in offs})
    Y["stock_scale"] = sc.values
    f = d / f"{engine}__{arm}__{mid}.parquet"
    Y.to_parquet(f, index=False); os.chmod(f, 0o600)


def write_stand_results(d, R, tag):
    """per stand results (stand id keyed) into the restricted folder, for the determinism check; never released"""
    d = Path(d); d.mkdir(parents=True, exist_ok=True); os.chmod(d, 0o700)
    if not (d / ".gitignore").exists():
        (d / ".gitignore").write_text("*\n")
    rows = []
    for r in R:
        if not r["ok"]:
            continue
        x = dict(stand=r["stand"], stock0=r["stock0"])
        for g in r["gate"]:
            for k, v in g.items():
                x[f"gate{g['year']}_{k}"] = v
        for mid, m in r["mgmt"].items():
            for k, v in enumerate(m["ag"]):
                x[f"{mid}_ag{5 * k}"] = v
            for k, v in enumerate(m["rm"]):
                x[f"{mid}_rm{5 * k}"] = v
        rows.append(x)
    f = d / f"stand_results__{tag}.parquet"
    pd.DataFrame(rows).to_parquet(f, index=False); os.chmod(f, 0o600)
    return f
