#!/usr/bin/env python3
"""FVS engine, scenario stage: the frozen management futures of ma_06_scenarios_FROZEN_2026-10-19.yml.

Every future runs through the owner regimes, rotation_scale and removal_scale of the frozen file as partial entries
(regime_scaling_rule): entry interval max(partial_entry_floor, round(E x rotation_scale)) snapped to the 5 year FVS cycle,
removal fraction min(removal_fraction_cap, f x removal_scale), each entry a THINDBH record over all diameters with that
cutting efficiency, so every tree record keeps 1 - f of its trees (the residual target). owner_regime and harvest_years
are copied unchanged from the study's FVS scenario runner (~/ncasi_fvsne/fvs_ne_state_scope_runner_frame_resolved_DRAFT_
2026-09-07.py, md5 1880c575ff1c794fed3fb69cc523fe5a, lines 570 to 611) and so is the THINDBH record (lines 700 to 708).
Owner regime from FIA COND.OWNGRPCD (the frozen default_until_decided rule): the Industrial clearcut regime never fires.

No ingrowth and no regeneration: the gated FVS configuration carries no regeneration keywords and the study defined none
(s49/ingrowth/ingrowth_by_tool.md), so every row is labeled ingrowth = none. FVS-NE and FVS-LS add stump sprouts after a
cut on their own; every harvest run carries ESTAB NOSPROUT so that no record is added (the study runner set no NOSPROUT,
so its harvest runs carried automatic sprouts, against its own statement that no regeneration is simulated).
Scenario set Amendment 2 (config/scenarios/2026-10-29_scenario-set_AMENDMENT2.md, filed 29 October 2026 before any
scenario run) fixes NOSPROUT for every FVS scenario runner; --sprouts on exists only for its pre-16-November diagnostic. Only arms that passed the gate in domain run,
unless --allow-failed, which runs the others as labeled demonstrations.

Horizon and years: 10 cycles of 5 years. Each stand starts from its own FIA inventory tree list (the current evaluation,
INVYR at or before 2024) and its offsets are reported as years from start_year 2025, as the study runner counted harvest
offsets from inventory. Pools: ag_live (aboveground live NSVB dry biomass after any entry of that year) and products
(cumulative aboveground live dry biomass removed, no decay and no end use split). An entry dated at the horizon (year 50)
is executed (docs/PERSEUS_ME_Y50_ADDENDUM.md): FVS has no cycle that starts at year 50 in a 10 cycle run, so a stand with
such an entry runs one more cycle, FVS cuts it at the start of that cycle by the same THINDBH record, and only the
snapshots of years 0 to 50 are kept. The year 50 value is therefore reported after the cut, as at every other entry year.
"""
import argparse, json, os, sys, time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
import pandas as pd
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parent))
import arms as A  # noqa: E402
import counts as CNT  # noqa: E402
import fia_matched as FM  # noqa: E402
import run_gate as G  # noqa: E402
import sprout_diag as SD  # noqa: E402

INGROWTH = "none: gated FVS configuration has no regeneration or ingrowth keywords"
PRODUCTS = "products = cumulative removed aboveground live dry biomass (DRYBIO_AG basis), no decay, no end use split"


# ---- copied unchanged from the study runner (see module docstring) ------------------------------------------------------
def owner_regime(owngrpcd) -> str:
    """FIA OWNGRPCD -> ma_06_scenarios.yml owner regime name.

    OWNGRPCD 40 (Private) maps to NIPF, NOT Industrial, because FIA
    condition-level ownership cannot separate the two. See OWNERSHIP in the
    module docstring. This is the same choice OSM and GLFPS made.
    """
    try:
        g = int(owngrpcd)
    except (TypeError, ValueError):
        return "NIPF"
    if g == 40:
        return "NIPF"
    if g == 30:
        return "State"
    if g in (10, 20):
        return "Public-Other"
    return "NIPF"


def harvest_years(scen: dict, regimes: dict, rule: dict, regime: str,
                  horizon: int) -> tuple[list[int], float, str]:
    """Return (offsets in years from inventory, removal fraction, note).

    Scaling is carried verbatim from ma_06_scenarios.yml's
    regime_scaling_rule, which itself carries scale_reg() from
    ycx_02_perseus.R. Nothing new is introduced.
    """
    if not scen.get("rotation_scale"):
        return [], 0.0, "no_harvest baseline, growth only"
    reg = regimes[regime]
    if reg["type"] == "clearcut":
        # Unreachable in this run: OWNGRPCD cannot yield Industrial.
        return [], 0.0, "clearcut regime unreachable, see OWNERSHIP"
    e = max(int(rule["partial_entry_floor"]),
            round(reg["E"] * scen["rotation_scale"]))
    f = min(float(rule["removal_fraction_cap"]),
            reg["f"] * scen["removal_scale"])
    # FVS cycles are 5 years, so entries snap to the cycle boundary
    e = max(5, int(round(e / 5.0) * 5))
    yrs = list(range(e, horizon + 1, e))
    return yrs, f, f"partial entry every {e} yr, removal fraction {f:.3f}"


def thin_record(cal_year, f):
    return ("THINDBH   "
            f"{float(cal_year):>10.0f}"
            f"{0.0:>10.1f}"
            f"{999.0:>10.1f}"
            f"{f:>10.4f}")
# --------------------------------------------------------------------------------------------------------------------------


NOSPROUT = "ESTAB\nNOSPROUT\nEND"   # FVS-NE and FVS-LS add stump sprouts after a cut unless sprouting is switched off


def mgmt_keywords(offsets, f, inv_year, horizon, sprouts="off"):
    """THINDBH records of the executed entries (offset <= horizon), preceded by NOSPROUT, and the executed offsets.
    Scenario set Amendment 2: NOSPROUT on every harvest run. sprouts="on" omits it, for the pre-16-November
    diagnostic only (sprout_diag.py)."""
    ex = [y for y in offsets if y <= horizon]   # Y50 addendum: the entry at the horizon is executed
    if not ex:
        return "", ex
    lead = "" if sprouts == "on" else NOSPROUT + "\n"
    return lead + "\n".join(thin_record(inv_year + y, f) for y in ex), ex


def admitted_arms(verdicts, arm_domain, arms, allow_failed):
    """per arm admission: gate overall pass and arm calibration domain in_domain; else labeled demonstration if allowed"""
    V = pd.read_csv(verdicts)
    o = V[(V.engine == "fvs") & (V.quantity == "overall")]
    by = {str(a): str(v) for a, v in zip(o.arm, o.verdict)}
    out = {}
    for arm in arms:
        v = by.get(arm, "not_run"); dom = (arm_domain.get(arm) or {}).get("status", "unknown")
        if v == "pass" and dom == "in_domain":
            out[arm] = dict(admitted=True, verdict=v, domain=dom, label="gate_passed")
        elif v == "not_run" or dom in ("not_supported", "unknown"):
            out[arm] = dict(admitted=False, verdict=v, domain=dom, label="refused")
        elif allow_failed:
            out[arm] = dict(admitted=True, verdict=v, domain=dom, label=f"demonstration_gate_{v}_{dom}")
        else:
            out[arm] = dict(admitted=False, verdict=v, domain=dom, label="refused")
    return out


def project_horizon(job, project=None):
    """Y50 addendum (docs/PERSEUS_ME_Y50_ADDENDUM.md): a stand with an entry dated at the horizon runs ncyc + 1 FVS cycles
    so that FVS executes that entry at the start of the extra cycle. The snapshot of the horizon year is the tree list at
    the start of that cycle (before the cut) and the cut list of that year holds the cut, exactly as at every earlier
    entry. Snapshots, cuts and cut years after the horizon are dropped, so no growth after year 50 enters any output."""
    project = project or G.project
    n = job["ncyc"]; p = project(dict(job, ncyc=n + 1))
    if p.get("ok") and not p.get("empty"):
        p["snap"] = p["snap"][:n + 1]
        if p.get("cut") is not None:
            p["cut"] = p["cut"][:n + 1]
        p["cut_years"] = [y for y in p.get("cut_years", []) if y <= job["inv_year"] + G.CYLEN * n]
    return p


def run_job(job):
    """trajectory of one stand: ag_live after the entries of each 5 year offset, and removals at each offset"""
    out = {"stand": job["stand_id"], "arm": job["arm"], "mgmt": job["mgmt"], "ok": False, "plan_key": job.get("plan_key", "")}
    son = job.get("sprouts") == "on"
    hz = G.CYLEN * job["ncyc"] in job["entries"]
    if hz and son:
        out["note"] = "entry at the horizon not supported with sprouts on (diagnostic only)"; return out
    p = SD.project_sprouts(job) if son else (project_horizon(job) if hz else G.project(job))
    out["note"] = p["note"]
    n = job["ncyc"]; sb = p.get("static_b", 0.0)
    ex = set(job["entries"]); f_cut = job["fraction"]
    stat_ag, stat_rm, s = [], [], sb      # trees FVS cannot carry are held static and thinned at the same fraction
    for k in range(n + 1):
        r = s * f_cut if 5 * k in ex else 0.0
        s -= r; stat_ag.append(s); stat_rm.append(r)
    if p.get("empty"):
        out.update(ok=True, ag=stat_ag, rm=stat_rm, stock0=sb); return out
    if not p["ok"]:
        return out
    try:
        fv, snap, cut = p["fv"], p["snap"], p["cut"]
        T0, D0, H0 = snap[0]; w = fv.w.values / T0; f = G.emulator(fv, job["coef"], D0, H0)
        ag, rm = [], []
        for k in range(n + 1):
            T, D, H = snap[k]; B = f(D, H); C = cut[k]
            ag.append(float((w * np.maximum(T - C, 0.0) * B).sum()) + stat_ag[k]); rm.append(float((w * C * B).sum()) + stat_rm[k])
        if son:      # sprout records FVS added after a cut (diagnostic only); zero when none were added
            sa, sr, sn = SD.added_series(p, job, p["want"])
            ag = [x + y for x, y in zip(ag, sa)]; rm = [x + y for x, y in zip(rm, sr)]
            out.update(sprout_ag=sa, sprout_n=sn)
        cy = [y - job["inv_year"] for y in p["cut_years"]]
        if sorted(cy) != sorted(job["entries"]):
            out["note"] = f"cut years {cy} differ from the scheduled entries {job['entries']}"; return out
        out.update(ok=True, ag=ag, rm=rm, stock0=ag[0])
        return out
    except Exception as e:  # recorded, never silent
        out["note"] = f"error {type(e).__name__}: {e}"[:200]; return out


def write_plot_values(d, P, scales, arm, mid, rep, start):
    """per plot ag_live (lb, plot level expansion, times the per state stock scale of G.expand) into the restricted folder d"""
    d = Path(d); d.mkdir(parents=True, exist_ok=True); os.chmod(d, 0o700)
    gi = d / ".gitignore"
    if not gi.exists():
        gi.write_text("*\n")
    cols = [f"ag{o}" for o in rep]
    Y = P.groupby(["STATE", "PLT_CN"])[cols].sum().reset_index()
    sc = Y.STATE.map(scales).astype(float)
    Y[cols] = Y[cols].mul(sc, axis=0)
    Y = Y.rename(columns={f"ag{o}": str(start + o) for o in rep})
    Y["stock_scale"] = sc.values
    f = d / f"fvs__{arm}__{mid}.parquet"
    Y.to_parquet(f, index=False); os.chmod(f, 0o600)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--inv", required=True); ap.add_argument("--aoi", required=True); ap.add_argument("--host", required=True)
    ap.add_argument("--arms", required=True); ap.add_argument("--verdicts", required=True); ap.add_argument("--meta", required=True)
    ap.add_argument("--scenarios", required=True); ap.add_argument("--management", required=True)
    ap.add_argument("--allow-failed", action="store_true")
    ap.add_argument("--max-stands", type=int, default=0); ap.add_argument("--seed", type=int, default=20261029)
    ap.add_argument("--workers", type=int, default=int(os.environ.get("SLURM_CPUS_PER_TASK", "4")))
    ap.add_argument("--run-id", default=time.strftime("%Y%m%dT%H%M%S")); ap.add_argument("--out", required=True)
    ap.add_argument("--sprouts", choices=["off", "on"], default="off",
                    help="off (default, scenario set Amendment 2): NOSPROUT on every harvest run; on: diagnostic only")
    ap.add_argument("--cycle-grid", action="store_true", help="report every 5 year offset instead of report_years")
    ap.add_argument("--label", default="", help="stamped on every row (for example pre-16-November diagnostic)")
    ap.add_argument("--perseus-rule", default="", help="RATE,REMOVAL: PERSEUS harvest rule (area share per 5 yr period, removal "
                    "fraction) as management perseus_rule instead of the frozen futures (PERSEUS-ME plan)")
    ap.add_argument("--perseus-seed", type=int, default=20261102)
    ap.add_argument("--fia-matched", type=float, default=0.0, help="Amendment 3: run management bau_fia_matched with this target "
                    "harvested area (ha per year) for the entry probability (docs/PERSEUS_ME_RERUN_PLAN.md)")
    ap.add_argument("--fia-matched-kr", default="1", help="removal fraction scale k_r: one value or arm=value,...")
    ap.add_argument("--fia-matched-ka", type=float, default=None, help="entry probability scale k_a (default: solved)")
    ap.add_argument("--fia-matched-seed", type=int, default=FM.SEED)
    ap.add_argument("--keep-plot-values", default="", help="opt in: write per plot (PLT_CN keyed) projected ag_live by arm, scenario "
                    "and year to this restricted folder (mode 700, never released; PERSEUS_ME_CI_ADDENDUM.md)")
    a = ap.parse_args()
    hostcfg = yaml.safe_load(Path(a.host).read_text()); H = hostcfg["fvs"]
    aoi = json.loads(Path(a.aoi).read_text()); sc = yaml.safe_load(Path(a.scenarios).read_text())
    gmeta = json.loads(Path(a.meta).read_text())
    m = sc["meta"]; start, horizon, step, rep = int(m["start_year"]), int(m["horizon_years"]), int(m["step_years"]), list(m["report_years"])
    if a.cycle_grid:
        rep = list(range(0, horizon + 1, step))
    assert step == G.CYLEN and horizon % step == 0, "FVS runs 5 year cycles"
    ncyc = horizon // step
    regimes = {k: v for k, v in sc["owner_regimes"].items() if isinstance(v, dict)}; rule = sc["regime_scaling_rule"]
    mg = {x["id"]: x for x in sc["management"]}
    mgmt = [x for x in a.management.split(",") if x]
    if a.perseus_rule:   # PERSEUS rule sensitivity: one pseudo management, harvest_basis perseus_rule_sensitivity
        p_rate, p_rem = (float(x) for x in a.perseus_rule.split(","))
        mgmt = ["perseus_rule"]; mg["perseus_rule"] = dict(id="perseus_rule", status="perseus_rule_sensitivity")
    assert not (a.perseus_rule and a.fia_matched), "--perseus-rule and --fia-matched are separate invocations"
    if a.fia_matched:   # Amendment 3: one pseudo management, harvest_basis bau_fia_matched_sensitivity
        mgmt = ["bau_fia_matched"]; mg["bau_fia_matched"] = dict(id="bau_fia_matched", status="bau_fia_matched_sensitivity")
    unknown = [x for x in mgmt if x not in mg]
    assert not unknown, f"management ids not in {a.scenarios}: {unknown}"
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    arms_req, alias = A.parse_arms(a.arms)
    adm = admitted_arms(a.verdicts, gmeta.get("arm_domain", {}), arms_req, a.allow_failed)
    run_arms = [x for x in arms_req if adm[x]["admitted"]]
    meta = dict(engine="fvs", stage="scenarios", run_id=a.run_id, aoi_id=aoi["aoi_id"], config_md5=aoi["config_md5"],
                scenario_file=a.scenarios, scenario_md5=A.md5_file(a.scenarios), management=mgmt, admission=adm, arm_aliases=alias,
                horizon=f"{ncyc} x {step} yr from {start}", report_years=rep, ingrowth=INGROWTH, products=PRODUCTS,
                harvest_basis="perseus_rule_sensitivity" if a.perseus_rule else ("bau_fia_matched_sensitivity" if a.fia_matched
                                                                                  else "frozen"), deviations=[], variants={},
                sprouts=a.sprouts, label=a.label,
                nosprout="ESTAB NOSPROUT on every harvest run (scenario set Amendment 2)" if a.sprouts == "off" else
                "NOSPROUT omitted: stump sprouts on (pre-16-November diagnostic only)")
    if not run_arms:
        (out / "scenario_meta.json").write_text(json.dumps(meta, indent=1, default=str))
        pd.DataFrame(columns=["scenario", "climate", "arm", "year", "pool", "value", "unit"]).to_csv(out / "trajectory.csv", index=False)
        print("no FVS arm admitted:", json.dumps(adm)); return
    inv = Path(a.inv)
    F = G.build_frame(inv, aoi, H, a.max_stands, a.seed, meta)
    # owner regime from FIA COND.OWNGRPCD (public DataMart; no coordinates read)
    fia = Path(os.path.expanduser(hostcfg["fia_root"]))
    for st, d in F["states"].items():
        oc = pd.read_csv(fia / f"{st}_COND.csv", usecols=["PLT_CN", "CONDID", "OWNGRPCD"], dtype={"PLT_CN": str})
        cd = d["cd"].merge(oc, on=["PLT_CN", "CONDID"], how="left")
        cd["regime"] = [owner_regime(g) for g in cd.OWNGRPCD]
        d["cd"] = cd
        meta.setdefault("owner_regime_conditions", {})[st] = CNT.suppress_counts(cd.regime.value_counts().to_dict(),
                                                                               int(aoi.get("min_plots_release", 30)))
    meta["inventory_years"] = {st: sorted(int(x) for x in set(d["cd"].INVYR)) for st, d in F["states"].items()}
    arms, kwfun, used = G.arm_setup(run_arms, F, H, meta, ncyc=ncyc)
    jobs, plan = [], {}
    if a.perseus_rule:
        nslot = int(round(1.0 / p_rate)); ids = sorted(F["S"].stand_id)
        perm = np.random.default_rng(a.perseus_seed).permutation(len(ids))
        pslot = {s: int(perm[i]) % nslot for i, s in enumerate(ids)}
        meta["perseus_rule"] = dict(rate_per_period=p_rate, removal=p_rem, period_years=step, slots=nslot, seed=a.perseus_seed,
                                    schedule="stand rank r (seeded permutation) cut at offset step x (1 + r mod slots) by THINDBH "
                                             "over all diameters at the removal fraction; the slot at the horizon is executed "
                                             "(docs/PERSEUS_ME_Y50_ADDENDUM.md)",
                                    source="~/perseus_optimizer/03_simulate_perseus.R lines 14-15; 00_state_config.R lines 57-59")
    if a.fia_matched:
        regime_of = {sid: g for d in F["states"].values() for sid, g in zip(d["cd"].stand_id, d["cd"].regime)}
        fsol = FM.solve(F, aoi, inv, regime_of, sc, a.fia_matched, horizon, step, a.fia_matched_seed, a.fia_matched_ka)
        fkr = FM.parse_kr(a.fia_matched_kr, run_arms)
        meta["fia_matched"] = FM.summary(fsol, fkr)
        print("fia_matched", json.dumps({k: v for k, v in meta["fia_matched"].items() if k != "rule"}), flush=True)
    for mid in mgmt:
        def mgmt_fn(r, mid=mid, arm=None):
            if mid == "bau_fia_matched":
                offs, f = FM.stand_schedule(fsol, r.stand_id, r.regime, fkr[arm], step)
                kw, ex = mgmt_keywords(offs, f, int(r.INVYR), horizon, a.sprouts)
                plan.setdefault(mid, {})[f"{arm}:{r.regime}"] = dict(fraction=f, rule="bau_fia_matched (meta fia_matched)")
                return dict(mgmt=mid, mgmt_kw=kw, entries=ex, fraction=f, cutlist=True, plan_key=r.regime)
            if mid == "perseus_rule":
                offs = [step * (1 + pslot[r.stand_id])]
                kw, ex = mgmt_keywords(offs, p_rem, int(r.INVYR), horizon, a.sprouts)
                k = f"slot_offset_{offs[0]}"; d = plan.setdefault(mid, {}).setdefault(k, dict(scheduled=offs, executed=ex, fraction=p_rem, stands=0))
                d["stands"] += 1
                return dict(mgmt=mid, mgmt_kw=kw, entries=ex, fraction=p_rem, cutlist=True, plan_key=k)
            offs, f, note = harvest_years(mg[mid], regimes, rule, r.regime, horizon)
            kw, ex = mgmt_keywords(offs, f, int(r.INVYR), horizon, a.sprouts)
            plan.setdefault(mid, {})[r.regime] = dict(scheduled=offs, executed=ex, fraction=f, note=note)
            return dict(mgmt=mid, mgmt_kw=kw, entries=ex, fraction=f, cutlist=True, plan_key=r.regime)
        for arm in arms:
            jobs += G.stand_jobs(F, H, arm, kwfun, ncyc=ncyc, mgmt=lambda r, mid=mid, arm=arm: mgmt_fn(r, mid, arm))
    meta["harvest_plan_by_regime"] = plan
    meta["horizon_entry"] = ("Y50 addendum (docs/PERSEUS_ME_Y50_ADDENDUM.md): an entry dated at the horizon is executed by one extra "
                             "FVS cycle and the horizon year is reported after the cut; snapshots after the horizon are dropped")
    if a.sprouts == "on":
        cabs = {st: SD.fit_abs(pd.concat(list(d["tg"].values()))) for st, d in F["states"].items()}
        for j in jobs:
            j.update(sprouts="on", coef_abs=cabs[j["state"]])
    t0 = time.time()
    with ProcessPoolExecutor(a.workers) as ex:
        R = list(ex.map(run_job, jobs, chunksize=4))
    # runs = arms x management x conditions with a binary: released only with that total (counts.gate_release)
    TB = F["totals"]["binary"]
    meta["wall_s"] = round(time.time() - t0, 1); meta["runs"] = CNT.released_or(TB, len(R))
    meta["runs_ok"] = CNT.released_or(TB, sum(r["ok"] for r in R))
    meta["failures"] = {k: CNT.released_or(TB, int(v)) for k, v in
                        pd.Series([r["note"] for r in R if not r["ok"]]).value_counts().head(10).items()}
    hz = step * ncyc; rz = {}   # Y50 acceptance (b): realized cuts at the horizon per arm, management and plan key
    for j, r in zip(jobs, R):
        if hz not in j["entries"]:
            continue
        c = rz.setdefault(f'{j["arm"]}:{j["mgmt"]}:{j.get("plan_key", "")}', dict(runs=0, ok=0, removal_at_horizon=0, no_removal=0))
        c["runs"] += 1; c["ok"] += int(r["ok"])
        if r["ok"]:
            c["removal_at_horizon" if r["rm"][ncyc] > 0 else "no_removal"] += 1
    meta["horizon_cuts_realized"] = {k: {q: CNT.released_or(TB, v) for q, v in c.items()} for k, c in rz.items()}
    S = F["S"][["stand_id", "PLT_CN", "STATE"]]
    offs = [step * k for k in range(ncyc + 1)]
    rows, summ = [], []
    for arm in arms:
        for mid in mgmt:
            recs = [r for r in R if r["ok"] and r["arm"] == arm and r["mgmt"] == mid]
            P = pd.DataFrame([dict(stand=r["stand"], stock0=r["stock0"], **{f"ag{o}": r["ag"][k] for k, o in enumerate(offs)},
                                   **{f"pr{o}": float(np.sum(r["rm"][:k + 1])) for k, o in enumerate(offs)},
                                   **{f"rm{o}": r["rm"][k] for k, o in enumerate(offs)},
                                   **{f"sp{o}": (r.get("sprout_ag") or [0.0] * len(offs))[k] for k, o in enumerate(offs)},
                                   **{f"sn{o}": (r.get("sprout_n") or [0.0] * len(offs))[k] for k, o in enumerate(offs)}) for r in recs])
            P = P.merge(S, left_on="stand", right_on="stand_id")
            cols = [c for c in P.columns if c[:2] in ("ag", "pr", "rm", "sp", "sn") and c[2:].isdigit()]
            tot, scales = G.expand(P, F, aoi, inv, cols)
            meta.setdefault("stock_scale", {})[f"{arm}:{mid}"] = scales
            if a.keep_plot_values:   # restricted plot level values, scaled exactly as G.expand scales them
                write_plot_values(a.keep_plot_values, P, scales, arm, mid, rep, start)
            base = dict(scenario=mid, climate="not_modeled", arm=arm, engine="fvs", aoi_id=aoi["aoi_id"], config_md5=aoi["config_md5"],
                        fvs_run_id=a.run_id, arm_gate_verdict=adm[arm]["verdict"], arm_calibration_domain=adm[arm]["domain"],
                        arm_label=adm[arm]["label"], ingrowth=INGROWTH, management_status=mg[mid].get("status", ""),
                        products_convention=PRODUCTS, year_basis="start_year + offset; each stand starts from its FIA inventory tree list",
                        sprouts=a.sprouts, run_label=a.label, harvest_basis=meta["harvest_basis"])
            for o in rep:
                rows.append(dict(base, year=start + o, pool="ag_live", value=tot[f"ag{o}"] * G.LB2TG, unit="Tg dry biomass"))
                rows.append(dict(base, year=start + o, pool="products", value=tot[f"pr{o}"] * G.LB2TG, unit="Tg dry biomass"))
                if a.sprouts == "on":     # diagnostic pools: sprout part of ag_live (DBH >= 1 in) and sprout stems of all sizes
                    rows.append(dict(base, year=start + o, pool="sprout_ag_live_in_ag_live", value=tot[f"sp{o}"] * G.LB2TG, unit="Tg dry biomass"))
                    rows.append(dict(base, year=start + o, pool="sprout_stems_all_sizes", value=tot[f"sn{o}"] * 1e-6, unit="million stems"))
            for k in range(1, len(rep)):
                o0, o1 = rep[k - 1], rep[k]
                rem = sum(tot[f"rm{o}"] for o in offs if o0 < o <= o1) * G.LB2TG / (o1 - o0)
                summ.append(dict(arm=arm, scenario=mid, period=f"{start + o0}-{start + o1}", removals_tg_yr=rem,
                                 ag_live_change_tg_yr=(tot[f"ag{o1}"] - tot[f"ag{o0}"]) * G.LB2TG / (o1 - o0),
                                 stands_ok=CNT.released_or(TB, len(recs)),
                                 stands_failed=CNT.released_or(TB, sum(1 for r in R if r["arm"] == arm and r["mgmt"] == mid and not r["ok"]))))
    pd.DataFrame(rows).to_csv(out / "trajectory.csv", index=False)
    pd.DataFrame(summ).to_csv(out / "scenario_removals.csv", index=False)
    if a.fia_matched:   # harvested area of the schedule (design based, identical for every arm)
        pd.DataFrame([dict(offset=o, year=start + o, harvested_area_ha_yr=v) for o, v in fsol["area_by_offset_ha_yr"].items()]
                     ).to_csv(out / "fia_matched_area.csv", index=False)
    meta["arms_run"] = arms
    meta["engine_version"] = {v: meta[f"variant_{v}"]["binary_md5"] for v in used}
    (out / "scenario_meta.json").write_text(json.dumps(meta, indent=1, default=str))
    print(pd.DataFrame(rows).pivot_table(index=["arm", "scenario", "pool"], columns="year", values="value").round(2).to_string())


if __name__ == "__main__":
    main()
