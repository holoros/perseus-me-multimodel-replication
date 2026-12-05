#!/usr/bin/env python3
"""Tree list engines (OSM, AcadianGY 14.1): gate run and scenario stage in one pass, engine contract outputs.

PERSEUS-ME engines addendum (docs/PERSEUS_ME_ENGINES_ADDENDUM.md). The gate is the first two 5 year cycles of the no
harvest projection from the current inventory (identical to a separate 10 year no harvest run, because each engine is
deterministic and the no harvest projection has no other input). Scenarios: the five frozen managements of
ma_06_scenarios_FROZEN_2026-10-19.yml and the PERSEUS rule (rate per 5 year period, removal fraction, seed), 10 cycles
of 5 years from start_year 2025, schedules of engines/fvs/run_scenarios.py. An entry at offset 50 is not executed in the
primary rows (the FVS convention of the released FVS cells); diagnostics/y50_executed.csv gives the 2075 totals with it.
Outputs: <out>/gate_components.csv, trajectory.csv, engine_meta.json; <out>/scenarios/{trajectory.csv,
scenario_removals.csv, scenario_meta.json}; <out>/diagnostics/. Restricted per plot and per stand values only with
--keep-plot-values / --stand-results (mode 700 folders). Prints aggregates only.
"""
import argparse, json, os, sys, time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
import pandas as pd
import yaml

HERE = Path(__file__).resolve().parent; ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE)); sys.path.insert(0, str(ROOT / "engines" / "osm")); sys.path.insert(0, str(ROOT / "engines" / "acd141"))
import tlcore as T  # noqa: E402

INGROWTH = {"osm": "OSM recruitment as simulated (records reaching 2.54 cm DBH enter ag_live)",
            "acd141": "AcadianGY 14.1 ingrowth at 5.0 cm DBH times 2.5 (release configuration)"}
PRODUCTS = "products = cumulative removed aboveground live dry biomass (DRYBIO_AG basis), no decay, no end use split"


def worker(job):
    E = __import__("osm_engine" if job["engine"] == "osm" else "acd_engine")
    P = E.project_chunk(job); out = []
    for s in job["stands"]:
        sid = s["stand_id"]; p = P.get(sid, dict(ok=False, note="missing"))
        if not p["ok"]:
            out.append(dict(stand=sid, ok=False, note=p["note"])); continue
        try:
            D0, H0 = T.year0_size(s, p["tabs"]["no_harvest"][0])
            if np.isnan(D0).any() or np.isnan(H0).any():
                out.append(dict(stand=sid, ok=False, note="year 0 size missing")); continue
            val = T.Valuer(s, job["coef"], job["coef_abs"], D0, H0)
            r = T.stand_result(s, p["tabs"], val, job["sched"][sid])
            r["note_c"] = p.get("note_c", "")
            out.append(r)
        except Exception as e:  # recorded, never silent
            out.append(dict(stand=sid, ok=False, note=f"error {type(e).__name__}: {e}"[:200]))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--engine", required=True, choices=["osm", "acd141"])
    ap.add_argument("--inv", required=True); ap.add_argument("--aoi", required=True); ap.add_argument("--host", required=True)
    ap.add_argument("--scenarios", required=True); ap.add_argument("--perseus-rule", default="0.1,0.5")
    ap.add_argument("--perseus-seed", type=int, default=20261102); ap.add_argument("--seed", type=int, default=20261029)
    ap.add_argument("--workers", type=int, default=int(os.environ.get("SLURM_CPUS_PER_TASK", "4")))
    ap.add_argument("--chunk", type=int, default=25); ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--continuous", action="store_true", help="osm: also the continuous no harvest run (gate arm continuous)")
    ap.add_argument("--run-id", default=time.strftime("%Y%m%dT%H%M%S")); ap.add_argument("--out", required=True)
    ap.add_argument("--keep-plot-values", default=""); ap.add_argument("--stand-results", default="")
    ap.add_argument("--horizon-executed", action="store_true", help="T1 convention: entries at offset 50 executed, 2075 after them")
    ap.add_argument("--managements", default="", help="subset of the frozen managements (no_harvest always run); default all")
    ap.add_argument("--no-perseus", action="store_true", help="skip the perseus_rule management (pilot runs)")
    ap.add_argument("--fia-matched", type=float, default=0.0, help="Amendment 3: add bau_fia_matched, target harvested area ha/yr")
    ap.add_argument("--fia-matched-kr", type=float, default=1.0); ap.add_argument("--fia-matched-ka", type=float, default=None)
    a = ap.parse_args()
    hostcfg = yaml.safe_load(Path(a.host).read_text()); H = hostcfg["fvs"]
    ecfg = yaml.safe_load((ROOT / "engines" / a.engine / "engine.yaml").read_text())
    aoi = json.loads(Path(a.aoi).read_text()); sc = yaml.safe_load(Path(a.scenarios).read_text()); inv = Path(a.inv)
    out = Path(a.out); (out / "scenarios").mkdir(parents=True, exist_ok=True); (out / "diagnostics").mkdir(exist_ok=True)
    m = sc["meta"]; start, horizon = int(m["start_year"]), int(m["horizon_years"])
    assert int(m["step_years"]) == 5 and horizon == 50
    min_n = int(aoi.get("min_plots_release", 30))
    meta = dict(engine=a.engine, run_id=a.run_id, aoi_id=aoi["aoi_id"], config_md5=aoi["config_md5"], deviations=[], variants={},
                scenario_file=a.scenarios, scenario_md5=T.md5(a.scenarios), engine_yaml=ecfg, limit=a.limit)
    # pins
    pins = {}
    for k, v in ecfg["pins"].items():
        got = T.md5(os.path.expanduser(v["path"]))
        if got != v["md5"]:
            raise SystemExit(f"{k}: {v['path']} md5 {got} is not the pinned {v['md5']}")
        pins[k] = dict(path=v["path"], md5=got)
    meta["pins"] = pins
    F = T.frame(inv, aoi, H, a.seed, meta)
    SS = T.stands(F)
    if a.limit:
        SS = sorted(SS, key=lambda s: s["stand_id"])[:a.limit]
        meta["deviations"].append(f"limit: first {a.limit} stands by stand id (determinism subset); totals scaled by stock ratio")
    p_rate, p_rem = (float(x) for x in a.perseus_rule.split(","))
    base_m = T.MGMT if not a.managements else ["no_harvest"] + [x for x in a.managements.split(",") if x and x != "no_harvest"]
    assert set(base_m) <= set(T.MGMT), f"unknown managements {a.managements}"
    fia = dict(aoi=aoi, inv=inv, target_ha_yr=a.fia_matched, kr=a.fia_matched_kr, ka=a.fia_matched_ka) if a.fia_matched else None
    sched = T.schedules(F, sc, base_m, hostcfg["fia_root"], None if a.no_perseus else (p_rate, p_rem), a.perseus_seed, min_n, meta, fia)
    mgmt = base_m + ([] if a.no_perseus else ["perseus_rule"]) + (["bau_fia_matched"] if fia else [])
    meta["horizon_executed"] = bool(a.horizon_executed)
    base = dict(engine=a.engine, mgmt=mgmt, scratch=os.environ.get("TMPDIR", "/tmp"))
    if a.engine == "osm":
        import osm_engine as OE
        fw, rev = OE.load_xwalk(os.path.expanduser(ecfg["pins"]["crosswalk"]["path"]))
        st0 = list(F["states"])[0]
        bmap, bsrc, bmed = OE.bgi_map([s["PLT_CN"] for s in SS], os.path.expanduser(ecfg["pins"]["bgi_lookup"]["path"]),
                                      Path(os.path.expanduser(hostcfg["fia_root"])) / f"{st0}_PLOT.csv")
        nfb = 0
        for s in SS:
            s["osm_sp"] = [OE.osm_species(x, fw) for x in s["spcd"]]; s["bgi"] = bmap[s["PLT_CN"]]
            nfb += sum(1 for x in s["spcd"] if int(x) not in fw)
        meta["bgi"] = dict(source_plots=T.CNT.suppress_counts(bsrc, min_n), median_fill=bmed)
        meta["species_unmapped_trees_to_OS_OH"] = T.CNT.fmt(nfb, min_n)
        base.update(osm=os.path.expanduser(ecfg["pins"]["binary"]["path"]), rev=rev, continuous=a.continuous)
        arms_gate = {"segmented": "gate"} | ({"continuous": "gate_continuous"} if a.continuous else {})
        arm_scen = "segmented"
    else:
        import acd_engine as AE
        el = [s["elev_ft"] for s in SS if np.isfinite(s["elev_ft"])]; emed = float(np.median(el)) * 0.3048
        for s in SS:
            s["elev_m"] = s["elev_ft"] * 0.3048 if np.isfinite(s["elev_ft"]) else emed
        meta["elev_median_fill_m"] = emed
        meta["species_to_OS_OH"] = T.CNT.fmt(sum(1 for s in SS for x in s["spcd"] if int(x) not in AE.SPCD2ACD), min_n)
        base.update(repo=os.path.expanduser(ecfg["repo"]), chunk_r=str(ROOT / "engines" / "acd141" / "acd141_chunk.R"), csi=float(ecfg["csi_m"]))
        arms_gate = {"acd_v141": "gate"}; arm_scen = "acd_v141"
    meta["managed0_conditions"] = T.CNT.fmt(sum(s["managed0"] for s in SS), min_n)
    jobs = []
    for st, d in F["states"].items():
        ss = [s for s in SS if s["STATE"] == st]
        for i in range(0, len(ss), a.chunk):
            c = ss[i:i + a.chunk]
            jobs.append(dict(base, stands=c, sched={s["stand_id"]: sched[s["stand_id"]] for s in c}, coef=d["coef"], coef_abs=d["coef_abs"]))
    t0 = time.time()
    with ProcessPoolExecutor(a.workers) as ex:
        R = [r for ch in ex.map(worker, jobs) for r in ch]
    meta["wall_s"] = round(time.time() - t0, 1); meta["stands"] = len(R); meta["stands_ok"] = sum(r["ok"] for r in R)
    meta["failures"] = pd.Series([r["note"] for r in R if not r["ok"]]).value_counts().head(10).to_dict()
    ok = [r for r in R if r["ok"]]
    print("stands", len(R), "ok", len(ok), "failures", json.dumps(meta["failures"]), flush=True)
    if not ok:
        raise SystemExit("no stand ran")
    meta["stock0_engine_vs_fia_max_rel"] = float(max(abs(r["stock0_engine"] - r["stock0"]) / r["stock0"] for r in ok if r["stock0"] > 0))
    meta["records_gaining_stems"] = int(sum(g["n_gain"] for r in ok for g in r["gate"]))
    if a.engine == "osm" and a.continuous:
        meta["continuous_failures"] = pd.Series([r["note_c"] for r in ok if r.get("note_c")]).value_counts().head(5).to_dict()
    # gate
    rows, traj = [], []
    for arm, key in arms_gate.items():
        Rk = [r for r in ok if key in r and not (key == "gate_continuous" and r.get("note_c"))]
        rr, tt, scl = T.gate_rows(Rk, F, aoi, inv, a.engine, arm, a.run_id, key=key, ingrowth_note=INGROWTH[a.engine])
        rows += rr; traj += tt; meta.setdefault("stock_scale_gate", {})[arm] = scl
    pd.DataFrame(rows).to_csv(out / "gate_components.csv", index=False)
    pd.DataFrame(traj).to_csv(out / "trajectory.csv", index=False)
    # scenarios
    tabs = T.scenario_tables(ok, F, aoi, inv, mgmt, start, horizon, hx=a.horizon_executed)
    offs = list(range(0, horizon + 1, 5)); srows, summ, y50 = [], [], []
    for mid, X in tabs.items():
        tot = X["tot"]
        hb = {"perseus_rule": "perseus_rule_sensitivity", "bau_fia_matched": "bau_fia_matched_sensitivity"}.get(mid, "frozen")
        b = dict(scenario=mid, climate="not_modeled", arm=arm_scen, engine=a.engine, aoi_id=aoi["aoi_id"], config_md5=aoi["config_md5"],
                 run_id=a.run_id, ingrowth=INGROWTH[a.engine], products_convention=PRODUCTS, harvest_basis=hb,
                 year_basis="start_year + offset; each stand starts from its FIA inventory tree list")
        for o in offs:
            note = ("" if a.horizon_executed else "entries scheduled at offset 50 not executed (FVS convention; see "
                                                          "diagnostics/y50_executed.csv)") if o == 50 else ""
            srows.append(dict(b, year=start + o, pool="ag_live", value=tot[f"ag{o}"] * T.LB2TG, unit="Tg dry biomass", note=note))
            srows.append(dict(b, year=start + o, pool="products", value=tot[f"pr{o}"] * T.LB2TG, unit="Tg dry biomass", note=note))
        for k in range(1, len(offs)):
            o0, o1 = offs[k - 1], offs[k]
            summ.append(dict(arm=arm_scen, scenario=mid, period=f"{start + o0}-{start + o1}", removals_tg_yr=tot[f"rm{o1}"] * T.LB2TG / 5,
                             ag_live_change_tg_yr=(tot[f"ag{o1}"] - tot[f"ag{o0}"]) * T.LB2TG / 5, stands_ok=X["n"]))
        y50.append(dict(arm=arm_scen, scenario=mid, year=start + 50, ag_live_primary=tot["ag50"] * T.LB2TG,
                        ag_live_y50_executed=tot["agx50"] * T.LB2TG, removed_at_y50=tot["rmx50"] * T.LB2TG, unit="Tg dry biomass"))
        meta.setdefault("stock_scale", {})[f"{arm_scen}:{mid}"] = X["scales"]
        if a.keep_plot_values:
            T.write_plot_values(a.keep_plot_values, X["P"], X["scales"], a.engine, arm_scen, mid, offs, start)
    if a.engine == "osm" and a.continuous:
        Rc = [r for r in ok if "continuous_ag" in r and not r.get("note_c")]
        P = pd.DataFrame([dict(stand=r["stand"], stock0=r["stock0"], **{f"ag{o}": r["continuous_ag"][k] for k, o in enumerate(offs)},
                               **{f"sg{o}": r["mgmt"]["no_harvest"]["ag"][k] for k, o in enumerate(offs)}) for r in Rc])
        P = P.merge(F["S"][["stand_id", "PLT_CN", "STATE"]], left_on="stand", right_on="stand_id")
        tot, _ = T.G.expand(P, F, aoi, inv, [f"ag{o}" for o in offs] + [f"sg{o}" for o in offs])
        pd.DataFrame([dict(year=start + o, continuous_tg=tot[f"ag{o}"] * T.LB2TG, segmented_tg=tot[f"sg{o}"] * T.LB2TG,
                           rel_diff=(tot[f"sg{o}"] - tot[f"ag{o}"]) / tot[f"ag{o}"], stands=len(Rc)) for o in offs]
                     ).to_csv(out / "diagnostics" / "continuous_vs_segmented_no_harvest.csv", index=False)
    pd.DataFrame(srows).to_csv(out / "scenarios" / "trajectory.csv", index=False)
    pd.DataFrame(summ).to_csv(out / "scenarios" / "scenario_removals.csv", index=False)
    pd.DataFrame(y50).to_csv(out / "diagnostics" / "y50_executed.csv", index=False)
    if fia:
        pd.DataFrame([dict(offset=o, year=start + o, harvested_area_ha_yr=v) for o, v in fia["solution"]["area_by_offset_ha_yr"].items()]
                     ).to_csv(out / "scenarios" / "fia_matched_area.csv", index=False)
    if a.stand_results:
        T.write_stand_results(a.stand_results, ok, f"{a.engine}__{a.run_id}")
    meta["calibration_domain"] = ecfg["calibration_domain"]
    meta["engine_version"] = {k: v["md5"] for k, v in pins.items()}
    (out / "engine_meta.json").write_text(json.dumps(meta, indent=1, default=str))
    (out / "scenarios" / "scenario_meta.json").write_text(json.dumps(dict(run_id=a.run_id, arm=arm_scen, management=mgmt,
                                                                           harvest_plan_by_regime=meta.get("harvest_plan_by_regime")), indent=1, default=str))
    print(pd.DataFrame(rows)[["arm", "quantity", "definition", "value", "unit"]].to_string())
    print(pd.DataFrame(srows).query("pool == 'ag_live'").pivot_table(index="scenario", columns="year", values="value").round(2).to_string())
    print(json.dumps({k: meta[k] for k in ("wall_s", "stands", "stands_ok", "failures", "stock0_engine_vs_fia_max_rel", "records_gaining_stems")}, default=str))


if __name__ == "__main__":
    main()
