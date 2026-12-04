"""acd143 A2 copy of tracks/acd142/tools/acd142/project_r1.py (source md5 recorded in AMENDMENT_A2): engine acd143 only, per plot csi, esi, sdimax and L3 maps by PLT_CN."""
#!/usr/bin/env python3
"""FVS-ACD 14.2 R1 copy of tools/bakuzis/project.py with --csi map (per-plot csi map) and --csi-label.
Bakuzis track T6: 100 year no harvest projections of the tree list engines on the sampled plots, 5 year step.

  --engine fvs     arms default, fvsmodern_bayes, study_recal, acd_default through engines/fvs/run_gate.py (project,
                   arm_setup, stand_jobs) with 20 cycles and no management keywords; no ingrowth.
  --engine acd141  AcadianGY 14.1 release configuration (tools/bakuzis/acd141_bk_chunk.R), csi 14 m (--csi csi14) or
                   from FIA SICOND where SIBASE is 50 (--csi sicond); ingrowth at 5.0 cm times 2.5.
  --engine osm     OSM 2.26.1 Acadian, one continuous run of 105 years with YPC 5 (snapshots 0 to 100); own recruitment.
Writes <out>/traj__<engine>__<arm>.csv (group means), meta__<engine>__<arm>.json, and, once, groups_release.json and
fia_percentiles.csv; per plot values and the plot groups go to --restricted (mode 700) only.
"""
import argparse, json, os, shutil, subprocess, sys, tempfile, time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
import pandas as pd
import yaml

HERE = Path.home() / "perseus_me/tracks/acd142/tools/bakuzis"; ROOT = Path.home() / "perseus_me/tracks/G"
for p in (HERE, ROOT / "engines" / "fvs", ROOT / "engines" / "treelist", ROOT / "engines" / "osm", ROOT / "engines" / "acd141"):
    sys.path.insert(0, str(p))
import bk_common as B  # noqa: E402
import run_gate as G  # noqa: E402

NCYC = B.NCYC


def fvs_worker(job):
    p = G.project(job); out = dict(stand=job["stand_id"], arm=job["arm"], ok=False, note=p.get("note", ""))
    if not p.get("ok") or p.get("empty"):
        out["note"] = out["note"] or "empty"; return out
    out["m"] = [B.metrics(T * B.HA, D * 2.54, H * 0.3048) for T, D, H in p["snap"]]
    out["ok"] = True; out["n_static"] = int(round(p.get("static_b", 0) > 0))
    return out


def acd_worker(job):
    import acd_engine as AE
    work = tempfile.mkdtemp(prefix="bkacd_", dir=job["scratch"]); res = []
    try:
        tr, sd = [], []
        for s in job["stands"]:
            for j in range(len(s["dia"])):
                tr.append(dict(stand_id=s["stand_id"], tree=j + 1, sp=AE.acd_species(s["spcd"][j]), dbh=s["dia"][j] * 2.54,
                               ht=s["ht"][j] * 0.3048 if s["ht"][j] > 0 else np.nan, expf=s["tpa"][j] * B.HA))
            sd.append(dict(stand_id=s["stand_id"], csi=s["csi"], elev_m=s["elev_m"], sdib=s.get("sdib", np.nan), esi=s.get("esi", np.nan), eco=s.get("eco", "")))
        f = {k: os.path.join(work, k + ".csv") for k in ("trees", "stands", "out")}
        pd.DataFrame(tr).to_csv(f["trees"], index=False); pd.DataFrame(sd).to_csv(f["stands"], index=False)
        r = subprocess.run(["Rscript", str(Path.home() / "perseus_me/tracks/acd143/engines/acd143/acd143_bk_chunk.R"), job["repo"], f["trees"], f["stands"], f["out"], str(NCYC)],
                           capture_output=True, text=True, timeout=4 * 3600)
        O = pd.read_csv(f["out"], dtype={"stand_id": str}) if os.path.exists(f["out"]) and os.path.getsize(f["out"]) > 5 else None
        fl = pd.read_csv(f["out"] + ".fail.csv", dtype={"stand_id": str}) if os.path.exists(f["out"] + ".fail.csv") else pd.DataFrame(columns=["stand_id", "note"])
        fails = dict(zip(fl.stand_id, fl.note))
        for s in job["stands"]:
            sid = s["stand_id"]
            if O is None or sid in fails:
                res.append(dict(stand=sid, ok=False, note=fails.get(sid, f"R rc {r.returncode}: {r.stderr[-160:]}"))); continue
            o = O[O.stand_id == sid]
            if sorted(set(o.k)) != list(range(NCYC + 1)) or o.ht.isna().any() or o.dbh.isna().any():
                res.append(dict(stand=sid, ok=False, note="incomplete snapshots or missing size")); continue
            res.append(dict(stand=sid, ok=True, note="", m=[B.metrics(x.expf.values, x.dbh.values, x.ht.values) for _, x in o.groupby("k")]))
    except Exception as e:  # recorded, never silent
        res += [dict(stand=s["stand_id"], ok=False, note=f"error {type(e).__name__}: {e}"[:200]) for s in job["stands"]
                if s["stand_id"] not in {x["stand"] for x in res}]
    finally:
        shutil.rmtree(work, ignore_errors=True)
    return res


def osm_worker(job):
    import osm_engine as OE
    work = tempfile.mkdtemp(prefix="bkosm_", dir=job["scratch"]); res = []
    try:
        br = [(i + 1, s["bgi"], [(s["osm_sp"][j], s["dia"][j] * 2.54, (s["ht"][j] * 0.3048 if s["ht"][j] > 0 else None), s["tpa"][j] * B.HA)
                                 for j in range(len(s["dia"]))]) for i, s in enumerate(job["stands"])]
        rows, bad, rc = OE.run_osm(job["osm"], work, br, NCYC * 5 + 5, 5, tuple(range(NCYC + 1)))
        for i, s in enumerate(job["stands"]):
            R = rows.get(i + 1, {})
            if sorted(R) != list(range(NCYC + 1)):
                res.append(dict(stand=s["stand_id"], ok=False, note=f"{len(R)} cycles (rc {rc}, bad lines {bad})")); continue
            m = []
            for k in range(NCYC + 1):
                a = np.array([(x[2], x[3], x[4]) for x in R[k]], float).reshape(-1, 3)
                m.append(B.metrics(a[:, 2], a[:, 0], a[:, 1]))
            res.append(dict(stand=s["stand_id"], ok=True, note="", m=m))
    except Exception as e:  # recorded, never silent
        res += [dict(stand=s["stand_id"], ok=False, note=f"error {type(e).__name__}: {e}"[:200]) for s in job["stands"]
                if s["stand_id"] not in {x["stand"] for x in res}]
    finally:
        shutil.rmtree(work, ignore_errors=True)
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--engine", required=True, choices=["acd143"]); ap.add_argument("--arms", default="")
    ap.add_argument("--csi", default="csi14", choices=["map"])
    ap.add_argument("--esi-map", default=""); ap.add_argument("--eco-map", default=""); ap.add_argument("--sdib-map", default=""); ap.add_argument("--csi-map", default=""); ap.add_argument("--csi-label", default="")
    ap.add_argument("--tst-from-trt", action="store_true", help="acd141: stand.tst from FIA TRTCD 10 (track C fix C1)")
    ap.add_argument("--inv", required=True); ap.add_argument("--aoi", required=True); ap.add_argument("--host", required=True)
    ap.add_argument("--out", required=True); ap.add_argument("--restricted", required=True)
    ap.add_argument("--workers", type=int, default=int(os.environ.get("SLURM_CPUS_PER_TASK", "4"))); ap.add_argument("--chunk", type=int, default=10)
    ap.add_argument("--limit-plots", type=int, default=0, help="smoke: first N sampled plots by PLT_CN")
    a = ap.parse_args()
    t0 = time.time(); out = Path(a.out); out.mkdir(parents=True, exist_ok=True); rdir = B.restricted(a.restricted)
    hostcfg = yaml.safe_load(Path(a.host).read_text()); H = hostcfg["fvs"]; aoi = json.loads(Path(a.aoi).read_text()); inv = Path(a.inv)
    meta = dict(deviations=[], variants={}); F = G.build_frame(inv, aoi, H, 0, 20261029, meta); S = F["S"]
    groups, rel = B.plot_groups(inv, S.PLT_CN.unique())
    if a.limit_plots:
        keep = sorted(groups[groups.sampled].PLT_CN)[:a.limit_plots]; groups.loc[~groups.PLT_CN.isin(keep), "sampled"] = False
    groups.to_parquet(rdir / "plot_groups.parquet", index=False); os.chmod(rdir / "plot_groups.parquet", 0o600)
    groups.to_csv(rdir / "plot_groups.csv", index=False); os.chmod(rdir / "plot_groups.csv", 0o600)
    if not (out / "groups_release.json").exists():
        (out / "groups_release.json").write_text(json.dumps(rel, indent=1))
        B.fia_percentiles(F, groups).to_csv(out / "fia_percentiles.csv", index=False)
    samp = set(groups[groups.sampled].PLT_CN); Ss = S[S.PLT_CN.isin(samp)]
    em = dict(engine=a.engine, horizon_years=NCYC * 5, step_years=5, sampled_plots=len(samp), stands=int(len(Ss)), ncyc=NCYC)
    runs = {}
    if a.engine == "fvs":
        arms = [x for x in a.arms.split(",") if x]
        keep, kwfun, used = G.arm_setup(arms, F, H, meta, ncyc=NCYC)
        Fs = dict(F); Fs["states"] = {st: dict(d, cd=d["cd"][d["cd"].PLT_CN.isin(samp)]) for st, d in F["states"].items()}
        for arm in keep:
            jobs = [dict(j, ncyc=NCYC) for j in G.stand_jobs(Fs, H, arm, kwfun, ncyc=NCYC)]
            with ProcessPoolExecutor(a.workers) as ex:
                runs[arm] = list(ex.map(fvs_worker, jobs, chunksize=2))
        em["ingrowth"] = "none: no regeneration keywords"; em["fvs_meta"] = {k: meta[k] for k in meta if k.startswith(("variant_", "arm_"))}
        em["deviations"] = meta["deviations"]
    else:
        import tlcore as T
        SS = [s for s in T.stands(F) if s["PLT_CN"] in samp]
        ENG = Path.home() / "perseus_me/tracks/acd143"; assert T.md5(ENG / "engine/AcadianGY.R") == "b137017bd29697712dff17a5423e9026"
        em["pins"] = {"AcadianGY.R": "b137017bd29697712dff17a5423e9026"}; em["wrapper_md5"] = T.md5(ENG / "engines/acd143/acd143_bk_chunk.R")
        em["switches"] = {k: os.environ.get(k) for k in ("ACD143_MORT", "ACD143_CUT", "ACD143_DG", "ACD143_DHT", "ACD143_LREF")}
        base = dict(scratch=os.environ.get("TMPDIR", "/tmp"), repo=str(ENG / "engine/AcadianGY.R"))
        el = [s["elev_ft"] for s in SS if np.isfinite(s["elev_ft"])]; emed = float(np.median(el)) * 0.3048
        rd = lambda f, c: dict(zip(pd.read_csv(f, dtype={"PLT_CN": str}).assign(PLT_CN=lambda d: d.PLT_CN.str.strip()).PLT_CN, pd.read_csv(f, dtype={"PLT_CN": str})[c]))
        cmap = {k: float(v) for k, v in rd(a.csi_map, "csi").items()}; emap = {k: float(v) for k, v in rd(a.esi_map, "csi").items()}
        omap = rd(a.eco_map, "l3"); smap = {k: float(v) for k, v in rd(a.sdib_map, "sdib").items()}
        cnt = dict(esi=0, sdib=0, eco=0)
        for s in SS:
            k = str(s["PLT_CN"]).strip(); s["elev_m"] = s["elev_ft"] * 0.3048 if np.isfinite(s["elev_ft"]) else emed; s["csi"] = cmap[k]
            if k in emap and np.isfinite(emap[k]): s["esi"] = emap[k]; cnt["esi"] += 1
            if k in smap and np.isfinite(smap[k]): s["sdib"] = smap[k]; cnt["sdib"] += 1
            if k in omap and isinstance(omap[k], str): s["eco"] = omap[k]; cnt["eco"] += 1
        cs = np.array([s["csi"] for s in SS])
        em.update(csi_mode="map", input_coverage=cnt, stands_total=len(SS), csi_quantiles_m=dict(zip(["p05", "p50", "p95"], np.quantile(cs, [.05, .5, .95]).round(2).tolist())),
                  elev_median_fill_m=emed, ingrowth="AcadianGY 12.5.1 + 14.3 switches, ingrowth at 5.0 cm (acd143 wrapper)", maps={x: T.md5(getattr(a, x)) for x in ("csi_map", "esi_map", "eco_map", "sdib_map")})
        fn = acd_worker; arm = a.csi_label or "acd_v143_A0"
        jobs = [dict(base, stands=SS[i:i + a.chunk]) for i in range(0, len(SS), a.chunk)]
        with ProcessPoolExecutor(a.workers) as ex:
            runs[arm] = [r for ch in ex.map(fn, jobs) for r in ch]
    for arm, R in runs.items():
        V, nbad = B.plot_values(R, Ss, groups)
        f = rdir / f"plot_values__{a.engine}__{arm}.parquet"; V.to_parquet(f, index=False); os.chmod(f, 0o600)
        g = B.group_means(V, a.engine, arm); g.to_csv(out / f"traj__{a.engine}__{arm}.csv", index=False)
        m = dict(em, arm=arm, stands_ok=int(sum(r["ok"] for r in R)), stands_failed=int(sum(not r["ok"] for r in R)),
                 failures=pd.Series([r["note"] for r in R if not r["ok"]]).value_counts().head(8).to_dict(),
                 plots_dropped_failed_stand=nbad, plots_with_values=int(V.PLT_CN.nunique()), wall_s=round(time.time() - t0, 1))
        (out / f"meta__{a.engine}__{arm}.json").write_text(json.dumps(m, indent=1, default=str))
        print(arm, json.dumps({k: m[k] for k in ("stands_ok", "stands_failed", "failures", "plots_with_values", "wall_s")}, default=str), flush=True)


if __name__ == "__main__":
    main()
