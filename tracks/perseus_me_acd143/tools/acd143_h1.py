"""acd143 A2 copy of tools/acd142/tools/hindcast_all/run_treelist_h1.py (md5 cf23a299e0134493c8b35fa0ef5ce735): engine acd143 arm A0 only, ESI, SDImax and L3 maps by visit 1 PLT_CN."""
#!/usr/bin/env python3
"""H1 hindcast runner for the tree list engines OSM 2.26.1 and AcadianGY 14.1 (docs/PERSEUS_ME_HINDCAST_ALL_ADDENDUM.md).

Each H1 chain's visit 1 tree list (live, DIA >= 1 in, DRYBIO_AG and TPA_UNADJ present: the selection of
engines/fvs/run_hindcast.py) is projected without harvest from the visit 1 inventory year, the plot as one stand at
TPA_UNADJ x 2.4710538 stems ha-1.
  osm     one continuous OSM run of 35 yr in 5 yr cycles (the continuous arm of engines/osm/osm_engine.py), tree lists at
          0, 5, ..., 30 yr; the aggregator interpolates to the visit offsets
  acd141  the release configuration of engines/acd141/acd141_chunk.R through tools/hindcast_all/acd141_h1_chunk.R, one
          snapshot per annual step to 30 yr; --csi csi14 (14 m) or sicond (SICOND x 0.3048 where SIBASE is 50, else 14 m)
Biomass and carbon (tlcore convention): visit 1 trees by the ratio emulator from their own DRYBIO_AG and their own
CARBON_AG / DRYBIO_AG; recruits by the absolute emulator (zero below 2.54 cm) and the species mean carbon ratio. Weights:
visit 1 trees w1 / TPA_UNADJ (aggregate_h1.observed), recruits ADJ_FACTOR_SUBP of the chain stratum.

Output (restricted, never committed): <out>/<engine>__<arm>__chain.parquet with chain_id, offset, agb_full, agc_full,
agb_surv, agc_surv (lb/ac, plot level, adjusted) and <out>/<engine>__<arm>_meta.json. Prints counts only.
"""
import argparse, hashlib, json, os, shutil, subprocess, sys, tempfile, time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
import pandas as pd
import yaml

HERE = Path.home() / "perseus_me/tracks/acd143/engines/acd143"; ROOT = Path.home() / "perseus_me/tracks/G"
for p in ("workflow/scripts", "engines/fvs", "engines/treelist", "engines/osm", "engines/acd141", "tools/hindcast"):
    sys.path.insert(0, str(ROOT / p))
import pairs as PG  # noqa: E402
import sprout_diag as SD  # noqa: E402
import tlcore as T  # noqa: E402
import aggregate_h1 as AG  # noqa: E402

HA = 2.4710538


def md5(p):
    return hashlib.md5(Path(p).read_bytes()).hexdigest()


def values(s, tab, val):
    """agb_full, agc_full, agb_surv, agc_surv (lb/ac, plot level) of one record table (origin, spcd, S, D, H)"""
    o = tab.origin.values.astype(int)
    B = val(o, tab.spcd.values, tab.D.values, tab.H.values)
    k = np.where(o >= 0, s["k"][np.maximum(o, 0)], s["k_rec"])
    cf = np.where(o >= 0, s["cf"][np.maximum(o, 0)], [s["cf_rec"](int(x)) for x in tab.spcd.values])
    x = k * tab.S.values / HA * B
    sv = o >= 0
    return float(x.sum()), float((x * cf).sum()), float(x[sv].sum()), float((x * cf)[sv].sum())


def finish(s, tabs, offs, coef, coef_abs):
    """per chain rows from the engine's record tables at offsets offs (tabs[0] is the engine's year 0 table)"""
    D0, H0 = T.year0_size(s, tabs[0])
    if np.isnan(D0).any() or np.isnan(H0).any():
        return None, "year 0 size missing"
    val = T.Valuer(s, coef, coef_abs, D0, H0)
    return [(s["chain_id"], o) + values(s, t, val) for o, t in zip(offs, tabs)], ""


def zero_rows(s, offs):
    return [(s["chain_id"], o, 0.0, 0.0, 0.0, 0.0) for o in offs]


def osm_worker(job):
    import osm_engine as OE
    ncyc = job["ncyc"]; offs = [5 * k for k in range(ncyc + 1)]
    work = tempfile.mkdtemp(prefix="hcosm_", dir=job["scratch"]); res = []
    try:
        run = [s for s in job["stands"] if len(s["dia"])]
        for s in job["stands"]:
            if not len(s["dia"]):
                res.append(dict(chain_id=s["chain_id"], ok=True, note="no_t1_trees", rows=zero_rows(s, offs)))
        inp = {i + 1: [(s["osm_sp"][j], s["dia"][j] * 2.54, (s["ht"][j] * 0.3048 if s["ht"][j] > 0 else None), s["tpa"][j] * HA)
                       for j in range(len(s["dia"]))] for i, s in enumerate(run)}
        rows, bad, rc = OE.run_osm(job["osm"], work, [(i, s["bgi"], inp[i]) for i, s in zip(inp, run)], ncyc * 5 + 5, 5,
                                   tuple(range(ncyc + 1))) if run else ({}, 0, 0)
        for i, s in zip(inp, run):
            R = rows.get(i, {})
            if sorted(R) != list(range(ncyc + 1)):
                res.append(dict(chain_id=s["chain_id"], ok=False, note=f"{len(R)} cycles (rc {rc}, bad lines {bad})")); continue
            c0 = OE.collapse(R[0]); ids0 = set(c0)
            note = OE.check_cycle0(inp[i], c0)
            if note:
                res.append(dict(chain_id=s["chain_id"], ok=False, note=note)); continue
            tabs = []
            CS = OE.mort_chain([OE.collapse(R[k]) for k in range(ncyc + 1)], OE.mort_scalar(), 5)   # Track B mortcal; c = 1: unchanged
            for k in range(ncyc + 1):
                c = CS[k]; o, sp = [], []
                for tid, (osp, D, H, S) in c.items():
                    if tid in ids0:
                        o.append(-tid - 1); sp.append(int(s["spcd"][-tid - 1]))
                    else:
                        o.append(-1); sp.append(int(job["rev"].get(osp, 100 if osp in OE.SOFT else 300)))
                tabs.append(pd.DataFrame(dict(origin=o, spcd=sp, S=[v[3] for v in c.values()], D=[v[1] for v in c.values()],
                                              H=[v[2] for v in c.values()])))
            r, note = finish(s, tabs, offs, job["coef"], job["coef_abs"])
            res.append(dict(chain_id=s["chain_id"], ok=r is not None, note=note, rows=r))
    except Exception as e:  # recorded, never silent
        done = {x["chain_id"] for x in res}
        res += [dict(chain_id=s["chain_id"], ok=False, note=f"error {type(e).__name__}: {e}"[:200]) for s in job["stands"] if s["chain_id"] not in done]
    finally:
        shutil.rmtree(work, ignore_errors=True)
    return res


def acd_worker(job):
    import acd_engine as AE
    ny = job["nyears"]; offs = list(range(ny + 1))
    work = tempfile.mkdtemp(prefix="hcacd_", dir=job["scratch"]); res = []
    try:
        run = [s for s in job["stands"] if len(s["dia"])]
        for s in job["stands"]:
            if not len(s["dia"]):
                res.append(dict(chain_id=s["chain_id"], ok=True, note="no_t1_trees", rows=zero_rows(s, offs)))
        tr, sd = [], []
        sid = {s["chain_id"]: f"S{i}" for i, s in enumerate(run)}     # local ids: R would read a CN as a double
        for s in run:
            for j in range(len(s["dia"])):
                tr.append(dict(stand_id=sid[s["chain_id"]], tree=j + 1, sp=AE.acd_species(s["spcd"][j]), dbh=s["dia"][j] * 2.54,
                               ht=s["ht"][j] * 0.3048 if s["ht"][j] > 0 else np.nan, expf=s["tpa"][j] * HA))
            sd.append(dict(stand_id=sid[s["chain_id"]], csi=s["csi"], elev_m=s["elev_m"], sdib=s.get("sdib", np.nan), esi=s.get("esi", np.nan), eco=s.get("eco", "")))
        f = {k: os.path.join(work, k + ".csv") for k in ("trees", "stands", "out")}
        if run:
            pd.DataFrame(tr).to_csv(f["trees"], index=False); pd.DataFrame(sd).to_csv(f["stands"], index=False)
            r = subprocess.run(["Rscript", str(HERE / "acd143_h1_chunk.R"), job["repo"], f["trees"], f["stands"], f["out"], str(ny)],
                               capture_output=True, text=True, timeout=4 * 3600)
            O = pd.read_csv(f["out"], dtype={"stand_id": str}) if os.path.exists(f["out"]) and os.path.getsize(f["out"]) > 5 else None
            fl = pd.read_csv(f["out"] + ".fail.csv", dtype={"stand_id": str}) if os.path.exists(f["out"] + ".fail.csv") else pd.DataFrame(columns=["stand_id", "note"])
            fails = dict(zip(fl.stand_id, fl.note))
            G = dict(tuple(O.groupby("stand_id"))) if O is not None else {}
        for s in run:
            cid = s["chain_id"]; lid = sid[cid]
            if lid in fails or lid not in G:
                res.append(dict(chain_id=cid, ok=False, note=fails.get(lid, f"R rc {r.returncode}: {r.stderr[-160:]}"))); continue
            o = G[lid]; m = len(s["dia"])
            if sorted(set(o.yr)) != offs or o.ht.isna().any() or o.dbh.isna().any():
                res.append(dict(chain_id=cid, ok=False, note="incomplete snapshots or missing size")); continue
            tabs = []
            for y, x in o.groupby("yr", sort=True):
                org = np.where(x.tree.values <= m, x.tree.values - 1, -1)
                spc = np.where(org >= 0, s["spcd"][np.maximum(org, 0)], [AE.acd_to_spcd(c) for c in x.sp.values])
                tabs.append(pd.DataFrame(dict(origin=org, spcd=spc, S=x.expf.values, D=x.dbh.values, H=x.ht.values)))
            rr, note = finish(s, tabs, offs, job["coef"], job["coef_abs"])
            res.append(dict(chain_id=cid, ok=rr is not None, note=note, rows=rr))
    except Exception as e:  # recorded, never silent
        done = {x["chain_id"] for x in res}
        res += [dict(chain_id=s["chain_id"], ok=False, note=f"error {type(e).__name__}: {e}"[:200]) for s in job["stands"] if s["chain_id"] not in done]
    finally:
        shutil.rmtree(work, ignore_errors=True)
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--restricted", required=True); ap.add_argument("--cfg", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--engine", required=True, choices=["acd143"]); ap.add_argument("--csi", default="csi14", choices=["csi14", "sicond"])
    ap.add_argument("--host", default=str(ROOT / "profiles/firebreather/host.yaml")); ap.add_argument("--esi-map", required=True); ap.add_argument("--eco-map", required=True); ap.add_argument("--sdib-map", required=True)
    ap.add_argument("--workers", type=int, default=int(os.environ.get("SLURM_CPUS_PER_TASK", "4")))
    ap.add_argument("--chunk", type=int, default=0); ap.add_argument("--max-chains", type=int, default=0)
    ap.add_argument("--chains-file", default="", help="MPI v2.3 track C cross-fitting: file of chain_id values (one per line); only these chains are projected (emulator and weights unchanged)")
    ap.add_argument("--tst-from-trt", action="store_true", help="acd141 with --csi sicond: arm acd_v141site, stand.tst and managed0 "
                    "from FIA TRTCD 10 on the visit 1 condition (engines/acd141/acd_site.py; MPI v2.1 F3)")
    a = ap.parse_args()
    if "restricted" not in a.restricted or "restricted" not in a.out:
        raise SystemExit("refused: inputs and outputs of the hindcast runner live in the restricted folder")
    t0 = time.time()
    cfg = yaml.safe_load(Path(a.cfg).read_text()); hostcfg = yaml.safe_load(Path(a.host).read_text())
    ENG = Path.home() / "perseus_me/tracks/acd143"; pins = {"AcadianGY.R": md5(ENG / "engine/AcadianGY.R"), "acd143_h1_chunk.R": md5(ENG / "engines/acd143/acd143_h1_chunk.R")}
    assert pins["AcadianGY.R"] == "b137017bd29697712dff17a5423e9026"
    hmax = int(cfg["horizon_max_years"])
    Rd = Path(a.restricted); out = Path(a.out); out.mkdir(parents=True, exist_ok=True); os.chmod(out, 0o700)
    B = Rd / "inventory_1999_2003"
    Vall = pd.read_parquet(Rd / "chains.parquet")
    V = Vall[Vall.valid_primary]
    nv = V.groupby("chain_id").visit.max()
    V = V[V.chain_id.isin(set(nv[nv >= 2].index)) & V.v2_in_design]
    ids = sorted(V.chain_id.unique())
    if a.max_chains:
        ids = ids[: a.max_chains]
    if a.chains_file:
        keep_ = {x.strip() for x in Path(a.chains_file).read_text().split() if x.strip()}; ids = [c for c in ids if str(c) in keep_]
    Tt = pd.read_parquet(Rd / "obs_trees.parquet"); pl = pd.read_parquet(B / "plots.parquet"); cd = pd.read_parquet(B / "conds.parquet")
    v1 = V[V.visit == 1]
    live = (Tt.STATUSCD == 1) & (Tt.DIA >= 1) & Tt.DRYBIO_AG.notna() & Tt.TPA_UNADJ.notna()
    t1 = Tt[Tt.PLT_CN.isin(set(v1.PLT_CN)) & live]
    later = Tt[Tt.PLT_CN.isin(set(V.PLT_CN[V.visit >= 2])) & live]
    fd = pd.concat([t1[["SPCD", "DIA", "HT", "DRYBIO_AG"]], later[["SPCD", "DIA", "HT", "DRYBIO_AG"]]])
    coef = PG.fit_emulator(fd.rename(columns={"DRYBIO_AG": "B"}).query("HT > 0 and B > 0"))   # the run_hindcast.py fit
    coef_abs = SD.fit_abs(fd)
    # weights and carbon ratios of the visit 1 trees: the aggregator's own observed() (identical w1 and cf1)
    ev = int(cfg["design"]["evalid"])
    S = pd.read_parquet(B / "strata.parquet"); S = S[S.EVALID == ev]
    Vh = Vall[Vall.chain_id.isin(set(ids))].copy(); Vh["MACRO_BREAKPOINT_DIA"] = Vh.PLT_CN.map(dict(zip(pl.CN, pl.MACRO_BREAKPOINT_DIA)))
    _, W, _ = AG.observed(Vh, Tt[Tt.chain_id.isin(set(ids))], S)
    sp1 = t1.set_index("CN").SPCD
    cfs = pd.DataFrame({"cf": W.cf1, "SPCD": W.index.map(sp1)}).dropna()
    nmin = int(cfg["recruit_cf_min_trees"])
    g = cfs.groupby("SPCD").cf.agg(["mean", "size"]); cf_sp = g[g["size"] >= nmin]["mean"].to_dict()
    cf_grp = cfs.assign(grp=np.where(cfs.SPCD < 300, -1, -2)).groupby("grp").cf.mean().to_dict()
    cf_rec = CfRec(cf_sp, cf_grp)
    adj_subp = S.set_index("STRATUM_CN").ADJ_FACTOR_SUBP
    cs = Vall.groupby("chain_id").STRATUM_CN.first()
    c1 = cd[cd.PLT_CN.isin(set(v1.PLT_CN)) & (cd.COND_STATUS_CD == 1)].copy(); c1["_neg"] = -c1.CONDPROP_UNADJ
    c1 = c1.sort_values(["_neg", "CONDID"], kind="mergesort").groupby("PLT_CN", sort=False).head(1)
    elev = dict(zip(pl.CN, pl.ELEV)); tg = dict(tuple(t1.groupby("PLT_CN"))); p1 = dict(zip(v1.chain_id, v1.PLT_CN))
    SS = []
    for cid in ids:
        t = tg.get(p1[cid], t1.iloc[:0])
        SS.append(dict(chain_id=cid, PLT_CN=p1[cid], spcd=t.SPCD.astype(int).values, dia=t.DIA.astype(float).values,
                       ht=t.HT.fillna(0).astype(float).values, tpa=t.TPA_UNADJ.astype(float).values, b0=t.DRYBIO_AG.astype(float).values,
                       k=(t.CN.map(W.w1) / t.TPA_UNADJ).astype(float).values, cf=t.CN.map(W.cf1).astype(float).values,
                       k_rec=float(adj_subp[cs[cid]]), cf_rec=cf_rec, elev_ft=float(elev.get(p1[cid], np.nan))))
    meta = dict(engine=a.engine, chains=len(SS), pins=pins, horizon_max_years=hmax, recruit_cf_species=len(cf_sp),
                recruit_cf_groups={str(k): v for k, v in cf_grp.items()}, emulator={str(k): v for k, v in coef.items()},
                emulator_abs={str(k): v for k, v in coef_abs.items()}, k_nan_trees=int(sum(np.isnan(s["k"]).sum() for s in SS)))
    base = dict(scratch=os.environ.get("TMPDIR", "/tmp"), coef=coef, coef_abs=coef_abs)
    if a.engine == "osm":
        import osm_engine as OE
        arm = "continuous" + ("_mortcal" if float(os.environ.get("OSM_MORT_SCALAR", "1")) != 1.0 else "")
        fw, rev = OE.load_xwalk(os.path.expanduser(ecfg["pins"]["crosswalk"]["path"]))
        bmap, bsrc, bmed = OE.bgi_map([s["PLT_CN"] for s in SS], os.path.expanduser(ecfg["pins"]["bgi_lookup"]["path"]),
                                      Path(os.path.expanduser(hostcfg["fia_root"])) / "ME_PLOT.csv")
        for s in SS:
            s["osm_sp"] = [OE.osm_species(x, fw) for x in s["spcd"]]; s["bgi"] = bmap[s["PLT_CN"]]
        meta.update(bgi_source=bsrc, bgi_median_fill=bmed, osm_years=hmax + 5, ypc=5)
        base.update(osm=os.path.expanduser(ecfg["pins"]["binary"]["path"]), rev=rev, ncyc=hmax // 5)
        fn, chunk = osm_worker, a.chunk or 25
    else:
        arm = "acd143_A0"
        el = [s["elev_ft"] for s in SS if np.isfinite(s["elev_ft"])]; emed = float(np.median(el)) * 0.3048
        fc = None
        if a.csi == "sicond":
            fc = pd.read_csv(Path(cfg["fia_root"], "ME_COND.csv"), usecols=["PLT_CN", "CONDID", "SICOND", "SIBASE"], dtype={"PLT_CN": str})
            fc = fc.merge(c1[["PLT_CN", "CONDID"]], on=["PLT_CN", "CONDID"]).set_index("PLT_CN")
        n = {"csi14": 0, "sicond": 0, "sicond_fallback_14": 0}
        for s in SS:
            s["elev_m"] = s["elev_ft"] * 0.3048 if np.isfinite(s["elev_ft"]) else emed; s["csi"] = 14.0
            if fc is None:
                n["csi14"] += 1; continue
            r = fc.loc[s["PLT_CN"]] if s["PLT_CN"] in fc.index else None
            if r is not None and pd.notna(r.SICOND) and r.SICOND > 0 and pd.notna(r.SIBASE) and int(r.SIBASE) == 50:
                s["csi"] = float(r.SICOND) * 0.3048; n["sicond"] += 1
            else:
                n["sicond_fallback_14"] += 1
        if a.tst_from_trt:          # MPI v2.1 F3: track C site driver on the condition selected above (c1)
            if a.csi != "sicond":
                raise SystemExit("--tst-from-trt needs --csi sicond (arm acd_v141site)")
            sys.path.insert(0, str(ROOT / "engines" / "acd141")); import acd_site as AS
            ct = AS.cond_table(cfg["fia_root"], "ME").set_index("stand_id")
            k1 = dict(zip(c1.PLT_CN, c1.PLT_CN.astype(str).str.strip() + "_" + c1.CONDID.astype(int).astype(str)))
            ntst = nman = 0
            for s in SS:
                r = ct.loc[k1[s["PLT_CN"]]] if s["PLT_CN"] in k1 and k1[s["PLT_CN"]] in ct.index else None
                s["tst0"] = float(r.tst0) if r is not None and np.isfinite(r.tst0) else np.nan
                s["managed0"] = bool(r is not None and any(pd.notna(r[f"TRTCD{i}"]) and int(r[f"TRTCD{i}"]) == 10 for i in (1, 2, 3)))
                ntst += int(np.isfinite(s["tst0"])); nman += int(s["managed0"])
            arm = "acd_v141site"; n.update(tst_chains=ntst, managed0_chains=nman)
        meta.update(csi_mode=a.csi, csi_counts=n, elev_median_fill_m=emed, nyears=hmax, managed0="from TRTCD 10" if a.tst_from_trt else False,
                    ingrowth="AcadianGY 12.5.1 + 14.3 switches, ingrowth at 5.0 cm (acd143 wrapper)")
        rd = lambda f, c: dict(zip(pd.read_csv(f, dtype={"PLT_CN": str}).PLT_CN.str.strip(), pd.read_csv(f, dtype={"PLT_CN": str})[c]))
        emap = {k: float(v) for k, v in rd(a.esi_map, "esi").items()}; omap = rd(a.eco_map, "l3"); smap = {k: float(v) for k, v in rd(a.sdib_map, "sdib").items()}
        cnt = dict(esi=0, sdib=0, eco=0)
        for s in SS:
            k = str(s["PLT_CN"]).strip()
            if k in emap and np.isfinite(emap[k]): s["esi"] = emap[k]; cnt["esi"] += 1
            if k in smap and np.isfinite(smap[k]): s["sdib"] = smap[k]; cnt["sdib"] += 1
            if k in omap and isinstance(omap[k], str): s["eco"] = omap[k]; cnt["eco"] += 1
        meta.update(input_coverage=cnt, maps={x: md5(getattr(a, x)) for x in ("esi_map", "eco_map", "sdib_map")})
        base.update(repo=str(ENG / "engine/AcadianGY.R"), nyears=hmax)
        fn, chunk = acd_worker, a.chunk or 10
    jobs = [dict(base, stands=SS[i:i + chunk]) for i in range(0, len(SS), chunk)]
    with ProcessPoolExecutor(a.workers) as ex:
        res = [r for ch in ex.map(fn, jobs) for r in ch]
    rows = [x for r in res if r["ok"] for x in r["rows"]]
    df = pd.DataFrame(rows, columns=["chain_id", "offset", "agb_full", "agc_full", "agb_surv", "agc_surv"])
    f = out / f"{a.engine}__{arm}__chain.parquet"
    df.to_parquet(f, index=False)
    meta.update(arm=arm, chains_ok=int(sum(r["ok"] for r in res)), chains_failed=int(sum(not r["ok"] for r in res)),
                chains_no_t1_trees=int(sum(r.get("note") == "no_t1_trees" for r in res)),
                failure_notes=pd.Series([r["note"] for r in res if not r["ok"]]).str.slice(0, 160).value_counts().to_dict(),
                wall_s=round(time.time() - t0, 1), values_md5=md5(f))
    (out / f"{a.engine}__{arm}_meta.json").write_text(json.dumps(meta, indent=1, default=str))
    for x in out.iterdir():
        os.chmod(x, 0o600)
    print(a.engine, arm, "chains", meta["chains"], "ok", meta["chains_ok"], "failed", meta["chains_failed"], meta["failure_notes"],
          "wall_s", meta["wall_s"], flush=True)


class CfRec:
    """carbon to biomass ratio of a recruit: species mean (>= n trees) else softwood / hardwood mean (picklable)"""
    def __init__(self, sp, grp):
        self.sp, self.grp = sp, grp

    def __call__(self, spcd):
        return self.sp.get(spcd, self.grp[-1 if spcd < 300 else -2])


if __name__ == "__main__":
    main()
