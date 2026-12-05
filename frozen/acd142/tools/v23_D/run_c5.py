#!/usr/bin/env python3
"""PERSEUS-ME v2.3 track D: one cycle projections of pair tree lists with the migrated C2 pair adapters, on firebreather.

Engines (docs/PERSEUS_ME_V23_D_PREREG.md section 4):
  fvs     arms default, fvsmodern_bayes, study_recal: engines/fvs/pairs.py make_jobs / run_pair (pinned FVSne)
  fvsacd  arm acd_default: the same runner with the pinned FVSacd binary on the NE keyfile
  osm     arm continuous: engines/treelist/run_pairs_treelist.py osm_chunk (OSM 2.26.1)
  acd141  arm acd_v141 (csi 14 m): AcadianGY 14.1 pair runner; --managed adds stand.managed TRUE and tst0 0 (thinning term)
Set: --set treated (track D residual lists) or --set repro (the first N C2 holdout pairs by sorted pair id, t1 lists, to
compare with the registered pair_rows). Registered fill values (si_med, age_med over the C2 gate table) and the registered
emulator (pairs/me_state_std/emulator_built.json) are used for both sets. Writes OUT/pair_rows.csv (mode 700 folder).
"""
import argparse, json, os, sys, time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parents[2]
for p in (ROOT / "engines" / "treelist", ROOT / "engines" / "osm", ROOT / "engines" / "acd141", ROOT / "engines" / "fvs", ROOT / "workflow" / "scripts"):
    sys.path.insert(0, str(p))
import pairs as PG  # noqa: E402
import arms as A  # noqa: E402
import run_pairs_treelist as RPT  # noqa: E402
import sprout_diag as SD  # noqa: E402

HA = 2.4710538
PME = Path.home() / "perseus_me"; ENG = PME / "me_state/v23_D/work/eng"
PINS = dict(FVSne="d764e6776d57d0e626cd2d447c4dad70", FVSacd="bb7b1901e973b2b3f7a6b974ae235aab", osm="6ae5235b50019dd80fa253ed284b27c9",
            xwalk="973eec6704576d56a14dc32a7fe2685f", bgi="393658e9a6fb933d3f518af135b328a3", kf="4804454a8aff48e948f659965fd597ee",
            nejson="e8f0c9ea15b0c733691e70772a59eeec")
FVS_MODERN = Path.home() / "mmframe/fvs_modern_kf"


def acd_chunk(job):
    """engines/treelist/run_pairs_treelist.py acd_chunk with per stand managed0 and tst0 (track D thinning state)"""
    import subprocess, tempfile, shutil
    import acd_engine as AE
    work = tempfile.mkdtemp(prefix="acdp_", dir=job["scratch"]); out = []
    try:
        tr, sd = [], []
        for i, p in enumerate(job["pairs"]):
            for j, (s, d, h, t) in enumerate(zip(p["SPCD"], p["DIA"], p["HT"], p["TPA"])):
                tr.append(dict(stand_id=str(i), tree=j + 1, sp=AE.acd_species(s), dbh=d * 2.54, ht=h * 0.3048 if h > 0 else np.nan, expf=t * HA))
            if p["SPCD"]:
                r = dict(stand_id=str(i), csi=p.get("csi", job["csi"]), elev_m=p["elev_m"], managed0=bool(job["managed"]), nyears=job["cycle"])
                if job["managed"]:
                    r["tst0"] = 0.0
                sd.append(r)
        f = {k: os.path.join(work, f"{k}.csv") for k in ("trees", "stands", "out")}
        pd.DataFrame(tr).to_csv(f["trees"], index=False); pd.DataFrame(sd).to_csv(f["stands"], index=False)
        r = subprocess.run(["Rscript", job["pairs_r"], job["repo"], f["trees"], f["stands"], f["out"]], capture_output=True, text=True, timeout=3 * 3600)
        O = pd.read_csv(f["out"], dtype={"stand_id": str}) if os.path.exists(f["out"]) and os.path.getsize(f["out"]) > 5 else pd.DataFrame()
        for i, p in enumerate(job["pairs"]):
            o = dict(pair_id=p["pair_id"], ok=False, note="")
            if not p["SPCD"]:
                o.update(ok=True, fvs_surv=0.0, fvs_mort=0.0, eng_ingr=0.0, note="no_t1_trees"); out.append(o); continue
            x = O[O.stand_id == str(i)] if len(O) else O
            if x.empty:
                o["note"] = f"no output (rc {r.returncode}) {r.stderr[-150:]}"; out.append(o); continue
            m = len(p["SPCD"]); a = x[x.k == 0].set_index("tree"); b = x[x.k == 1].set_index("tree")
            ids = list(range(1, m + 1))
            D1, H1, T1 = a.loc[ids, "dbh"].values, a.loc[ids, "ht"].values, a.loc[ids, "expf"].values / HA
            D2, H2, T2 = b.loc[ids, "dbh"].values, b.loc[ids, "ht"].values, b.loc[ids, "expf"].values / HA
            b1 = np.array(p["B"]); b2 = RPT.value(p["SPCD"], D1, H1, D2, H2, b1, job["coef"])
            rc_ = b[b.index > m]
            ing = sum(e / HA * RPT.absval(AE.acd_to_spcd(s), d, h, job["ca"]) for s, d, h, e in zip(rc_.sp, rc_.dbh, rc_.ht, rc_.expf))
            o.update(ok=True, fvs_surv=float(np.sum(T2 * (b2 - b1))), fvs_mort=float(np.sum((T1 - T2) * b1)), eng_ingr=float(ing),
                     eng_B1=float(np.sum(T1 * b1)))
            out.append(o)
    except Exception as e:  # recorded, never silent
        out = [dict(pair_id=p["pair_id"], ok=False, note=f"error {type(e).__name__}: {e}"[:200]) for p in job["pairs"]]
    finally:
        shutil.rmtree(work, ignore_errors=True)
    return out


def md5(p):
    return A.md5_file(p)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--engine", required=True, choices=["fvs", "fvsacd", "osm", "acd141"]); ap.add_argument("--set", required=True, choices=["treated", "repro"])
    ap.add_argument("--n-repro", type=int, default=40); ap.add_argument("--workers", type=int, default=2); ap.add_argument("--chunk", type=int, default=10)
    ap.add_argument("--managed", action="store_true"); ap.add_argument("--arms", default="default,fvsmodern_bayes,study_recal")
    ap.add_argument("--fia-root", default=str(Path.home() / "fia_data")); ap.add_argument("--out", required=True)
    ap.add_argument("--limit", type=int, default=0); ap.add_argument("--bin", default="")
    a = ap.parse_args()
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True); os.chmod(out, 0o700)
    scratch = str(PME / "me_state/v23_D/work/tmp"); os.makedirs(scratch, exist_ok=True)
    t0 = time.time()
    PB = pd.read_csv(PME / "pairs/me_state_std/pairs_built.csv", dtype={"pair_id": str, "t1_id": str})
    PBp = PG.prepare(PB); si_med, age_med = float(PBp.si_med.iloc[0]), float(PBp.age_med.iloc[0])
    coef = {int(k): tuple(v) for k, v in json.loads((PME / "pairs/me_state_std/emulator_built.json").read_text()).items()}
    TB = pd.read_csv(PME / "pairs/me_state_std/trees_built.csv", dtype={"pair_id": str, "tree_cn": str})
    if a.set == "treated":
        R = PME / "me_state/v23_D/restricted/build"
        P = pd.read_csv(R / "treated_pairs.csv", dtype={"pair_id": str, "t1_id": str})
        T = pd.read_csv(R / "treated_trees.csv", dtype={"pair_id": str, "tree_cn": str})
    else:
        P = PBp[PBp.half == "hold"].sort_values("pair_id").head(a.n_repro).drop(columns=["si_med", "age_med", "cls", "half"])
        T = TB[TB.pair_id.isin(set(P.pair_id))]
    if a.limit:
        P = P.head(a.limit)
    P = P.copy(); P["si_med"] = si_med; P["age_med"] = age_med
    tg = dict(tuple(T.groupby("pair_id")))
    meta = dict(engine=a.engine, set=a.set, pairs=len(P), managed=a.managed, si_med=si_med, age_med=age_med)
    if a.engine in ("fvs", "fvsacd"):
        assert md5(FVS_MODERN / "calibration/python/inventory_keyfile.py") == PINS["kf"]
        assert md5(FVS_MODERN / "config/calibrated/ne.json") == PINS["nejson"]
        b = "FVSne" if a.engine == "fvs" else "FVSacd"
        if a.bin:      # firebreather build (the pinned binaries need AVX-512; this host has none): md5 recorded, deviation
            binary = Path(a.bin); meta["binary"] = str(binary); meta["binary_md5"] = md5(binary); meta["deviation"] = f"pinned {b} {PINS[b]} not runnable here"
        else:
            assert md5(ENG / "bin" / b) == PINS[b]; binary = ENG / "bin" / f"run_{b}"; meta["binary_md5"] = PINS[b]
        arms = a.arms.split(",") if a.engine == "fvs" else ["acd_default"]
        cfg = yaml.safe_load((ROOT / "config/fvs/arms.yaml").read_text())
        rows = A.load_settings(ROOT / cfg["study_recal"]["settings"], cfg["study_recal"]["settings_md5"])
        import run_gate as RG
        cal = RG.cal_keywords("ne", str(FVS_MODERN)) if set(arms) - {"default", "acd_default"} else ""
        if "study_recal" in arms:
            A.check_base_block("ne", cal, cfg)
        meta["calibrated_block_md5"] = A.md5_text(cal)

        def kwfun(arm, inv_year, cyc):
            return A.keywords(arm, "ne", "ME", cal, rows, inv_year, 1, cyc)
        jobs = PG.make_jobs("ne", P, tg, coef, arms, kwfun, binary, FVS_MODERN / "calibration/python", scratch)
        with ProcessPoolExecutor(a.workers) as ex:
            Rw = pd.DataFrame(list(ex.map(PG.run_pair, jobs, chunksize=8)))
        Rw["arm"] = [j["arm"] for j in jobs]; Rw["cycle"] = [j["cycle"] for j in jobs]
        Rw["eng_B1"] = Rw.get("fvs_B1")
    else:
        ca = SD.fit_abs(TB)          # registered: fitted on the gate pairs' t1 trees (run_pairs_treelist)
        pp = []
        if a.engine == "osm":
            import osm_engine as OE
            assert md5(ENG / "osm/OSM.ConsoleApp") == PINS["osm"]
            assert md5(ENG / "osmwork/acadian_species_crosswalk.csv") == PINS["xwalk"] and md5(ENG / "osmwork/acd_plt_cn_lookup_with_bgi_csi.csv") == PINS["bgi"]
            fw, rev = OE.load_xwalk(str(ENG / "osmwork/acadian_species_crosswalk.csv"))
            bmap, bsrc, bmed = OE.bgi_map([str(x).strip() for x in P.t1_id], str(ENG / "osmwork/acd_plt_cn_lookup_with_bgi_csi.csv"), Path(a.fia_root) / "ME_PLOT.csv")
            meta["bgi"] = dict(source_pairs=bsrc, median_fill=bmed)
            base = dict(scratch=scratch, coef=coef, ca=ca, osm=str(ENG / "osm/OSM.ConsoleApp"), fw=fw, rev=rev); fn = RPT.osm_chunk
        else:
            ey = yaml.safe_load((ROOT / "engines/acd141/engine.yaml").read_text())
            base = dict(scratch=scratch, coef=coef, ca=ca, repo=str(ENG / "fvs-acd"), pairs_r=str(ROOT / "engines/acd141/acd141_pairs.R"),
                        csi=float(ey["csi_m"]), managed=a.managed); fn = acd_chunk
        for r in P.itertuples():
            t = tg.get(r.pair_id)
            d = dict(pair_id=r.pair_id, cycle=PG.cycle_of(r.REMPER), SPCD=[], DIA=[], HT=[], TPA=[], B=[],
                     elev_m=float(r.ELEV) * 0.3048 if pd.notna(r.ELEV) else 1000 * 0.3048)
            if t is not None:
                d.update(SPCD=[int(x) for x in t.SPCD], DIA=list(t.DIA.astype(float)), HT=list(t.HT.fillna(0).astype(float)),
                         TPA=list(t.TPA_UNADJ.astype(float)), B=list(t.DRYBIO_AG.astype(float)))
            if a.engine == "osm":
                d["bgi"] = bmap[str(r.t1_id).strip()]
            pp.append(d)
        jobs = []
        for n in sorted({p["cycle"] for p in pp}):
            q = [p for p in pp if p["cycle"] == n]
            for i in range(0, len(q), a.chunk):
                jobs.append(dict(base, cycle=n, pairs=q[i:i + a.chunk]))
        with ProcessPoolExecutor(a.workers) as ex:
            Rw = pd.DataFrame([o for ch in ex.map(fn, jobs) for o in ch])
        cyc = {p["pair_id"]: p["cycle"] for p in pp}; Rw["cycle"] = Rw.pair_id.map(cyc)
        Rw["arm"] = "continuous" if a.engine == "osm" else ("acd_v141_managed" if a.managed else "acd_v141")
    PG.write_ids_csv(Rw, out / "pair_rows.csv"); os.chmod(out / "pair_rows.csv", 0o600)
    meta["wall_s"] = round(time.time() - t0, 1); meta["ok"] = int(Rw.ok.astype(bool).sum()); meta["rows"] = len(Rw)
    meta["failures"] = Rw.loc[~Rw.ok.astype(bool), "note"].astype(str).str[:80].value_counts().head(5).to_dict()
    (out / "run_meta.json").write_text(json.dumps(meta, indent=1, default=str))
    print(json.dumps(meta, default=str))


if __name__ == "__main__":
    main()
