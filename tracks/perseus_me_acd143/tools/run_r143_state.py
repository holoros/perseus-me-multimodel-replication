"""NH/VT state copy of tracks/acd143/tools/run_r143.py (same engine, wrapper and switches; pair sets from ncasi_rc/inputs/<ST>/restricted as run_treelist_state.py; csi 14 m for every plot as acd141 NH/VT sensitivity; esi, eco, sdib from PLT_CN maps at FUZZED public positions). Created 2026-12-03, see AMENDMENT_A1_nhvt."""
#!/usr/bin/env python3
"""acd143 copy of acd142 run_r1.py (md5 of source in PREREG): engine acd143 = AcadianGY production file with 14.3 switches. Original: FVS-ACD 14.2 refinement R1 runner: copy of tracks/G tools/v23_G/run_g.py (md5 05dc1743) with a per-pair csi map.

Original docstring: PERSEUS-ME v2.3 tracks G and T (docs/PERSEUS_ME_V23_GT_PREREG.md): one cycle pair projections with tree level output.

Same projection, pair inputs and pair row convention as the registered C2 runner (engines/treelist/run_pairs_treelist.py,
gate_t2) and track D (tools/v23_D/run_c5.py): fvs_surv = sum T2 (b2 - b1), fvs_mort = sum (T1 - T2) b1, b2 by the registered
emulator. Additionally writes, per input tree, T1, T2, D1, H1, D2, H2, b1, b2 and (acd141) Ty1, the expansion factor after the
first annual step, to a mode 600 parquet under a mode 700 folder. Engines: acd141 (tools/v23_G/acd141_g.R; --managed sets
stand.managed TRUE and tst0 0 as track D; ACD_TSTAR_K env = candidate T* factor) and osm (continuous arm, OSM 2.26.1, track D
pins). Sets: c2hold (C2 holdout pairs, pairs/me_state_std) or treated (track D residual lists).
"""
import argparse, json, os, sys, time, hashlib
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path.home() / "perseus_me/tracks/G"   # acd142 R1: read-only import root, identical engine code to the registered v23_G/T runs
for p in (ROOT / "engines" / "treelist", ROOT / "engines" / "osm", ROOT / "engines" / "acd141", ROOT / "engines" / "fvs", ROOT / "workflow" / "scripts"):
    sys.path.insert(0, str(p))
import pairs as PG  # noqa: E402
import run_pairs_treelist as RPT  # noqa: E402
import sprout_diag as SD  # noqa: E402

HA = 2.4710538
PME = Path.home() / "perseus_me"; ENGD = PME / "me_state/v23_D/work/eng"; ACDREPO = PME / "engines_ext/fvs-acd"
PINS = dict(osm="6ae5235b50019dd80fa253ed284b27c9", xwalk="973eec6704576d56a14dc32a7fe2685f", bgi="393658e9a6fb933d3f518af135b328a3",
            loader="aa7baea21c65b05fa0b3198d9d681df8")


def md5(p):
    return hashlib.md5(Path(p).read_bytes()).hexdigest()


def tree_rows(p, D1, H1, T1, D2, H2, T2, b1, b2, Ty1):
    m = len(p["SPCD"])
    return dict(pair_id=[p["pair_id"]] * m, j=list(range(m)), SPCD=p["SPCD"], DIA_in=p["DIA"], T1=list(T1), T2=list(T2), D1=list(D1),
                H1=list(H1), D2=list(D2), H2=list(H2), b1=list(b1), b2=list(b2), Ty1=list(Ty1))


def acd_chunk(job):
    import subprocess, tempfile, shutil
    import acd_engine as AE
    work = tempfile.mkdtemp(prefix="acdg_", dir=job["scratch"]); out, trs = [], []
    try:
        tr, sd = [], []
        for i, p in enumerate(job["pairs"]):
            for j, (s, d, h, t) in enumerate(zip(p["SPCD"], p["DIA"], p["HT"], p["TPA"])):
                tr.append(dict(stand_id=str(i), tree=j + 1, sp=AE.acd_species(s), dbh=d * 2.54, ht=h * 0.3048 if h > 0 else np.nan, expf=t * HA))
            if p["SPCD"]:
                r = dict(stand_id=str(i), csi=p.get("csi", job["csi"]), elev_m=p["elev_m"], managed0=bool(job["managed"]), nyears=job["cycle"])
                if p.get("sdib") is not None:
                    r["sdib"] = p["sdib"]
                if p.get("esi") is not None:
                    r["esi"] = p["esi"]
                if p.get("eco"):
                    r["eco"] = p["eco"]
                if job["managed"]:
                    r["tst0"] = 0.0
                sd.append(r)
        f = {k: os.path.join(work, f"{k}.csv") for k in ("trees", "stands", "out")}
        pd.DataFrame(tr).to_csv(f["trees"], index=False); pd.DataFrame(sd).to_csv(f["stands"], index=False)
        env = dict(os.environ)
        r = subprocess.run(["Rscript", job["pairs_r"], job["repo"], f["trees"], f["stands"], f["out"]], capture_output=True, text=True,
                           timeout=3 * 3600, env=env)
        O = pd.read_csv(f["out"], dtype={"stand_id": str}) if os.path.exists(f["out"]) and os.path.getsize(f["out"]) > 5 else pd.DataFrame()
        for i, p in enumerate(job["pairs"]):
            o = dict(pair_id=p["pair_id"], ok=False, note="")
            if not p["SPCD"]:
                o.update(ok=True, fvs_surv=0.0, fvs_mort=0.0, eng_ingr=0.0, eng_B1=0.0, note="no_t1_trees"); out.append(o); continue
            x = O[O.stand_id == str(i)] if len(O) else O
            if x.empty:
                o["note"] = f"no output (rc {r.returncode}) {r.stderr[-150:]}"; out.append(o); continue
            m = len(p["SPCD"]); a = x[x.k == 0].set_index("tree"); b = x[x.k == 1].set_index("tree"); c = x[x.k == 2].set_index("tree")
            ids = list(range(1, m + 1))
            D1, H1, T1 = a.loc[ids, "dbh"].values, a.loc[ids, "ht"].values, a.loc[ids, "expf"].values / HA
            D2, H2, T2 = b.loc[ids, "dbh"].values, b.loc[ids, "ht"].values, b.loc[ids, "expf"].values / HA
            Ty1 = c.loc[ids, "expf"].values / HA
            b1 = np.array(p["B"]); b2 = RPT.value(p["SPCD"], D1, H1, D2, H2, b1, job["coef"])
            rc_ = b[b.index > m]
            ing = sum(e / HA * RPT.absval(AE.acd_to_spcd(s), d, h, job["ca"]) for s, d, h, e in zip(rc_.sp, rc_.dbh, rc_.ht, rc_.expf))
            o.update(ok=True, fvs_surv=float(np.sum(T2 * (b2 - b1))), fvs_mort=float(np.sum((T1 - T2) * b1)), eng_ingr=float(ing),
                     eng_B1=float(np.sum(T1 * b1)))
            out.append(o); trs.append(tree_rows(p, D1, H1, T1, D2, H2, T2, b1, b2, Ty1))
    except Exception as e:  # recorded, never silent
        out = [dict(pair_id=p["pair_id"], ok=False, note=f"error {type(e).__name__}: {e}"[:200]) for p in job["pairs"]]; trs = []
    finally:
        shutil.rmtree(work, ignore_errors=True)
    return out, trs


def osm_chunk(job):
    """engines/treelist/run_pairs_treelist.py osm_chunk (registered C2 continuous arm), plus tree level arrays"""
    import osm_engine as OE
    import tempfile, shutil
    work = tempfile.mkdtemp(prefix="osmg_", dir=job["scratch"]); out, trs = [], []
    try:
        n = job["cycle"]; br = []
        for i, p in enumerate(job["pairs"]):
            br.append((i + 1, p["bgi"], [(OE.osm_species(s, job["fw"]), d * 2.54, (h * 0.3048 if h > 0 else None), t * HA)
                                         for s, d, h, t in zip(p["SPCD"], p["DIA"], p["HT"], p["TPA"])]))
        rows, bad, rc = OE.run_osm(job["osm"], work, [b for b in br if b[2]], 2 * n, n, (0, 1))
        for i, p in enumerate(job["pairs"]):
            o = dict(pair_id=p["pair_id"], ok=False, note="")
            if not p["SPCD"]:
                o.update(ok=True, fvs_surv=0.0, fvs_mort=0.0, eng_ingr=0.0, eng_B1=0.0, note="no_t1_trees"); out.append(o); continue
            R = rows.get(i + 1, {}); c0 = OE.collapse(R.get(0, [])); c1 = OE.collapse(R.get(1, []))
            note = "no tree rows" if not R else OE.check_cycle0(br[i][2], c0)
            if note:
                o["note"] = f"{note} (rc {rc}, bad {bad})"; out.append(o); continue
            m = len(p["SPCD"]); ids = [-(j + 1) for j in range(m)]
            D1 = np.array([c0[t][1] for t in ids]); H1 = np.array([c0[t][2] for t in ids]); T1 = np.array([c0[t][3] for t in ids]) / HA
            alive = [t in c1 for t in ids]
            D2 = np.array([c1[t][1] if a else c0[t][1] for t, a in zip(ids, alive)])
            H2 = np.array([c1[t][2] if a else c0[t][2] for t, a in zip(ids, alive)])
            T2 = np.array([c1[t][3] if a else 0.0 for t, a in zip(ids, alive)]) / HA
            assert OE.mort_scalar() == 1.0, "OSM_MORT_SCALAR must be unset (registered continuous arm)"
            b1 = np.array(p["B"]); b2 = RPT.value(p["SPCD"], D1, H1, D2, H2, b1, job["coef"])
            ing = sum(v[3] / HA * RPT.absval(int(job["rev"].get(v[0], 100 if v[0] in OE.SOFT else 300)), v[1], v[2], job["ca"])
                      for t, v in c1.items() if t not in c0)
            o.update(ok=True, fvs_surv=float(np.sum(T2 * (b2 - b1))), fvs_mort=float(np.sum((T1 - T2) * b1)), eng_ingr=float(ing),
                     eng_B1=float(np.sum(T1 * b1)))
            out.append(o); trs.append(tree_rows(p, D1, H1, T1, D2, H2, T2, b1, b2, np.full(m, np.nan)))
    except Exception as e:  # recorded, never silent
        out = [dict(pair_id=p["pair_id"], ok=False, note=f"error {type(e).__name__}: {e}"[:200]) for p in job["pairs"]]; trs = []
    finally:
        shutil.rmtree(work, ignore_errors=True)
    return out, trs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--engine", required=True, choices=["acd143"]); ap.add_argument("--set", required=True, choices=["c2hold", "treated"])
    ap.add_argument("--state", required=True, choices=["NH", "VT"]); ap.add_argument("--half", default="all", choices=["hold", "fit", "all"]); ap.add_argument("--managed", action="store_true"); ap.add_argument("--kstar", type=float, default=1.0)
    ap.add_argument("--ids", default=""); ap.add_argument("--head", type=int, default=0)
    ap.add_argument("--workers", type=int, default=2); ap.add_argument("--chunk", type=int, default=10)
    ap.add_argument("--csi-map", default=""); ap.add_argument("--esi-map", default=""); ap.add_argument("--eco-map", default=""); ap.add_argument("--arm-name", default="")
    ap.add_argument("--fia-root", default=str(Path.home() / "fia_data")); ap.add_argument("--out", required=True)
    a = ap.parse_args()
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True); os.chmod(out, 0o700)
    scratch = str(PME / "me_state/acd143_nhvt/work/tmp"); os.makedirs(scratch, exist_ok=True)
    t0 = time.time()
    st = a.state.upper(); RCI = PME / "ncasi_rc/inputs" / st / "restricted"
    coef = {int(k): tuple(v) for k, v in json.loads((RCI / "pairs_std/emulator_built.json").read_text()).items()}
    TB = pd.read_csv(RCI / "pairs_std/trees_built.csv", dtype={"pair_id": str, "tree_cn": str})
    if a.set == "treated":
        P = pd.read_csv(RCI / "treated/treated_pairs.csv", dtype={"pair_id": str, "t1_id": str})
        T = pd.read_csv(RCI / "treated/treated_trees.csv", dtype={"pair_id": str, "tree_cn": str})
    else:
        PB = PG.prepare(pd.read_csv(RCI / "pairs_std/pairs_built.csv", dtype={"pair_id": str, "t1_id": str}))
        P = PB if a.half == "all" else PB[PB.half == a.half]
        P = P.sort_values("pair_id"); T = TB[TB.pair_id.isin(set(P.pair_id))]
    if a.ids:
        keep = set(x.strip() for x in Path(a.ids).read_text().split())
        P = P[P.pair_id.str.strip().isin(keep)]
    if a.head:
        P = P.sort_values("pair_id").head(a.head)
    tg = dict(tuple(T.groupby("pair_id")))
    meta = dict(state=st, half=a.half, engine=a.engine, set=a.set, pairs=len(P), managed=a.managed, kstar=a.kstar, ids=a.ids, head=a.head)
    ca = SD.fit_abs(TB)
    ENG = Path.home() / "perseus_me/tracks/acd143"
    base = dict(scratch=scratch, coef=coef, ca=ca, repo=str(ENG / "engine/AcadianGY.R"), pairs_r=str(ENG / "engines/acd143/acd143_pairs.R"),
                csi=14.0, managed=a.managed, kstar=1.0); fn = acd_chunk
    assert md5(ENG / "engine/AcadianGY.R") == "b137017bd29697712dff17a5423e9026"
    meta["engine_md5"] = md5(ENG / "engine/AcadianGY.R"); meta["wrapper_md5"] = md5(ENG / "engines/acd143/acd143_pairs.R")
    meta["switches"] = {k: os.environ.get(k) for k in ("ACD143_MORT", "ACD143_CUT", "ACD143_DG", "ACD143_DHT", "ACD143_LREF")}
    cmap = {}
    SDIB = {}
    if os.environ.get("ACD_SDIB_MAP"):   # G-v14: PLT_CN -> brms SDImax (metric)
        sm = pd.read_csv(os.environ["ACD_SDIB_MAP"], dtype={"PLT_CN": str}); SDIB = dict(zip(sm.PLT_CN.str.strip(), sm.sdib.astype(float)))
        meta["sdib_map"] = os.environ["ACD_SDIB_MAP"]; meta["sdib_map_md5"] = md5(os.environ["ACD_SDIB_MAP"])
    ESI, ECO = {}, {}
    if a.esi_map:
        em = pd.read_csv(a.esi_map, dtype={"PLT_CN": str}); ESI = dict(zip(em.PLT_CN.str.strip(), em.csi.astype(float)))
        meta["esi_map"] = a.esi_map; meta["esi_map_md5"] = md5(a.esi_map)
    if a.eco_map:
        om = pd.read_csv(a.eco_map, dtype={"PLT_CN": str, "l3": str}); ECO = dict(zip(om.PLT_CN.str.strip(), om.l3))
        meta["eco_map"] = a.eco_map; meta["eco_map_md5"] = md5(a.eco_map)
    if a.csi_map:
        cm = pd.read_csv(a.csi_map, dtype={"PLT_CN": str}); cmap = dict(zip(cm.PLT_CN.str.strip(), cm.csi.astype(float)))
        meta["csi_map"] = a.csi_map; meta["csi_map_md5"] = md5(a.csi_map)
    pp = []
    for r in P.itertuples():
        t = tg.get(r.pair_id)
        d = dict(pair_id=r.pair_id, cycle=PG.cycle_of(r.REMPER), SPCD=[], DIA=[], HT=[], TPA=[], B=[],
                 elev_m=float(r.ELEV) * 0.3048 if pd.notna(r.ELEV) else 1000 * 0.3048)
        if t is not None:
            d.update(SPCD=[int(x) for x in t.SPCD], DIA=list(t.DIA.astype(float)), HT=list(t.HT.fillna(0).astype(float)),
                     TPA=list(t.TPA_UNADJ.astype(float)), B=list(t.DRYBIO_AG.astype(float)))
        d["csi"] = 14.0
        if SDIB:
            d["sdib"] = SDIB.get(str(r.t1_id).strip())
        k_ = str(r.t1_id).strip()
        if k_ in ESI and np.isfinite(ESI[k_]):
            d["esi"] = ESI[k_]
        if k_ in ECO and isinstance(ECO[k_], str):
            d["eco"] = ECO[k_]
        pp.append(d)
    jobs = []
    for n in sorted({p["cycle"] for p in pp}):
        q = [p for p in pp if p["cycle"] == n]
        for i in range(0, len(q), a.chunk):
            jobs.append(dict(base, cycle=n, pairs=q[i:i + a.chunk]))
    rows, trees = [], []
    with ProcessPoolExecutor(a.workers) as ex:
        for o, t in ex.map(fn, jobs):
            rows += o; trees += t
    Rw = pd.DataFrame(rows)
    cyc = {p["pair_id"]: p["cycle"] for p in pp}; Rw["cycle"] = Rw.pair_id.map(cyc)
    Rw["arm"] = a.arm_name or "acd_v143"
    if False:
        cs = np.array([p["csi"] for p in pp]); meta["csi_quantiles_m"] = dict(zip(["p05", "p50", "p95"], np.quantile(cs, [.05, .5, .95]).round(2).tolist()))
    PG.write_ids_csv(Rw, out / "pair_rows.csv"); os.chmod(out / "pair_rows.csv", 0o600)
    if trees:
        TT = pd.concat([pd.DataFrame(t) for t in trees], ignore_index=True); TT["cycle"] = TT.pair_id.map(cyc)
        TT.to_parquet(out / "trees.parquet", index=False); os.chmod(out / "trees.parquet", 0o600)
    meta["wall_s"] = round(time.time() - t0, 1); meta["ok"] = int(Rw.ok.astype(bool).sum()); meta["rows"] = len(Rw)
    meta["failures"] = Rw.loc[~Rw.ok.astype(bool), "note"].astype(str).str[:80].value_counts().head(5).to_dict()
    (out / "run_meta.json").write_text(json.dumps(meta, indent=1, default=str))
    print(json.dumps(meta, default=str))


if __name__ == "__main__":
    main()
