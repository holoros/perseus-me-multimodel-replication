#!/usr/bin/env python3
# lineage: source tracks/acd143/tools/a3_statewide/mk143.py, original md5 dbaa63b9eb6f85cc02b7882058d022cb
# rewritten by reproduce/lineage/rewrite_withheld.py (path roots replaced by PME_* environment variables or expanduser forms); logic otherwise unchanged; see reproduce/lineage/withheld_rewrite.tsv
"""A3: build run_treelist143.py from the frozen engines/treelist/run_treelist.py of the T5 rerun repo (b92c437) by exact string
replacement (each old string must occur exactly once). The frozen file is never edited. usage: mk143.py src.py dst.py"""
import hashlib, sys
src, dst = sys.argv[1], sys.argv[2]
t = open(src).read()


def rep(old, new):
    global t
    assert t.count(old) == 1, f"expected exactly one occurrence: {old[:70]!r} found {t.count(old)}"
    t = t.replace(old, new)


rep('''HERE = Path(__file__).resolve().parent; ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE)); sys.path.insert(0, str(ROOT / "engines" / "osm")); sys.path.insert(0, str(ROOT / "engines" / "acd141"))
import tlcore as T  # noqa: E402''',
    '''CODE = Path(__file__).resolve().parent                      # A3: this file lives in a2_acd143/code, the frozen repo is only read
ROOT = Path(os.environ["PME_FROZEN_REPO"]); HERE = ROOT / "engines" / "treelist"
sys.path.insert(0, str(HERE)); sys.path.insert(0, str(ROOT / "engines" / "osm")); sys.path.insert(0, str(CODE))
import hashlib, pickle  # noqa: E402
import tlcore as T  # noqa: E402''')
rep('''"acd141": "AcadianGY 14.1 ingrowth at 5.0 cm DBH times 2.5 (release configuration)"}''',
    '''"acd141": "AcadianGY 14.1 ingrowth at 5.0 cm DBH times 2.5 (release configuration)",
            "acd143": "AcadianGY 12.5.1 + 14.3 switches ingrowth at 5.0 cm DBH (production file, no ingrowth.mult; D3)"}''')
rep('''def worker(job):
    E = __import__(''', '''def worker(job):
    """A3 per chunk checkpoint: a finished chunk is pickled (stand results only, no trees) and reused on resubmission"""
    ck = job.get("ckpt")
    if ck and os.path.exists(ck):
        try:
            return pickle.load(open(ck, "rb"))
        except Exception:
            pass
    out = _worker(job)
    if ck:
        tmp = ck + ".tmp"; pickle.dump(out, open(tmp, "wb")); os.replace(tmp, ck)
    return out


def _worker(job):
    E = __import__(''')
rep('''ap.add_argument("--engine", required=True, choices=["osm", "acd141"])''',
    '''ap.add_argument("--engine", required=True, choices=["acd143"])
    ap.add_argument("--maps-dir", required=True); ap.add_argument("--ckpt-dir", default=""); ap.add_argument("--audit-dir", default="")''')
rep('''ecfg = yaml.safe_load((ROOT / "engines" / a.engine / "engine.yaml").read_text())''',
    '''ecfg = yaml.safe_load((CODE / "engine143.yaml").read_text())''')
rep('''    SS = T.stands(F)
''', '''    SS = T.stands(F, extra=lambda r: dict(CONDID=int(r.CONDID)))
''')
rep('''        base.update(repo=os.path.expanduser(ecfg["repo"]), chunk_r=str(ROOT / "engines" / "acd141" / "acd141_chunk.R"), csi=float(ecfg["csi_m"]))
        arms_gate = {"acd_v141": "gate"}; arm_scen = "acd_v141"''',
    '''        # A3 per stand inputs by PLT_CN (maps moved to Cardinal under the approval of 2026-12-03): ESI, SDImax (sdib), L3; csi from
        # the public COND table (SICOND x 0.3048 where SIBASE is 50, else 14 m; the rule of acd143_h1.py and A2 D1). NA stays NA (D12).
        maps = Path(a.maps_dir)
        rd = lambda f, c: dict(zip(pd.read_csv(maps / f, dtype={"PLT_CN": str}).PLT_CN.str.strip(), pd.read_csv(maps / f, dtype={"PLT_CN": str})[c]))
        emap = {k: float(v) for k, v in rd("esi_by_pltcn_min.csv", "esi").items()}
        smap = {k: float(v) for k, v in rd("me_sdib_base.csv", "sdib").items()}
        omap = rd("me_pltcn_eco.csv", "l3")
        cond = {}
        for st_ in F["states"]:
            fc = pd.read_csv(Path(os.path.expanduser(hostcfg["fia_root"])) / f"{st_}_COND.csv", usecols=["PLT_CN", "CONDID", "SICOND", "SIBASE"],
                             dtype={"PLT_CN": str})
            for x in fc.itertuples():
                cond[(x.PLT_CN.strip(), int(x.CONDID))] = (x.SICOND, x.SIBASE)
        cnt = dict(esi=0, sdib=0, eco=0, csi_sicond=0, csi_14=0)
        for s in SS:
            k = str(s["PLT_CN"]).strip(); si = cond.get((k, s["CONDID"]))
            if si is not None and pd.notna(si[0]) and si[0] > 0 and pd.notna(si[1]) and int(si[1]) == 50:
                s["csi"] = float(si[0]) * 0.3048; cnt["csi_sicond"] += 1
            else:
                s["csi"] = 14.0; cnt["csi_14"] += 1
            if k in emap and np.isfinite(emap[k]): s["esi"] = emap[k]; cnt["esi"] += 1
            if k in smap and np.isfinite(smap[k]): s["sdib"] = smap[k]; cnt["sdib"] += 1
            if k in omap and isinstance(omap[k], str): s["eco"] = omap[k]; cnt["eco"] += 1
        cs = np.array([s["csi"] for s in SS])
        meta["input_coverage_stands"] = dict(cnt, stands_total=len(SS))
        meta["csi_quantiles_m"] = dict(zip(["p05", "p50", "p95"], np.quantile(cs, [.05, .5, .95]).round(2).tolist()))
        meta["maps_md5"] = {f: T.md5(str(maps / f)) for f in ("esi_by_pltcn_min.csv", "me_sdib_base.csv", "me_pltcn_eco.csv")}
        meta["switches"] = {k_: os.environ.get(k_) for k_ in ("ACD143_MORT", "ACD143_CUT", "ACD143_DG", "ACD143_DHT", "ACD143_LREF")}
        meta["deviations"] += ["D13 thin.year active at scenario cuts (use.treemort.v143.cut acts); acd141 statewide used no tst",
                               "D14 acd141 engine pieces absent from 14.3 production file are not applied (ingrowth.mult 2.5, stand constraint, linked L2 mortality, use.thin.v141, stand.managed)",
                               "D15 csi from SICOND (SIBASE 50) else 14 m, ESI, SDImax, L3 by PLT_CN maps; acd141 used csi 14 m, esi NA"]
        base.update(repo=str(Path(ecfg["pins"]["engine_R"]["path"])), chunk_r=str(Path(ecfg["pins"]["chunk_R"]["path"])))
        arms_gate = {"acd_v143_A0": "gate"}; arm_scen = "acd_v143_A0"''')
rep('''            jobs.append(dict(base, stands=c, sched={s["stand_id"]: sched[s["stand_id"]] for s in c}, coef=d["coef"], coef_abs=d["coef_abs"]))''',
    '''            idx = len(jobs); key = hashlib.md5(",".join(s["stand_id"] for s in c).encode()).hexdigest()[:10]
            jobs.append(dict(base, stands=c, sched={s["stand_id"]: sched[s["stand_id"]] for s in c}, coef=d["coef"], coef_abs=d["coef_abs"],
                             idx=idx, audit_dir=a.audit_dir or None, ckpt=(f"{a.ckpt_dir}/chunk{idx:04d}_{key}.pkl" if a.ckpt_dir else None)))''')
open(dst, "w").write(t)
print("wrote", dst, "src md5", hashlib.md5(open(src, "rb").read()).hexdigest(), "dst md5", hashlib.md5(open(dst, "rb").read()).hexdigest())
