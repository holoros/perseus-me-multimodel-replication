#!/usr/bin/env python3
"""FVS engine, 10 year no harvest gate run for one AOI and one or more calibration arms (engines/fvs/arms.py).

Reuses the NCASI study's FVS gate code (ncasi_gates_20261015/fvs/fvsgate_run_20261015.py): the fvs-modern keyfile
builder (calibration/python/inventory_keyfile.py, SPCTRN aware, md5 pinned), FvsConfigLoader(variant, "calibrated")
keywords for the fvsmodern_bayes arm (alias calibrated), the study's registered mortality recalibration for study_recal
and study_recal_state, NOTRIPLE, no harvest and no regeneration keywords, a database tree list each cycle, and the NSVB
biomass ratio emulator. Differences from the study: stands are FIA conditions of the AOI's current evaluation (not
remeasured pairs), the run is two 5 year cycles, and totals are expanded by the FIA design.

Biomass. FVS-NE and FVS-LS do not write NSVB biomass in their tree list. Each record keeps its tree's own FIA NSVB
DRYBIO_AG (b0) and is scaled by f(D, H) / f(D0, H0), f = exp(a + b ln D + c ln H) fitted to NSVB DRYBIO_AG on the AOI's
own live trees by species (n >= 50) or by softwood / hardwood. Foliage is excluded, as in DRYBIO_AG.
"""
import argparse, hashlib, json, os, shutil, sqlite3, subprocess, sys, tempfile, time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from fiaest import Design  # noqa: E402
import arms as A  # noqa: E402
import counts as C  # noqa: E402

LB2TG = 0.45359237e-9; LBAC2MGHA = 0.45359237e-3 * 2.4710538; AC_HA = 2.4710538
DENSE = 200.0  # Mg/ha
CYCLES, CYLEN = 2, 5


def md5(p):
    return hashlib.md5(Path(p).read_bytes()).hexdigest()


def cal_keywords(variant, tree):
    """calibrated keyword block from fvs-modern's config_loader, run in a subprocess so trees never collide"""
    code = ("import sys; sys.path.insert(0, sys.argv[1]); from config.config_loader import FvsConfigLoader; "
            "print(FvsConfigLoader(sys.argv[2], version='calibrated', config_dir=sys.argv[1] + '/config')"
            ".generate_keywords(include_comments=False), end='')")
    r = subprocess.run([sys.executable, "-c", code, tree, variant], capture_output=True, text=True, check=True)
    return r.stdout


def project(job):
    """Run FVS for one stand. Returns dict(ok, note, static_b) plus, on success, the per record frame fv (FIA trees,
    weight w, NSVB b0), the snapshots [(TPA, DBH, HT)] at the start of each cycle and the end year (before any thinning
    in that year), and cut [TPA removed per record] per snapshot year when job["cutlist"] is set."""
    sys.path.insert(0, job["ikdir"])
    import inventory_keyfile as ik
    v = job["variant"]; tr = pd.DataFrame(job["trees"]); ncyc = job.get("ncyc", CYCLES)
    out = {"ok": False, "note": ""}
    tr["alpha"] = [ik.resolve_fvs_code(int(s), v, use_spctrn=True, other_fallback=True)[0] for s in tr.SPCD]
    static = tr[tr.alpha.isna()]; fv = tr[tr.alpha.notna()].copy()
    out["static_b"] = float((static.w * static.DRYBIO_AG).sum())
    if fv.empty:
        out.update(ok=True, note="no resolvable trees", empty=True); return out
    fv["first"] = (fv.SPCD == job["sisp"]).astype(int)
    fv = fv.sort_values("first", ascending=False, kind="stable").reset_index(drop=True)
    fv["tree_num"] = np.arange(1, len(fv) + 1)
    cr_missing = set(fv.loc[fv.CR.isna() | (fv.CR <= 0), "tree_num"])
    tdf = pd.DataFrame({"tree_count": fv.tpa_stand, "species": fv.SPCD.astype(int), "diameter": fv.DIA.clip(upper=99.9),
                        "ht": fv.HT.fillna(0).clip(lower=0), "crratio": fv.CR.fillna(50).where(fv.CR > 0, 50)})
    cut = bool(job.get("cutlist"))
    extra = ("NOTRIPLE\nTREELIST           0\n" + ("CUTLIST            0\n" if cut else "") + "DATABASE\nDSNOUT\nfvsout.db\n"
             "TREELIDB           2\n" + ("CUTLIDB            2\n" if cut else "") + "END")
    if job["cal_kw"]:
        extra += "\n" + job["cal_kw"]
    if job.get("mgmt_kw"):
        extra += "\n" + job["mgmt_kw"]
    key = ik.make_inventory_keyfile(stand_df=pd.DataFrame([job["stand"]]), tree_df=tdf, stand_id=job["stand_id"][-26:],
                                    variant=v, inv_year=job["inv_year"], num_cycles=ncyc, calibration_keywords=extra,
                                    use_spctrn=True, spctrn_other_fallback=True)
    lines = key.split("\n"); i0 = next(i for i, l in enumerate(lines) if l.startswith("TREEDATA")) + 1
    for k in range(len(fv)):          # blank crown ratio lets FVS impute it (study convention)
        if (k + 1) in cr_missing:
            lines[i0 + k] = lines[i0 + k][:34] + " " + lines[i0 + k][35:]
    work = tempfile.mkdtemp(prefix="fvs_", dir=job["scratch"])
    try:
        Path(work, "s.key").write_text("\n".join(lines))
        env = dict(os.environ); env.pop("FVS_GREGDG", None); env.pop("FVS_GREGHG", None)
        r = subprocess.run([job["bin"], "--keywordfile=s.key"], cwd=work, env=env, capture_output=True, timeout=600)
        db = Path(work, "fvsout.db")
        if not db.exists():
            out["note"] = f"no db rc={r.returncode}"; return out
        con = sqlite3.connect(str(db)); tl = pd.read_sql("select Year, TreeId, TPA, DBH, Ht from FVS_TreeList", con)
        cl = None
        if cut:
            has = pd.read_sql("select name from sqlite_master where type='table' and name='FVS_CutList'", con)
            cl = pd.read_sql("select Year, TreeId, TPA from FVS_CutList", con) if len(has) else tl.iloc[0:0][["Year", "TreeId", "TPA"]]
        con.close()
        yrs = sorted(set(tl.Year)); want = [job["inv_year"] + CYLEN * k for k in range(ncyc + 1)]
        if yrs != want:
            out["note"] = f"years {yrs}"; return out
        tl["tree_num"] = pd.to_numeric(tl.TreeId.astype(str).str[1:], errors="coerce")   # records FVS adds have non numeric ids
        fv = fv.set_index("tree_num")
        if tl.tree_num.isna().any() or not set(tl.tree_num) <= set(fv.index):
            out["note"] = "FVS added tree records"; return out
        snap = []
        for y in want:
            # FVS drops a record once all of its trees have died: its TPA is 0 from then on, size carried forward
            t = tl[tl.Year == y].set_index("tree_num").reindex(fv.index)
            if not snap and t.TPA.isna().any():
                out["note"] = f"records missing at the start ({int(t.TPA.isna().sum())})"; return out
            T, D, H = t.TPA.fillna(0.0).values, t.DBH.values, t.Ht.values
            if snap:
                D, H = np.where(np.isnan(D), snap[-1][1], D), np.where(np.isnan(H), snap[-1][2], H)
            snap.append((T, D, H))
        if cut:
            cl["tree_num"] = pd.to_numeric(cl.TreeId.astype(str).str[1:], errors="coerce")
            if cl.tree_num.isna().any():
                out["note"] = "FVS added tree records (cut list)"; return out
            out["cut"] = [cl[cl.Year == y].groupby("tree_num").TPA.sum().reindex(fv.index).fillna(0.0).values for y in want]
            out["cut_years"] = sorted(set(cl.Year))
        out.update(ok=True, fv=fv, snap=snap)
        return out
    except Exception as e:  # recorded, never silent
        out["note"] = f"error {type(e).__name__}: {e}"[:200]; return out
    finally:
        shutil.rmtree(work, ignore_errors=True)


def emulator(fv, coef, D0, H0):
    """f(D, H): NSVB DRYBIO_AG of each record scaled from its initial size"""
    keyc = [s if s in coef else (-1 if s < 300 else -2) for s in fv.SPCD.astype(int)]
    bb = np.array([coef[k][0] for k in keyc]); cc = np.array([coef[k][1] for k in keyc]); b0 = fv.DRYBIO_AG.values
    return lambda D, H: b0 * np.exp(bb * (np.log(D) - np.log(D0)) + cc * (np.log(np.maximum(H, 0.1)) - np.log(np.maximum(H0, 0.1))))


def run_stand(job):
    out = {"stand": job["stand_id"], "arm": job["arm"], "ok": False, "note": ""}
    p = project(job)
    out.update(note=p["note"], static_b=p["static_b"])
    if p.get("empty"):
        out.update(ok=True, res=[]); return out
    if not p["ok"]:
        return out
    try:
        fv, snap = p["fv"], p["snap"]
        T0, D0, H0 = snap[0]; w = fv.w.values / T0          # plot level weight per FVS tree per acre
        b0 = fv.DRYBIO_AG.values; f = emulator(fv, job["coef"], D0, H0)
        res = [dict(year=0, stock=float((w * T0 * b0).sum()))]
        for k in range(1, CYCLES + 1):
            Ta, Da, Ha = snap[k - 1]; Tb, Db, Hb = snap[k]
            ba, bm = f(Da, Ha), f(Db, Hb)
            bmid = np.sqrt(ba * bm)                          # dying trees valued at the cycle midpoint (FIA MIDPT convention)
            surv = float((w * Tb * (bm - ba)).sum()); dead = (Ta - Tb)
            mort = float((w * dead * bmid).sum()); mgrow = float((w * dead * (bmid - ba)).sum())
            res.append(dict(year=CYLEN * k, stock=float((w * Tb * bm).sum()), surv_growth=surv, mort_dying_tree=mort,
                            mort_at_start=float((w * dead * ba).sum()), gross=surv + mgrow))
        out.update(ok=True, res=res, dens0=float((T0 * b0).sum() * LBAC2MGHA))
        return out
    except Exception as e:  # recorded, never silent
        out["note"] = f"error {type(e).__name__}: {e}"[:200]; return out


def fit_emulator(trees):
    """ln DRYBIO_AG = a + b ln DIA + c ln HT by SPCD (n >= 50) and by softwood (-1) / hardwood (-2)"""
    d = trees[(trees.HT > 0) & (trees.DRYBIO_AG > 0) & (trees.DIA > 0)]
    d = d.assign(grp=np.where(d.SPCD < 300, -1, -2))
    co = {}
    def fit(g):
        X = np.c_[np.ones(len(g)), np.log(g.DIA), np.log(g.HT)]
        return np.linalg.lstsq(X, np.log(g.DRYBIO_AG), rcond=None)[0]
    for s, g in d.groupby("SPCD"):
        if len(g) >= 50:
            co[int(s)] = tuple(fit(g)[1:])
    for s, g in d.groupby("grp"):
        co[int(s)] = tuple(fit(g)[1:])
    return co


def build_frame(inv, aoi, H, max_stands, seed, meta):
    """forest conditions of the AOI's current evaluation with their tree lists, variant and FVS stand attributes"""
    PL = pd.read_parquet(inv / "plots.parquet"); CD = pd.read_parquet(inv / "conds.parquet"); TR = pd.read_parquet(inv / "trees.parquet")
    # an all missing column arrives as a null typed parquet column; make the numeric ones numeric
    for D, cols in ((PL, ("MACRO_BREAKPOINT_DIA", "REMPER", "ELEV", "INVYR")), (CD, ("SICOND_FVS", "SISP_FVS", "STDAGE", "SLOPE", "ASPECT",
                    "FORTYPCD", "CONDPROP_UNADJ")), (TR, ("DIA", "HT", "CR", "TPA_UNADJ", "DRYBIO_AG"))):
        for c in cols:
            D[c] = pd.to_numeric(D[c], errors="coerce")
    F = dict(states={}, stands=[])
    min_n = int(aoi.get("min_plots_release", 30)); vc = {}   # per-variant condition counts, suppressed below min_n
    poly = aoi.get("geometry_type") == "polygon"; F["sampled"] = False
    for st in aoi["states"]:
        ev = aoi["evalids"][st]["current"]; des = Design(inv, ev); adj = des.adj()
        pl = PL[(PL.STATE == st) & (PL.in_domain == True) & PL.CN.isin(des.a.PLT_CN)].merge(adj, left_on="CN", right_on="PLT_CN")
        cd = CD[(CD.STATE == st) & (CD.COND_STATUS_CD == 1) & CD.PLT_CN.isin(pl.CN)].merge(pl, on="PLT_CN")
        cd["cadj"] = np.where(cd.PROP_BASIS == "MACR", cd.ADJ_FACTOR_MACR, cd.ADJ_FACTOR_SUBP)
        tr = TR[(TR.STATE == st) & (TR.STATUSCD == 1) & (TR.DIA >= 1) & TR.TPA_UNADJ.notna() & TR.DRYBIO_AG.notna()]
        tr = tr.merge(cd[["PLT_CN", "CONDID", "CONDPROP_UNADJ", "MACRO_BREAKPOINT_DIA", "ADJ_FACTOR_MACR", "ADJ_FACTOR_SUBP", "ADJ_FACTOR_MICR"]],
                      on=["PLT_CN", "CONDID"])
        tr["tadj"] = np.where(tr.DIA < 5, tr.ADJ_FACTOR_MICR, np.where(tr.MACRO_BREAKPOINT_DIA.notna() & (tr.DIA >= tr.MACRO_BREAKPOINT_DIA),
                              tr.ADJ_FACTOR_MACR, tr.ADJ_FACTOR_SUBP))
        tr["w"] = tr.TPA_UNADJ * tr.tadj                     # plot level expansion (per acre of plot footprint)
        tr["tpa_stand"] = tr.TPA_UNADJ / tr.CONDPROP_UNADJ   # density of the condition, what FVS sees
        coef = fit_emulator(tr)
        frame_stock = (tr.w * tr.DRYBIO_AG).groupby(tr.PLT_CN).sum()
        # variant: FIA PLOTGEOM.FVS_VARIANT of the plot, else the county's modal variant, else the state default
        cd["variant"] = cd.FVS_VARIANT.fillna("").astype(str).str.strip().str.lower() if "FVS_VARIANT" in cd else ""
        miss = cd.variant == ""
        if miss.any():
            cfg = ROOT / "config" / "fvs"
            lk = pd.read_csv(cfg / "variant_by_county.csv"); lk = lk[lk.MODAL]
            m = cd.loc[miss, ["STATECD", "COUNTYCD"]].merge(lk[["STATECD", "COUNTYCD", "VARIANT"]], how="left", on=["STATECD", "COUNTYCD"])
            dv = pd.read_csv(cfg / "variant_state_default.csv").set_index("STATE").VARIANT.get(st, "")
            cd.loc[miss, "variant"] = m.VARIANT.fillna(dv).str.lower().values
            # a polygon AOI writes no count here: it is a second breakdown of the same conditions
            meta["deviations"].append(f"{st}: {'some' if poly else C.fmt(miss.sum(), min_n)} conditions without PLOTGEOM.FVS_VARIANT "
                                      "took the county or state variant")
        for c in ("SICOND_FVS", "STDAGE"):
            cd[c + "_med"] = cd.loc[cd[c] > 0, c].median()
        cd["stand_id"] = cd.PLT_CN + "_" + cd.CONDID.astype(str)
        tg = dict(tuple(tr.assign(stand_id=tr.PLT_CN + "_" + tr.CONDID.astype(str)).groupby("stand_id")))
        cd = cd[cd.stand_id.isin(tg)]
        nframe = len(cd)
        if max_stands and len(cd) > max_stands:
            cd = cd.sample(n=max_stands, random_state=seed)
            F["sampled"] = True               # the sample size is the state total, a released scope only for attribute AOIs
            meta["deviations"].append(f"{st}: random sample of {'--max-stands' if poly else max_stands} conditions (seed {seed}); "
                                      "totals scaled by stock ratio")
        F["stands"].append(cd.assign(STATE=st))
        for vv, n in cd.variant.value_counts().items():
            vc[f"{st}:{vv}"] = int(n)
        F["states"][st] = dict(cd=cd, tg=tg, coef=coef, frame_stock=frame_stock, frame_n=nframe)
    # small cells are written as "<min_n" before engine_meta.json exists, so release_check releases the gate output; for a
    # polygon AOI the totals with and without a binary are scopes too (C.gate_release), so no released total (frame, runs,
    # run_ok, n_units, the skipped count) leaves a hidden cell as the single unknown, or solvable in any combination
    F["vc"] = vc
    meta["variants"], F["totals"] = C.gate_release(vc, H["bins"], min_n, poly)
    meta["count_suppression"] = C.RULE.format(min_n - 1, min_n)
    F["S"] = pd.concat(F["stands"], ignore_index=True)
    return F


def stand_jobs(F, H, arm, kwfun, ncyc=CYCLES, mgmt=None):
    """one job per stand for an arm; kwfun(arm, variant, state, inv_year) gives the arm's keywords (may raise
    arms.NotApplicable); mgmt(r) gives management keywords for a stand and a note (scenarios only)"""
    jobs = []
    for st, d in F["states"].items():
        for r in d["cd"].itertuples():
            if r.variant not in H["bins"]:
                continue
            si = r.SICOND_FVS if pd.notna(r.SICOND_FVS) and r.SICOND_FVS > 0 else r.SICOND_FVS_med
            age = r.STDAGE if pd.notna(r.STDAGE) and r.STDAGE > 0 else r.STDAGE_med
            stand = dict(site_index=float(si), age=float(age), aspect=float(r.ASPECT if pd.notna(r.ASPECT) else 0),
                         slope=float(r.SLOPE if pd.notna(r.SLOPE) else 5), elevft=float(r.ELEV if pd.notna(r.ELEV) else 1000))
            if pd.notna(r.FORTYPCD):
                stand["forest_type"] = int(r.FORTYPCD)
            t = d["tg"][r.stand_id]
            try:
                b = A.binary(H, arm, r.variant)
            except A.NotApplicable:
                continue
            j = dict(variant=r.variant, arm=arm, stand_id=r.stand_id, state=st, ikdir=H["keyfile_builder_dir"], coef=d["coef"],
                     bin=str(b), scratch=os.environ.get("TMPDIR", "/tmp"),
                     inv_year=int(r.INVYR), stand=stand, sisp=int(r.SISP_FVS) if pd.notna(r.SISP_FVS) else -9, ncyc=ncyc,
                     cal_kw=kwfun(arm, r.variant, st, int(r.INVYR)),
                     trees=t[["SPCD", "DIA", "HT", "CR", "tpa_stand", "w", "DRYBIO_AG"]].to_dict("records"))
            if mgmt is not None:
                j.update(mgmt(r))
            jobs.append(j)
    return jobs


def arm_setup(arms, F, H, meta, ncyc=CYCLES):
    """keyword function, per arm domain and applicability; arms not applicable to every AOI condition are dropped"""
    cfg = __import__("yaml").safe_load((ROOT / "config" / "fvs" / "arms.yaml").read_text())
    rows = A.load_settings(ROOT / cfg["study_recal"]["settings"], cfg["study_recal"]["settings_md5"]) if set(arms) & set(A.STUDY_ARMS) else []
    used = sorted({v for v in F["S"].variant if v in H["bins"]})
    cal = {}
    if set(arms) - {"default"}:
        cal = {v: cal_keywords(v, H["calibrated_tree"].get(v, H["calibrated_tree"]["default"])) for v in used}
    pairs = sorted({(v, st) for st, d in F["states"].items() for v in d["cd"].variant if v in H["bins"]})
    keep, dom = [], {}
    for arm in arms:
        ds = {f"{st}:{v}": A.arm_domain(arm, v, st, cfg, rows) for v, st in pairs}
        if arm in A.STUDY_ARMS:
            for v in used:
                A.check_base_block(v, cal[v], cfg)
        bad = {k: r for k, (s, r) in ds.items() if s == "not_supported"}
        if bad:
            meta["deviations"].append(f"arm {arm} not run: not applicable to {sorted(bad)} ({'; '.join(sorted(set(bad.values())))})")
            dom[arm] = dict(status="not_supported", by_state_variant={k: list(x) for k, x in ds.items()})
            continue
        st_all = "extrapolation" if any(s == "extrapolation" for s, _ in ds.values()) else "in_domain"
        dom[arm] = dict(status=st_all, by_state_variant={k: list(x) for k, x in ds.items()})
        keep.append(arm)
    meta["arm_domain"] = dom

    def kwfun(arm, variant, state, inv_year):
        return A.keywords(arm, variant, state, cal.get(variant, ""), rows, inv_year, ncyc, CYLEN)
    for v in used:
        tree = H["calibrated_tree"].get(v, H["calibrated_tree"]["default"]); b = Path(H["bin_dir"], H["bins"][v])
        meta[f"variant_{v}"] = dict(binary=str(b), binary_md5=md5(b), calibrated_json=f"{tree}/config/calibrated/{v}.json",
                                    calibrated_json_md5=md5(Path(tree, "config", "calibrated", f"{v}.json")),
                                    keyword_block_md5=A.md5_text(cal.get(v, "")))
        for arm in keep:
            if arm in A.STUDY_ARMS:
                meta[f"variant_{v}"][f"{arm}_settings"] = {st: A.setting(rows, arm, v, st) for st in F["states"]
                                                           if f"{st}:{v}" in dom[arm]["by_state_variant"]}
    for arm in keep:
        if arm in A.BIN_ARMS:
            meta[f"arm_{arm}_binary"] = {v: dict(binary=str(A.binary(H, arm, v)), binary_md5=md5(A.binary(H, arm, v)))
                                         for v in used if v in A.BIN_ARMS[arm]}
    if rows:
        meta["study_recal_pins"] = {k: cfg["study_recal"][k] for k in ("settings", "settings_md5", "settings_source", "driver_source",
                                                                       "driver_md5", "base_block_md5")}
    return keep, kwfun, used


def expand(P, F, aoi, inv, value_cols):
    """design based AOI totals of per plot sums of value_cols (P: one row per stand, columns STATE, PLT_CN, stock0 and
    value_cols), scaled per state by FIA frame stock over the stock of the stands that ran, as in the gate"""
    tot = {c: 0.0 for c in value_cols}; scales = {}
    for st in aoi["states"]:
        des = Design(inv, aoi["evalids"][st]["current"]); Ps = P[P.STATE == st]
        Tf = des.total(F["states"][st]["frame_stock"])[0]; Tr = des.total(Ps.groupby("PLT_CN").stock0.sum())[0]
        sc = Tf / Tr if Tr else np.nan; scales[st] = sc
        for c in value_cols:
            tot[c] += sc * des.total(Ps.groupby("PLT_CN")[c].sum())[0]
    return tot, scales


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--inv", required=True); ap.add_argument("--aoi", required=True); ap.add_argument("--host", required=True)
    ap.add_argument("--arms", default="default,fvsmodern_bayes"); ap.add_argument("--source", default="fvs-modern")
    ap.add_argument("--max-stands", type=int, default=0); ap.add_argument("--seed", type=int, default=20261029)
    ap.add_argument("--workers", type=int, default=int(os.environ.get("SLURM_CPUS_PER_TASK", "4")))
    ap.add_argument("--run-id", default=time.strftime("%Y%m%dT%H%M%S")); ap.add_argument("--out", required=True)
    ap.add_argument("--keep-stand-values", default="", help="restricted folder (mode 700) for per stand gate values (score T4)")
    a = ap.parse_args()
    if a.source == "fvs-conus":
        raise NotImplementedError(A.FVSCONUS_MISSING)
    arms_req, alias = A.parse_arms(a.arms)
    import yaml
    H = yaml.safe_load(Path(a.host).read_text())["fvs"]; aoi = json.loads(Path(a.aoi).read_text())
    assert md5(Path(H["keyfile_builder_dir"], "inventory_keyfile.py")) == H["keyfile_builder_md5"], "inventory_keyfile.py md5 changed"
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    inv = Path(a.inv)
    min_n = int(aoi.get("min_plots_release", 30)); poly = aoi.get("geometry_type") == "polygon"
    meta = dict(engine="fvs", source=a.source, arms_requested=a.arms.split(","), arm_aliases=alias, run_id=a.run_id,
                aoi_id=aoi["aoi_id"], config_md5=aoi["config_md5"], cycles=f"{CYCLES} x {CYLEN} yr", deviations=[], variants={})
    F = build_frame(inv, aoi, H, a.max_stands, a.seed, meta); S = F["S"]; TOT = F["totals"]
    arms, kwfun, used = arm_setup(arms_req, F, H, meta)
    meta["arms"] = arms
    jobs = [j for arm in arms for j in stand_jobs(F, H, arm, kwfun)]
    meta["keyfile_builder_md5"] = H["keyfile_builder_md5"]
    skipped = S[~S.variant.isin(H["bins"])]
    if len(skipped):
        meta["deviations"].append(f"{TOT['no_binary']} conditions in variants without a "
                                  f"binary ({sorted(set(skipped.variant))}) not run; "
                                  "totals scaled by stock ratio")
    t0 = time.time()
    with ProcessPoolExecutor(a.workers) as ex:
        R = list(ex.map(run_stand, jobs, chunksize=4))
    # runs = arms x conditions with a binary: released only with that total (C.released_or), as are runs_ok and failures
    meta["wall_s"] = round(time.time() - t0, 1); meta["runs"] = C.released_or(TOT["binary"], len(R))
    meta["runs_ok"] = C.released_or(TOT["binary"], sum(r["ok"] for r in R))
    meta["failures"] = {k: C.released_or(TOT["binary"], int(v)) for k, v in
                        pd.Series([r["note"] for r in R if not r["ok"]]).value_counts().head(10).items()}
    rows, traj, per_stand = [], [], []
    for r in R:
        if r["ok"] and r.get("res"):
            for x in r["res"][1:]:
                per_stand.append(dict(stand=r["stand"], arm=r["arm"], year=x["year"], stock=x["stock"] + r["static_b"], gross=x["gross"],
                                      mort=x["mort_dying_tree"], mort0=x["mort_at_start"], dens0=r["dens0"], stock0=r["res"][0]["stock"] + r["static_b"]))
    P = pd.DataFrame(per_stand).merge(S[["stand_id", "PLT_CN", "STATE", "CONDPROP_UNADJ", "cadj"]], left_on="stand", right_on="stand_id")
    Y = CYCLES * CYLEN
    for arm in arms:
        Pa = P[P.arm == arm]; G = dict(stock0=0.0, stock10=0.0, gross=0.0, mort=0.0, mort0=0.0, dnum=0.0, dden=0.0, n=0, nframe=0)
        for st in aoi["states"]:
            des = Design(inv, aoi["evalids"][st]["current"]); Ps = Pa[Pa.STATE == st]; p5 = Ps[Ps.year == CYLEN]
            # FIA stock of the whole frame over the stock of the stands that ran: scales for sampling, skipped variants
            # and failed runs (1.0 when every stand ran)
            Tf = des.total(F["states"][st]["frame_stock"])[0]; Tr = des.total(p5.groupby("PLT_CN").stock0.sum())[0]; sc = Tf / Tr if Tr else np.nan
            G["stock0"] += Tf; G["stock10"] += sc * des.total(Ps[Ps.year == Y].groupby("PLT_CN").stock.sum())[0]
            for c in ("gross", "mort", "mort0"):
                G[c] += sc * des.total(Ps.groupby("PLT_CN")[c].sum())[0] / Y
            dz = p5[p5.dens0 >= DENSE]
            G["dnum"] += des.total(Ps[Ps.stand.isin(dz.stand)].groupby("PLT_CN").gross.sum() / Y)[0]
            G["dden"] += des.total((dz.CONDPROP_UNADJ * dz.cadj).groupby(dz.PLT_CN).sum())[0]
            G["n"] += int(p5.stand.nunique()); G["nframe"] += int(F["states"][st]["frame_n"])
            meta.setdefault("stock_scale", {})[f"{st}:{arm}"] = sc
        net = G["gross"] - G["mort"]

        def row(q, val, unit, defn, y0, y1, note=""):
            rows.append(dict(aoi_id=aoi["aoi_id"], engine="fvs", arm=arm, run_id=a.run_id, config_md5=aoi["config_md5"],
                             quantity=q, definition=defn, year_start=y0, year_end=y1, value=val, unit=unit,
                             foliage_included=False, n_units=C.released_or(TOT["binary"], G["n"]), note=note))
        row("stock", G["stock0"] * LB2TG, "Tg dry biomass", "ag_live", 0, 0, "FIA NSVB DRYBIO_AG of the initial tree list")
        row("gross_growth", G["gross"] * LB2TG, "Tg dry biomass yr-1", "survivor_growth_plus_dying_tree_growth_to_midpoint", 0, Y,
            "no ingrowth: FVS adds none without regeneration keywords")
        row("mortality", G["mort"] * LB2TG, "Tg dry biomass yr-1", "dying_tree", 0, Y, "trees that die, valued at the cycle midpoint")
        row("mortality", G["mort0"] * LB2TG, "Tg dry biomass yr-1", "dying_tree_at_start", 0, Y, "study FVS gate convention (start of cycle biomass)")
        row("net_growth", net * LB2TG, "Tg dry biomass yr-1", "gross_minus_dying_tree", 0, Y)
        row("removals", 0.0, "Tg dry biomass yr-1", "no_harvest_gate_run", 0, Y)
        row("dense_gross_growth_rate", G["dnum"] / G["dden"] * LBAC2MGHA if G["dden"] else np.nan, "Mg dry biomass ha-1 yr-1",
            "stands >= 200 Mg/ha at start", 0, Y)
        row("net_closure", ((G["stock10"] - G["stock0"]) / Y - net) * LB2TG, "Tg dry biomass yr-1", "stock change minus net growth, about 0", 0, Y)
        traj.extend([dict(scenario="gate_noharvest", climate="none", arm=arm, year=yy, pool="ag_live", value=v * LB2TG, unit="Tg dry biomass")
                     for yy, v in ((0, G["stock0"]), (Y, G["stock10"]))])
        # frame: the whole breakdown ("all") without sampling; with sampling it is the pre-sample count, not a released sum
        fr = G["nframe"] if not poly else C.small(G["nframe"], min_n) if F["sampled"] else C.released_or(TOT["all"], G["nframe"])
        meta[f"stands_{arm}"] = dict(run_ok=C.released_or(TOT["binary"], G["n"]), frame=fr)
    pd.DataFrame(rows).to_csv(out / "gate_components.csv", index=False)
    if a.keep_stand_values:                  # per stand values, restricted folder only, never released (docs/PERSEUS_ME_SCORE_PLAN.md)
        d = Path(a.keep_stand_values)
        if "restricted" not in str(d):
            raise SystemExit("refused: --keep-stand-values must be a restricted folder")
        d.mkdir(parents=True, exist_ok=True); os.chmod(d, 0o700)
        f = d / "fvs_gate_stand_values.parquet"
        P.assign(stock_scale=[meta["stock_scale"][f"{s}:{x}"] for s, x in zip(P.STATE, P.arm)]).to_parquet(f, index=False); os.chmod(f, 0o600)
    pd.DataFrame(traj).to_csv(out / "trajectory.csv", index=False)
    meta["engine_version"] = {v: meta[f"variant_{v}"]["binary_md5"] for v in used}
    (out / "engine_meta.json").write_text(json.dumps(meta, indent=1, default=str))
    print(pd.DataFrame(rows)[["arm", "quantity", "definition", "value", "unit"]].to_string()); print(json.dumps(meta, default=str)[:2000])


if __name__ == "__main__":
    main()
