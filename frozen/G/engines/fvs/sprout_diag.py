#!/usr/bin/env python3
"""FVS stump sprout diagnostic for scenario set Amendment 2 (pre-16-November diagnostic only; never a scenario result).

Production scenario runs carry ESTAB NOSPROUT on every harvest run (engines/fvs/run_scenarios.py), so FVS adds no tree
record and run_gate.project() refuses any run that does. The diagnostic run with sprouts on needs the added records.
project_sprouts() is run_gate.project() copied unchanged (run_gate.py itself is not modified, so the gate is untouched)
except that records FVS adds after a cut are kept apart instead of failing the run:
  out["added"]      DataFrame Year, TreeId, Species, TPA, DBH, Ht of every added record in the tree list
  out["added_cut"]  DataFrame Year, TreeId, TPA of added records in the cut list
Biomass of an added record. Added records have no FIA tree and so no NSVB DRYBIO_AG to scale. They take the absolute
fit ln DRYBIO_AG = a + b ln DIA + c ln HT on the AOI's own live trees (by FIA species with n >= 50, else softwood or
hardwood), counted in ag_live only at DBH >= 1.0 in (the FIA live tree threshold, as for the inventory trees). Their
plot expansion is the mean w / TPA of the stand's own records (CONDPROP_UNADJ times the plot adjustment factor).
"""
import os, shutil, sqlite3, subprocess, sys, tempfile
import numpy as np
import pandas as pd

CYLEN = 5
DBH_MIN = 1.0


def fit_abs(trees):
    """(a, b, c) of ln DRYBIO_AG = a + b ln DIA + c ln HT by SPCD (n >= 50) and by softwood (-1) / hardwood (-2)"""
    d = trees[(trees.HT > 0) & (trees.DRYBIO_AG > 0) & (trees.DIA > 0)]
    d = d.assign(grp=np.where(d.SPCD < 300, -1, -2))
    co = {}
    def fit(g):
        X = np.c_[np.ones(len(g)), np.log(g.DIA), np.log(g.HT)]
        return tuple(float(x) for x in np.linalg.lstsq(X, np.log(g.DRYBIO_AG), rcond=None)[0])
    for s, g in d.groupby("SPCD"):
        if len(g) >= 50:
            co[int(s)] = fit(g)
    for s, g in d.groupby("grp"):
        co[int(s)] = fit(g)
    return co


def species_fia(sp, variant, ikdir):
    """FIA SPCD of an FVS Species value: numeric codes are FIA codes; alpha codes invert the keyfile builder's table"""
    s = str(sp).strip()
    if s.isdigit():
        return int(s)
    sys.path.insert(0, ikdir)
    import inventory_keyfile as ik
    inv = {str(a).strip().upper(): int(f) for f, a in dict(ik.FIA_TO_FVS_SP[variant]).items()}
    return inv.get(s.upper(), 999)          # unknown: hardwood group


def added_series(p, job, want):
    """per snapshot year: (ag of added records at DBH >= 1 after any cut, removals of added records, added stems all sizes)"""
    n = len(want); ag, rm, ns = [0.0] * n, [0.0] * n, [0.0] * n
    A = p.get("added")
    if A is None or not len(A):
        return ag, rm, ns
    co = job["coef_abs"]; wf = p["w_per_tpa"]
    C = p.get("added_cut")
    cut = {} if C is None or not len(C) else C.groupby(["Year", "TreeId"]).TPA.sum().to_dict()
    for k, y in enumerate(want):
        a = A[A.Year == y]
        for r in a.itertuples():
            sp = species_fia(r.Species, job["variant"], job["ikdir"])
            key = sp if sp in co else (-1 if sp < 300 else -2)
            aa, bb, cc = co[key]
            T = float(r.TPA); c = float(cut.get((y, r.TreeId), 0.0))
            ns[k] += wf * max(T - c, 0.0)
            if r.DBH >= DBH_MIN:
                B = float(np.exp(aa + bb * np.log(r.DBH) + cc * np.log(max(r.Ht, 0.1))))
                ag[k] += wf * max(T - c, 0.0) * B; rm[k] += wf * c * B
    return ag, rm, ns


def project_sprouts(job):
    """run_gate.project() with added records kept (see module docstring); everything else is that function verbatim"""
    sys.path.insert(0, job["ikdir"])
    import inventory_keyfile as ik
    v = job["variant"]; tr = pd.DataFrame(job["trees"]); ncyc = job.get("ncyc", 2)
    out = {"ok": False, "note": ""}
    tr["alpha"] = [ik.resolve_fvs_code(int(s), v, use_spctrn=True, other_fallback=True)[0] for s in tr.SPCD]
    static = tr[tr.alpha.isna()]; fv = tr[tr.alpha.notna()].copy()
    out["static_b"] = float((static.w * static.DRYBIO_AG).sum())
    if fv.empty:
        out.update(ok=True, note="no resolvable trees", empty=True); return out
    fv["first"] = (fv.SPCD == job["sisp"]).astype(int)
    fv = fv.sort_values("first", ascending=False, kind="stable").reset_index(drop=True)
    fv["tree_num"] = np.arange(1, len(fv) + 1)
    out["w_per_tpa"] = float(np.mean(fv.w.values / fv.tpa_stand.values))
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
        Path_key = os.path.join(work, "s.key")
        with open(Path_key, "w") as fh:
            fh.write("\n".join(lines))
        if job.get("keep_key"):
            out["key"] = "\n".join(lines)
        env = dict(os.environ); env.pop("FVS_GREGDG", None); env.pop("FVS_GREGHG", None)
        r = subprocess.run([job["bin"], "--keywordfile=s.key"], cwd=work, env=env, capture_output=True, timeout=600)
        db = os.path.join(work, "fvsout.db")
        if not os.path.exists(db):
            out["note"] = f"no db rc={r.returncode}"; return out
        con = sqlite3.connect(db); tl = pd.read_sql("select * from FVS_TreeList", con)
        spc = next((c for c in ("SpeciesFIA", "Species", "SpeciesFVS", "SpeciesPLANTS") if c in tl.columns), None)
        out["species_column"] = spc
        tl["Species"] = tl[spc] if spc else 999
        tl = tl[["Year", "TreeId", "Species", "TPA", "DBH", "Ht"]]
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
        isadd = tl.tree_num.isna() | ~tl.tree_num.isin(fv.index)
        out["added"] = tl[isadd][["Year", "TreeId", "Species", "TPA", "DBH", "Ht"]].reset_index(drop=True)
        tl = tl[~isadd]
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
            cadd = cl.tree_num.isna() | ~cl.tree_num.isin(fv.index)
            out["added_cut"] = cl[cadd][["Year", "TreeId", "TPA"]].reset_index(drop=True)
            out["cut_years"] = sorted(set(cl.Year))
            cl = cl[~cadd]
            out["cut"] = [cl[cl.Year == y].groupby("tree_num").TPA.sum().reindex(fv.index).fillna(0.0).values for y in want]
        out["want"] = want
        out.update(ok=True, fv=fv, snap=snap)
        return out
    except Exception as e:  # recorded, never silent
        out["note"] = f"error {type(e).__name__}: {e}"[:200]; return out
    finally:
        shutil.rmtree(work, ignore_errors=True)
