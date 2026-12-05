"""FVS pair gate (gate.type: pairs): pair builder, holdout split, cycle mapping and pair runner.

Port of the NCASI study's registered FVS pair gate, rules pinned in config/gate/gate_pairs_v1.yaml:
  build_pairs   Python translation of pairs_for() and the gate pair loop of fvs/fvsgate_pairs_20261015.R (md5 21fcbb2b,
                lines 20-59 and 79-100): remeasured, fully forested, undisturbed, untreated, uncut pairs, observed
                components, t1 tree lists, the per state NSVB emulator.
  half_of       s41/fvs/fvsmr_run_20261015e.py (md5 769527f6) lines 59-60.
  prepare       the same driver, load_state() lines 198-207.
  run_pair      the same driver, run_pair() lines 83-184, single cycle path only, copied with the keyfile builder
                directory passed in the job. Arm keywords come from engines/fvs/arms.py (byte identical to the study's).
Framework rule v1.1 (gate_pairs_v1.yaml framework_choices, 29 October 2026, added after the stage b results were seen):
the t1 stand attributes come from the largest forested condition with ties broken by the lowest CONDID; tie_rule
"file_order" keeps the study's rule (first tied condition in file order) for reproduction stage a. Pair and tree ids
are written quoted (write_ids_csv) so their leading blanks survive a read back.
No coordinates are read. Pair ids (PLT_CN) stay in run folders on the host and are never printed.
"""
import csv, hashlib, math, os, shutil, sqlite3, subprocess, sys, tempfile
from pathlib import Path
import numpy as np
import pandas as pd

K = 0.112085                      # lb/ac to g/m2 (pair_builder line 17); K / 100 is lb/ac to Mg/ha
CLASS_EDGES = [0, 100, 200, 250, np.inf]
CLASS_LAB = ["c0_100", "c100_200", "c200_250", "c250p"]
PAIR_COLS = ["state", "pair_id", "t1_id", "INVYR1", "INVYR2", "REMPER", "n1", "B1_Mgha", "B2_Mgha", "obs_surv", "obs_ingr",
             "obs_mort", "obs_gg", "obs_net", "STDAGE", "SICOND_FVS", "SIBASE_FVS", "SISP_FVS", "SLOPE", "ASPECT", "FORTYPCD", "ELEV"]
TREE_COLS = ["pair_id", "tree_cn", "SPCD", "DIA", "HT", "CR", "TPA_UNADJ", "DRYBIO_AG"]


def half_of(pid):
    return "fit" if int(hashlib.md5(pid.encode()).hexdigest()[:8], 16) % 2 == 0 else "hold"


def rjust_ids(s):
    """R format() of a CN column: right justified to the column's common width (pair_builder lines 18, 87)"""
    s = s.astype(str)
    w = int(s.str.len().max()) if len(s) else 0
    return s.str.rjust(w)


def holdout_id_hash(P):
    """sha256 of the sorted holdout pair ids as stored, leading blanks kept (the split hashes the stored string)"""
    ids = sorted(P.pair_id[P.half == "hold"].astype(str)) if "half" in P else sorted(P.pair_id.astype(str))
    return hashlib.sha256("\n".join(ids).encode()).hexdigest()


def write_ids_csv(df, path):
    """CSV with every non numeric field quoted, so padded pair ids keep their leading blanks on read back"""
    df.to_csv(path, index=False, quoting=csv.QUOTE_NONNUMERIC)


def pair_key_hash(P):
    """sha256 of the sorted 't2:t1' PLT_CN strings, blanks stripped (gate_pairs_v1.yaml framework_choices)"""
    keys = sorted(f"{a.strip()}:{b.strip()}" for a, b in zip(P.pair_id.astype(str), P.t1_id.astype(str)))
    return hashlib.sha256("\n".join(keys).encode()).hexdigest()


def _fsum_by(df, key, col):
    return df.groupby(key, sort=False)[col].agg(lambda v: math.fsum(v.dropna()))


def build_pairs(fia_root, st, invyr=(2000, 2024), tie_rule="condid"):
    """gate pairs of one state from FIA DataMart CSVs: (pairs table, t1 trees, emulator coefficients, counts).
    tie_rule: "condid" (framework v1.1: lowest CONDID among conditions tied at the largest CONDPROP_UNADJ) or
    "file_order" (the study's rule, reproduction stage a)"""
    if tie_rule not in ("condid", "file_order"):
        raise ValueError(f"tie_rule {tie_rule}")
    F = Path(fia_root)
    pl = pd.read_csv(F / f"{st}_PLOT.csv", usecols=["CN", "PREV_PLT_CN", "INVYR", "REMPER", "ELEV", "COUNTYCD"],
                     dtype={"CN": str, "PREV_PLT_CN": str}, low_memory=False)
    pl = pl[(pl.INVYR >= invyr[0]) & (pl.INVYR <= invyr[1])]
    cd = pd.read_csv(F / f"{st}_COND.csv", usecols=["PLT_CN", "CONDID", "COND_STATUS_CD", "CONDPROP_UNADJ", "STDAGE", "SICOND_FVS",
                     "SIBASE_FVS", "SISP_FVS", "SLOPE", "ASPECT", "FORTYPCD", "DSTRBCD1", "DSTRBCD2", "DSTRBCD3", "TRTCD1", "TRTCD2",
                     "TRTCD3"], dtype={"PLT_CN": str}, low_memory=False)
    fp = _fsum_by(cd[cd.COND_STATUS_CD == 1], "PLT_CN", "CONDPROP_UNADJ")
    full = set(fp[fp >= 0.99].index)
    cns = set(pl.CN)
    pr = pl[pl.PREV_PLT_CN.notna() & pl.REMPER.notna() & (pl.REMPER > 0) & pl.CN.isin(full) & pl.PREV_PLT_CN.isin(cns)
            & pl.PREV_PLT_CN.isin(full)]
    n_all = len(pr)
    z = lambda c: c.isna() | (c == 0)
    c2 = cd[cd.PLT_CN.isin(set(pr.CN))]
    ok = z(c2.DSTRBCD1) & z(c2.DSTRBCD2) & z(c2.DSTRBCD3) & z(c2.TRTCD1) & z(c2.TRTCD2) & z(c2.TRTCD3)
    und = ok.groupby(c2.PLT_CN).all()
    pr = pr[pr.CN.isin(set(und[und].index))]
    n_undist = len(pr)
    tr = pd.read_csv(F / f"{st}_TREE.csv", usecols=["CN", "PLT_CN", "PREV_TRE_CN", "STATUSCD", "SPCD", "DIA", "HT", "CR", "TPA_UNADJ",
                     "DRYBIO_AG", "RECONCILECD"], dtype={"CN": str, "PLT_CN": str, "PREV_TRE_CN": str}, low_memory=False)
    tr = tr[tr.PLT_CN.isin(set(pr.CN) | set(pr.PREV_PLT_CN))]
    cut = set(tr.loc[tr.PLT_CN.isin(set(pr.CN)) & (tr.STATUSCD == 3), "PLT_CN"])
    pr = pr[~pr.CN.isin(cut)]
    tr = tr[tr.PLT_CN.isin(set(pr.CN) | set(pr.PREV_PLT_CN))]
    t1 = tr[tr.PLT_CN.isin(set(pr.PREV_PLT_CN)) & (tr.STATUSCD == 1) & (tr.DIA >= 1) & tr.DRYBIO_AG.notna() & tr.TPA_UNADJ.notna()]
    t1 = t1.rename(columns={"DRYBIO_AG": "b1", "TPA_UNADJ": "tpa1", "PLT_CN": "PLT1"})[["CN", "b1", "tpa1", "PLT1", "SPCD", "DIA", "HT", "CR"]]
    B1 = pd.DataFrame({"B1": (t1.b1 * t1.tpa1).groupby(t1.PLT1).sum(), "n1": t1.groupby("PLT1").size()})
    t2 = tr[tr.PLT_CN.isin(set(pr.CN))].merge(
        t1[["CN", "b1", "tpa1", "DIA", "HT"]].rename(columns={"CN": "T1CN", "DIA": "D1", "HT": "H1"}),
        left_on="PREV_TRE_CN", right_on="T1CN", how="left")
    t2 = t2.merge(pr[["CN", "PREV_PLT_CN", "REMPER", "INVYR"]].rename(columns={"CN": "PLT_CN"}), on="PLT_CN")
    live2 = t2[(t2.STATUSCD == 1) & (t2.DIA >= 1) & t2.DRYBIO_AG.notna() & t2.TPA_UNADJ.notna()].copy()
    sv = live2.b1.notna(); ig = live2.b1.isna() & live2.RECONCILECD.isin([1, 2])
    live2["_s"] = np.where(sv, (live2.DRYBIO_AG - live2.b1) * live2.TPA_UNADJ, 0.0)
    live2["_i"] = np.where(ig, live2.DRYBIO_AG * live2.TPA_UNADJ, 0.0)
    live2["_b"] = live2.DRYBIO_AG * live2.TPA_UNADJ
    gb = live2.groupby("PLT_CN", sort=False)
    g = pd.DataFrame({"surv": gb._s.sum(), "ingr": gb._i.sum(), "B2": gb._b.sum(), "REMPER": gb.REMPER.first(),
                      "PREV_PLT_CN": gb.PREV_PLT_CN.first(), "INVYR2": gb.INVYR.first()}).reset_index()
    dd = t2[(t2.STATUSCD == 2) & t2.b1.notna()]
    m = (dd.b1 * dd.tpa1).groupby(dd.PLT_CN).sum().rename("mort").reset_index()
    g = g.merge(m, on="PLT_CN", how="left").merge(B1, left_on="PREV_PLT_CN", right_index=True, how="left")
    g["mort"] = g.mort.fillna(0.0)
    nb = g.B1.isna(); g.loc[nb, "B1"] = 0.0; g.loc[nb, "n1"] = 0
    g["n1"] = g.n1.astype(int)
    c1 = cd[cd.PLT_CN.isin(set(g.PREV_PLT_CN)) & (cd.COND_STATUS_CD == 1)].copy()
    c1["_neg"] = -c1.CONDPROP_UNADJ
    mx = c1.groupby("PLT_CN").CONDPROP_UNADJ.transform("max")
    n_tie = int((c1[c1.CONDPROP_UNADJ == mx].groupby("PLT_CN").size() > 1).sum())     # t1 plots with a tie at the largest
    keys = ["_neg", "CONDID"] if tie_rule == "condid" else ["_neg"]                  # condid: lowest CONDID; file_order: study
    c1 = c1.sort_values(keys, kind="mergesort", na_position="last").groupby("PLT_CN", sort=False).head(1)
    pl1 = pl[pl.CN.isin(set(g.PREV_PLT_CN))][["CN", "INVYR", "ELEV"]].rename(columns={"CN": "PREV_PLT_CN", "INVYR": "INVYR1"})
    S = g.merge(c1[["PLT_CN", "STDAGE", "SICOND_FVS", "SIBASE_FVS", "SISP_FVS", "SLOPE", "ASPECT", "FORTYPCD"]].rename(
        columns={"PLT_CN": "PREV_PLT_CN"}), on="PREV_PLT_CN", how="left").merge(pl1, on="PREV_PLT_CN", how="left")
    S = S.merge(pl[["CN", "COUNTYCD"]].rename(columns={"CN": "PLT_CN"}), on="PLT_CN", how="left")
    # R merges sort the table by the t1 plot CN (numeric)
    S = S.assign(_o=S.PREV_PLT_CN.astype("int64")).sort_values("_o", kind="mergesort").drop(columns="_o").reset_index(drop=True)
    k = K / 100
    S["pair_id"] = rjust_ids(S.PLT_CN); S["t1_id"] = rjust_ids(S.PREV_PLT_CN); S["state"] = st
    S["obs_surv"] = S.surv / S.REMPER * k; S["obs_ingr"] = S.ingr / S.REMPER * k; S["obs_mort"] = S.mort / S.REMPER * k
    S["B1_Mgha"] = S.B1 * k; S["B2_Mgha"] = S.B2 * k
    S["obs_gg"] = S.obs_surv + S.obs_ingr; S["obs_net"] = S.obs_surv + S.obs_ingr - S.obs_mort
    P = S[PAIR_COLS + ["COUNTYCD"]].copy()
    tt = t1.merge(S[["PREV_PLT_CN", "pair_id"]], left_on="PLT1", right_on="PREV_PLT_CN")
    tt = tt.assign(_o=tt.PLT1.astype("int64")).sort_values("_o", kind="mergesort")
    T = pd.DataFrame({"pair_id": tt.pair_id.values, "tree_cn": tt.CN.values, "SPCD": tt.SPCD.values, "DIA": tt.DIA.values,
                      "HT": tt.HT.values, "CR": tt.CR.values, "TPA_UNADJ": tt.tpa1.values, "DRYBIO_AG": tt.b1.values})
    # emulator fit data: t1 trees and t2 live trees of the pairs before the no t2 live tree drop (pair_builder line 96)
    fd = pd.concat([t1[["SPCD", "DIA", "HT"]].assign(B=t1.b1.values), live2[["SPCD", "DIA", "HT"]].assign(B=live2.DRYBIO_AG.values)])
    fd = fd[(fd.HT > 0) & (fd.B > 0)]
    co = fit_emulator(fd)
    counts = dict(pairs_all=n_all, pairs_undisturbed=n_undist, pairs_gate=len(P), pairs_no_t1_trees=int((P.n1 == 0).sum()), t1_trees=len(T),
                  t1_plots_condprop_tie=n_tie, tie_rule=tie_rule)
    return P, T, co, counts


def fit_emulator(fd):
    """{SPCD or -1 softwood / -2 hardwood: (b, c)} of ln B = a + b ln DIA + c ln HT (pair_builder lines 96-100)"""
    co = {}
    def fit(d):
        X = np.c_[np.ones(len(d)), np.log(d.DIA.values), np.log(d.HT.values)]
        return np.linalg.lstsq(X, np.log(d.B.values), rcond=None)[0]
    for s, d in fd.groupby("SPCD"):
        if len(d) >= 50:
            b = fit(d); co[int(s)] = (float(b[1]), float(b[2]))
    for s, d in fd.assign(grp=np.where(fd.SPCD < 300, -1, -2)).groupby("grp"):
        b = fit(d); co[int(s)] = (float(b[1]), float(b[2]))
    return co


def load_study(w0, st):
    """the study's own inputs (fvs/work): pairs, trees, emulator coefficients"""
    w0 = Path(w0)
    P = pd.read_csv(w0 / f"pairs_{st}.csv", dtype={"pair_id": str, "t1_id": str})
    T = pd.read_csv(w0 / f"trees_{st}.csv", dtype={"pair_id": str, "tree_cn": str})
    c = pd.read_csv(w0 / "emul_coef_20261015.csv")
    co = {int(r.SPCD): (r.b, r.c) for r in c[c.state == st].itertuples()}
    return P, T, co


def prepare(P):
    """half, state level fill values over the whole pair table, AGB class (driver lines 198-207)"""
    P = P.copy()
    P["half"] = [half_of(p) for p in P.pair_id]
    P["si_med"] = float(P.loc[P.SICOND_FVS > 0, "SICOND_FVS"].median()); P["age_med"] = float(P.loc[P.STDAGE > 0, "STDAGE"].median())
    P["cls"] = pd.cut(P.B1_Mgha, CLASS_EDGES, right=False, labels=CLASS_LAB).astype(str)
    return P


def cycle_of(remper):
    return max(1, int(round(remper)))      # driver line 226, Python 3 round


def make_jobs(variant, P, tg, coef, arms, kwfun, binary, ikdir, scratch):
    """one job per pair and arm; kwfun(arm, inv_year, cycle) gives the arm's keyword block (driver lines 210-231)"""
    si_med = float(P.si_med.iloc[0]); age_med = float(P.age_med.iloc[0])
    jobs = []
    for arm in arms:
        for r in P.itertuples():
            si = r.SICOND_FVS if (pd.notna(r.SICOND_FVS) and r.SICOND_FVS > 0) else si_med
            age = r.STDAGE if (pd.notna(r.STDAGE) and r.STDAGE > 0) else age_med
            stand = dict(site_index=float(si), age=float(age), aspect=float(r.ASPECT if pd.notna(r.ASPECT) else 0),
                         slope=float(r.SLOPE if pd.notna(r.SLOPE) else 5), elevft=float(r.ELEV if pd.notna(r.ELEV) else 1000),
                         forest_type=int(r.FORTYPCD) if pd.notna(r.FORTYPCD) else None)
            if stand["forest_type"] is None:
                stand.pop("forest_type")
            tr = tg.get(r.pair_id)
            cyc = cycle_of(r.REMPER)
            jobs.append(dict(variant=variant, pair_id=r.pair_id, arm=arm, cal_kw=kwfun(arm, int(r.INVYR1), cyc), bin=str(binary),
                             ikdir=str(ikdir), scratch=scratch, inv_year=int(r.INVYR1), cycle=cyc, stand=stand,
                             sisp=int(r.SISP_FVS) if pd.notna(r.SISP_FVS) else -9, coef=coef,
                             trees=(tr[["SPCD", "DIA", "HT", "CR", "TPA_UNADJ", "DRYBIO_AG"]].to_dict("records") if tr is not None else [])))
    return jobs


def run_pair(job):
    """single cycle FVS projection of one pair's t1 tree list (driver run_pair, ncyc 1 path)"""
    sys.path.insert(0, job["ikdir"])
    import inventory_keyfile as ik
    v = job["variant"]
    trees = pd.DataFrame(job["trees"])
    out = {"pair_id": job["pair_id"], "ok": False, "n_static": 0, "n_trees": len(trees)}
    if len(trees) == 0:
        out.update(ok=True, fvs_surv=0.0, fvs_mort=0.0, fvs_B1=0.0, note="no_t1_trees")
        return out
    trees["alpha"] = [ik.resolve_fvs_code(int(s), v, use_spctrn=True, other_fallback=True)[0] for s in trees["SPCD"]]
    static = trees[trees["alpha"].isna()]
    fv = trees[trees["alpha"].notna()].copy()
    out["n_static"] = len(static)
    fv["first"] = (fv["SPCD"] == job["sisp"]).astype(int)
    fv = fv.sort_values("first", ascending=False, kind="stable").reset_index(drop=True)
    fv["tree_num"] = np.arange(1, len(fv) + 1)
    cr_missing = set(fv.loc[fv["CR"].isna() | (fv["CR"] <= 0), "tree_num"])
    tdf = pd.DataFrame({"tree_count": fv["TPA_UNADJ"], "species": fv["SPCD"].astype(int), "diameter": fv["DIA"].clip(upper=99.9),
                        "ht": fv["HT"].fillna(0).clip(lower=0), "crratio": fv["CR"].fillna(50).where(fv["CR"] > 0, 50)})
    n = job["cycle"]
    extra = ("NOTRIPLE\n" f"TIMEINT   {0:>10d}{n:>10d}\n" "TREELIST           0\n"
             "DATABASE\nDSNOUT\nfvsout.db\nTREELIDB           2\nEND")
    if job["cal_kw"]:
        extra += "\n" + job["cal_kw"]
    key = ik.make_inventory_keyfile(stand_df=pd.DataFrame([job["stand"]]), tree_df=tdf, stand_id="P" + job["pair_id"][-12:], variant=v,
                                    inv_year=int(job["inv_year"]), num_cycles=1, calibration_keywords=extra,
                                    use_spctrn=True, spctrn_other_fallback=True)
    lines = key.split("\n")
    i0 = next(i for i, l in enumerate(lines) if l.startswith("TREEDATA")) + 1
    for k in range(len(fv)):
        if (k + 1) in cr_missing:
            l = lines[i0 + k]
            lines[i0 + k] = l[:34] + " " + l[35:]
    work = tempfile.mkdtemp(prefix="pg_", dir=job["scratch"])
    try:
        Path(work, "s.key").write_text("\n".join(lines))
        env = dict(os.environ); env.pop("FVS_GREGDG", None); env.pop("FVS_GREGHG", None)
        r = subprocess.run([job["bin"], "--keywordfile=s.key"], cwd=work, env=env, capture_output=True, timeout=300)
        db = Path(work, "fvsout.db")
        if not db.exists():
            out["note"] = f"no db rc={r.returncode}"; return out
        con = sqlite3.connect(str(db))
        tl = pd.read_sql("select Year, TreeId, TPA, DBH, Ht from FVS_TreeList", con)
        con.close()
        y0 = int(job["inv_year"])
        tl["tree_num"] = tl["TreeId"].astype(str).str[1:].astype(int)
        fv = fv.set_index("tree_num")
        co = job["coef"]
        keyc = [s if s in co else (-1 if s < 300 else -2) for s in fv["SPCD"].astype(int)]
        bb = np.array([co[k][0] for k in keyc]); cc = np.array([co[k][1] for k in keyc])
        b1 = fv["DRYBIO_AG"].values
        stat_b = float(np.sum(static["TPA_UNADJ"] * static["DRYBIO_AG"]))
        y1 = y0 + n
        if set(tl["Year"]) != {y0, y1}:
            out["note"] = f"years {sorted(set(tl['Year']))}"; return out
        a = tl[tl["Year"] == y0].set_index("tree_num"); b = tl[tl["Year"] == y1].set_index("tree_num")
        if len(a) != len(fv) or len(b) != len(fv):
            out["note"] = f"records {len(a)} {len(b)} vs {len(fv)}"; return out
        D1, H1 = a.loc[fv.index, "DBH"].values, a.loc[fv.index, "Ht"].values
        D2, H2 = b.loc[fv.index, "DBH"].values, b.loc[fv.index, "Ht"].values
        T1, T2 = a.loc[fv.index, "TPA"].values, b.loc[fv.index, "TPA"].values
        b2 = b1 * np.exp(bb * (np.log(D2) - np.log(D1)) + cc * (np.log(H2) - np.log(H1)))
        out.update(ok=True, fvs_surv=float(np.sum(T2 * (b2 - b1))), fvs_mort=float(np.sum((T1 - T2) * b1)),
                   fvs_B1=float(np.sum(T1 * b1) + stat_b), fvs_B2=float(np.sum(T2 * b2) + stat_b),
                   tpa_start=float(T1.sum()), tpa_end=float(T2.sum()), note="")
        return out
    except Exception as e:  # recorded, never silent
        out["note"] = f"error {type(e).__name__}: {e}"[:200]; return out
    finally:
        shutil.rmtree(work, ignore_errors=True)
