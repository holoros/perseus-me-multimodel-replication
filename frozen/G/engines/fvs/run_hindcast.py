#!/usr/bin/env python3
"""FVS hindcast runner (docs/HINDCAST_1999_PLAN.md, H1): each chain's first visit tree list projected with no harvest
through the measurement years of its later valid visits, one FVS cycle per remeasurement period (cycle length
round(REMPER), INVYR difference when REMPER is missing). Tree records stay one to one with the visit 1 tree list
(NOTRIPLE, no regeneration or ingrowth keywords, ESTAB NOSPROUT END). Aboveground biomass of each record at each cycle
boundary by the NSVB ratio emulator of the pair gate (engines/fvs/pairs.py): b = b1 exp(b ln(D/D1) + c ln(H/H1)).

The arm keywords are those of engines/fvs/arms.py; study_recal writes its FIXMORT records per cycle with that cycle's
length (1 - (1 - fa)^length, dated at the cycle start), the variable cycle form of arms.fixmort_lines.

Output (restricted, never committed): <out>/fvs__<arm>.parquet with one row per chain, visit 1 tree record and projected
visit (chain_id, tree_cn, visit, year, offset, tpa, b), and <out>/fvs__<arm>_meta.json. Nothing printed carries an id.
"""
import argparse, hashlib, json, os, shutil, sqlite3, subprocess, sys, tempfile, time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "workflow" / "scripts")); sys.path.insert(0, str(Path(__file__).resolve().parent))
import arms as A  # noqa: E402
import pairs as PG  # noqa: E402

NOSPROUT = "ESTAB\nNOSPROUT\nEND"


def md5(p):
    return hashlib.md5(Path(p).read_bytes()).hexdigest()


def fixmort_var(fa, lens, y0):
    """FIXMORT records of arms.fixmort_lines with a cycle specific proportion 1 - (1 - fa)^length_c, dated at the start of
    cycle c; one cycle gives the undated record of the single cycle path"""
    if not fa:
        return ""
    if len(lens) == 1:
        return A.fixmort_lines(fa, lens[0], 1, y0)
    out, y = [], int(y0)
    for n in lens:
        p = 1.0 - (1.0 - fa) ** n
        out.append(f"{'FIXMORT':<10}{str(y):>10}{0:>10d}{p:>10.6f}{0.0:>10.1f}{999.0:>10.1f}{1:>10d}{0:>10d}")
        y += n
    return "\n" + "\n".join(out)


def arm_keywords(arm, cal, rows, y0, lens):
    arm = A.canonical(arm)
    if arm in A.STUDY_ARMS:
        s = A.setting(rows, arm, "ne", "ME")
        return A.modkw(cal, s["kB"], s["PL"], s["PU"], s["kS"]) + fixmort_var(s["fa"], lens, y0)
    return A.keywords(arm, "ne", "ME", cal, rows, y0, len(lens), lens[0])


def run_chain(job):
    sys.path.insert(0, job["ikdir"])
    import inventory_keyfile as ik
    v = job["variant"]
    trees = pd.DataFrame(job["trees"])
    out = {"chain_id": job["chain_id"], "ok": False, "note": "", "rows": None}
    lens, y0 = job["lens"], int(job["inv_year"])
    years = [y0] + list(y0 + np.cumsum(lens))
    if len(trees) == 0:
        out.update(ok=True, note="no_t1_trees", rows=[]); return out
    trees["alpha"] = [ik.resolve_fvs_code(int(s), v, use_spctrn=True, other_fallback=True)[0] for s in trees["SPCD"]]
    static = trees[trees["alpha"].isna()]
    fv = trees[trees["alpha"].notna()].copy()
    fv["first"] = (fv["SPCD"] == job["sisp"]).astype(int)
    fv = fv.sort_values("first", ascending=False, kind="stable").reset_index(drop=True)
    fv["tree_num"] = np.arange(1, len(fv) + 1)
    rows = []
    for r in static.itertuples():
        for k, y in enumerate(years):
            rows.append((r.tree_cn, k + 1, y, y - y0, float(r.TPA_UNADJ), float(r.DRYBIO_AG)))
    if len(fv) == 0:
        out.update(ok=True, note="static_only", rows=rows); return out
    cr_missing = set(fv.loc[fv["CR"].isna() | (fv["CR"] <= 0), "tree_num"])
    tdf = pd.DataFrame({"tree_count": fv["TPA_UNADJ"], "species": fv["SPCD"].astype(int), "diameter": fv["DIA"].clip(upper=99.9),
                        "ht": fv["HT"].fillna(0).clip(lower=0), "crratio": fv["CR"].fillna(50).where(fv["CR"] > 0, 50)})
    extra = "NOTRIPLE\n" + "\n".join(f"TIMEINT   {c + 1:>10d}{n:>10d}" for c, n in enumerate(lens))
    extra += "\nTREELIST           0\nDATABASE\nDSNOUT\nfvsout.db\nTREELIDB           2\nEND"
    if job["nosprout"]:
        extra += "\n" + NOSPROUT
    if job["cal_kw"]:
        extra += "\n" + job["cal_kw"]
    key = ik.make_inventory_keyfile(stand_df=pd.DataFrame([job["stand"]]), tree_df=tdf, stand_id="H" + str(job["sid"]), variant=v,
                                    inv_year=y0, num_cycles=len(lens), calibration_keywords=extra, use_spctrn=True,
                                    spctrn_other_fallback=True)
    lines = key.split("\n")
    i0 = next(i for i, l in enumerate(lines) if l.startswith("TREEDATA")) + 1
    for k in range(len(fv)):
        if (k + 1) in cr_missing:
            l = lines[i0 + k]
            lines[i0 + k] = l[:34] + " " + l[35:]
    work = tempfile.mkdtemp(prefix="hc_", dir=job["scratch"])
    try:
        Path(work, "s.key").write_text("\n".join(lines))
        env = dict(os.environ); env.pop("FVS_GREGDG", None); env.pop("FVS_GREGHG", None)
        r = subprocess.run([job["bin"], "--keywordfile=s.key"], cwd=work, env=env, capture_output=True, timeout=600)
        db = Path(work, "fvsout.db")
        if not db.exists():
            out["note"] = f"no db rc={r.returncode}"; return out
        con = sqlite3.connect(str(db))
        tl = pd.read_sql("select Year, TreeId, TPA, DBH, Ht from FVS_TreeList", con)
        con.close()
        tl["tree_num"] = tl["TreeId"].astype(str).str[1:].astype(int)
        if set(tl["Year"]) != set(years):
            out["note"] = f"years {sorted(set(tl['Year']))} vs {years}"; return out
        extra_recs = int((~tl.tree_num.isin(set(fv.tree_num))).sum())
        if extra_recs:
            out["note"] = f"engine added {extra_recs} records"; return out
        fv = fv.set_index("tree_num")
        co = job["coef"]
        keyc = [s if s in co else (-1 if s < 300 else -2) for s in fv["SPCD"].astype(int)]
        bb = np.array([co[k][0] for k in keyc]); cc = np.array([co[k][1] for k in keyc])
        b1 = fv["DRYBIO_AG"].values
        a = tl[tl["Year"] == y0].set_index("tree_num")
        if len(a) != len(fv):
            out["note"] = f"records {len(a)} vs {len(fv)}"; return out
        D1, H1 = a.loc[fv.index, "DBH"].values, a.loc[fv.index, "Ht"].values
        cns = fv["tree_cn"].values
        Dp, Hp, ndrop = D1, H1, 0
        for k, y in enumerate(years):
            b_ = tl[tl["Year"] == y].set_index("tree_num").reindex(fv.index)
            miss = b_["TPA"].isna().values
            if miss.any() and (not job.get("drop_zero") or k == 0):
                out["note"] = f"records {int((~miss).sum())} vs {len(fv)} at {y}"; return out
            # T3: a record FVS no longer writes is dead; TPA 0, size carried from the previous cycle (no biomass counted)
            ndrop = max(ndrop, int(miss.sum()))
            D = np.where(miss, Dp, b_["DBH"].values); H = np.where(miss, Hp, b_["Ht"].values)
            T = np.where(miss, 0.0, b_["TPA"].values); Dp, Hp = D, H
            bk = b1 * np.exp(bb * (np.log(D) - np.log(D1)) + cc * (np.log(H) - np.log(H1)))
            rows += list(zip(cns, [k + 1] * len(fv), [y] * len(fv), [y - y0] * len(fv), T.astype(float), bk.astype(float)))
        out.update(ok=True, rows=rows, note=f"dropped_records {ndrop}" if ndrop else "")
        return out
    except Exception as e:  # recorded, never silent
        out["note"] = f"error {type(e).__name__}: {e}"[:200]; return out
    finally:
        shutil.rmtree(work, ignore_errors=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--restricted", required=True); ap.add_argument("--cfg", required=True)
    ap.add_argument("--arms", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--rule", default="primary"); ap.add_argument("--max-chains", type=int, default=0)
    ap.add_argument("--workers", type=int, default=int(os.environ.get("SLURM_CPUS_PER_TASK", "4")))
    a = ap.parse_args()
    if "restricted" not in a.restricted or "restricted" not in a.out:
        raise SystemExit("refused: inputs and outputs of the hindcast runner live in the restricted folder")
    cfg = yaml.safe_load(Path(a.cfg).read_text()); E = cfg["engines"]["fvs"]
    H_ = yaml.safe_load((ROOT / E["host"]).read_text())["fvs"]
    Rd = Path(a.restricted); out = Path(a.out); out.mkdir(parents=True, exist_ok=True); os.chmod(out, 0o700)
    V = pd.read_parquet(Rd / "chains.parquet")
    V = V[V[f"valid_{a.rule}"]]
    nv = V.groupby("chain_id").visit.max()
    keep = nv[nv >= 2].index
    V = V[V.chain_id.isin(set(keep)) & V.v2_in_design]
    ids = sorted(V.chain_id.unique())
    if a.max_chains:
        ids = ids[: a.max_chains]; V = V[V.chain_id.isin(set(ids))]
    T = pd.read_parquet(Rd / "obs_trees.parquet")
    B = Rd / "inventory_1999_2003"
    cd = pd.read_parquet(B / "conds.parquet"); pl = pd.read_parquet(B / "plots.parquet")
    v1 = V[V.visit == 1]
    t1 = T[T.PLT_CN.isin(set(v1.PLT_CN)) & (T.STATUSCD == 1) & (T.DIA >= 1) & T.DRYBIO_AG.notna() & T.TPA_UNADJ.notna()]
    # emulator: visit 1 trees and later live trees of the projected chain visits (pair builder rule, chain data)
    later = T[T.PLT_CN.isin(set(V.PLT_CN[V.visit >= 2])) & (T.STATUSCD == 1) & (T.DIA >= 1) & T.DRYBIO_AG.notna() & T.TPA_UNADJ.notna()]
    fd = pd.concat([t1[["SPCD", "DIA", "HT", "DRYBIO_AG"]], later[["SPCD", "DIA", "HT", "DRYBIO_AG"]]]).rename(columns={"DRYBIO_AG": "B"})
    coef = PG.fit_emulator(fd[(fd.HT > 0) & (fd.B > 0)])
    c1 = cd[cd.PLT_CN.isin(set(v1.PLT_CN)) & (cd.COND_STATUS_CD == 1)].copy()
    c1["_neg"] = -c1.CONDPROP_UNADJ
    c1 = c1.sort_values(["_neg", "CONDID"], kind="mergesort").groupby("PLT_CN", sort=False).head(1).set_index("PLT_CN")
    si_med = float(c1.loc[c1.SICOND_FVS > 0, "SICOND_FVS"].median()); age_med = float(c1.loc[c1.STDAGE > 0, "STDAGE"].median())
    elev = dict(zip(pl.CN, pl.ELEV)); var = dict(zip(pl.CN, pl.FVS_VARIANT))
    tg = dict(tuple(t1.groupby("PLT_CN")))
    rows_set = A.load_settings(ROOT / "config/fvs/study_recal_chosen_20261015.csv",
                               yaml.safe_load((ROOT / "config/fvs/arms.yaml").read_text())["study_recal"]["settings_md5"])
    import run_gate as RG
    acfg = yaml.safe_load((ROOT / "config/fvs/arms.yaml").read_text())
    cal = RG.cal_keywords("ne", H_["calibrated_tree"].get("ne"))
    A.check_base_block("ne", cal, acfg)
    scratch = os.environ.get("TMPDIR", "/tmp")
    for arm in [A.canonical(x) for x in a.arms.split(",")]:
        t0 = time.time()
        binary = A.binary(H_, arm, "ne")
        jobs = []
        for sid, cid in enumerate(ids, 1):
            d = V[V.chain_id == cid].sort_values("visit")
            p1 = d.PLT_CN.iloc[0]; y0 = int(d.INVYR.iloc[0])
            lens = []
            for r in d.iloc[1:].itertuples():
                n = int(round(r.REMPER)) if pd.notna(r.REMPER) and r.REMPER > 0 else int(r.INVYR - lens_prev_year(d, r.visit))
                lens.append(max(1, n))
            c = c1.loc[p1] if p1 in c1.index else None
            si = c.SICOND_FVS if (c is not None and pd.notna(c.SICOND_FVS) and c.SICOND_FVS > 0) else si_med
            age = c.STDAGE if (c is not None and pd.notna(c.STDAGE) and c.STDAGE > 0) else age_med
            stand = dict(site_index=float(si), age=float(age), aspect=float(c.ASPECT if c is not None and pd.notna(c.ASPECT) else 0),
                         slope=float(c.SLOPE if c is not None and pd.notna(c.SLOPE) else 5),
                         elevft=float(elev.get(p1) if pd.notna(elev.get(p1)) else 1000))
            if c is not None and pd.notna(c.FORTYPCD):
                stand["forest_type"] = int(c.FORTYPCD)
            tr = tg.get(p1)
            trees = [] if tr is None else tr.rename(columns={"CN": "tree_cn"})[["tree_cn", "SPCD", "DIA", "HT", "CR", "TPA_UNADJ", "DRYBIO_AG"]].to_dict("records")
            jobs.append(dict(variant="ne", chain_id=cid, sid=sid, cal_kw=arm_keywords(arm, cal, rows_set, y0, lens), bin=str(binary),
                             ikdir=H_["keyfile_builder_dir"], scratch=scratch, inv_year=y0, lens=lens, stand=stand,
                             sisp=int(c.SISP_FVS) if c is not None and pd.notna(c.SISP_FVS) else -9, coef=coef, trees=trees,
                             nosprout=bool(E.get("nosprout", True)), drop_zero=E.get("dropped_records") == "zero"))
        with ProcessPoolExecutor(a.workers) as ex:
            res = list(ex.map(run_chain, jobs, chunksize=4))
        rows = []
        for r in res:
            if r["ok"]:
                rows += [(r["chain_id"],) + tuple(x) for x in r["rows"]]
        df = pd.DataFrame(rows, columns=["chain_id", "tree_cn", "visit", "year", "offset", "tpa", "b"])
        df.to_parquet(out / f"fvs__{arm}.parquet", index=False)
        notes = pd.Series([r["note"] for r in res if not r["ok"]]).str.slice(0, 40).value_counts().to_dict()
        dropped = [int(r["note"].split()[1]) for r in res if r["ok"] and r["note"].startswith("dropped_records")]
        meta = dict(engine="fvs", arm=arm, rule=a.rule, chains=len(jobs), chains_ok=int(sum(r["ok"] for r in res)),
                    chains_failed=int(sum(not r["ok"] for r in res)), failure_notes=notes,
                    chains_no_t1_trees=int(sum(r["note"] == "no_t1_trees" for r in res)), chains_with_dropped_records=len(dropped), dropped_records_max=max(dropped) if dropped else 0,
                    dropped_records_rule=E.get("dropped_records", "fail"), binary=str(binary), binary_md5=md5(binary),
                    keyfile_builder_md5=md5(Path(H_["keyfile_builder_dir"], "inventory_keyfile.py")), calibrated_block_md5=A.md5_text(cal),
                    keyword_md5_first_chain=A.md5_text(jobs[0]["cal_kw"]) if jobs else None, nosprout=bool(E.get("nosprout", True)),
                    regeneration="none", emulator={str(k): v for k, v in coef.items()}, si_med=si_med, age_med=age_med,
                    cycle_rule="one cycle per remeasurement period, length round(REMPER), INVYR difference when REMPER is missing",
                    wall_s=round(time.time() - t0, 1), values_md5=md5(out / f"fvs__{arm}.parquet"))
        (out / f"fvs__{arm}_meta.json").write_text(json.dumps(meta, indent=1, default=str))
        for f in out.iterdir():
            os.chmod(f, 0o600)
        print(arm, "chains", meta["chains"], "ok", meta["chains_ok"], "failed", meta["chains_failed"], notes, "wall_s", meta["wall_s"])


def lens_prev_year(d, visit):
    return int(d[d.visit == visit - 1].INVYR.iloc[0])


if __name__ == "__main__":
    main()
