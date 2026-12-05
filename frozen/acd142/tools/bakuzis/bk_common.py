# lineage: source tools/bakuzis/bk_common.py, original md5 ef74028c83fb60260de2ceb7e0bd7ab4
# path roots, site names and scheduler ids replaced by PME_* variables or placeholders by reproduce/lineage/rewrite_frozen.py; logic otherwise unchanged; see reproduce/lineage/frozen_rewrite.tsv
"""Bakuzis track T6 (docs/PERSEUS_ME_BAKUZIS_PLAN.md): plot groups, stand metrics, plot and group aggregation.

Plot rule: the subplot fixed area is the sample. A plot takes the forest type, SICOND and STDAGE of its largest forest
condition (COND_STATUS_CD 1, max CONDPROP_UNADJ, ties lowest CONDID); its values are condition values weighted by
CONDPROP_UNADJ divided by the plot's forest proportion. Per plot values never leave the restricted folder.
"""
import json, os, sys
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "workflow" / "scripts")); sys.path.insert(0, str(ROOT / "engines" / "fvs"))
HA = 2.4710538
KBA = np.pi / 40000.0                    # m2 per cm2 of DBH
TYPES = {100: "pine", 120: "spruce_fir", 800: "maple_beech_birch", 900: "aspen_birch"}
ORIGINS = (("young", 0, 30), ("middle", 31, 70), ("mature", 71, 10_000))
CAP, SEED, DMIN, NCYC, STEP = 40, 20261103, 2.49, 20, 5   # DMIN: FIA 1.0 in (2.54 cm) less 0.05 cm for engines that round DBH
REF_FT = (__import__("os").environ.get("PME_HOME", __import__("os").path.expanduser("~/perseus_me")) + "/ext/FIA/ENTIRE_REF_FOREST_TYPE.csv")


def restricted(d):
    d = Path(d); d.mkdir(parents=True, exist_ok=True); os.chmod(d, 0o700)
    if not (d / ".gitignore").exists():
        (d / ".gitignore").write_text("*\n")
    return d


def plot_groups(inv, frame_plts, seed=SEED, cap=CAP):
    """one row per frame plot: type, site (SICOND tertile within type), origin (STDAGE class), forest proportion,
    sampled flag. Returns (table, release dict of cut points and counts)."""
    CD = pd.read_parquet(Path(inv) / "conds.parquet")
    for c in ("CONDPROP_UNADJ", "FORTYPCD", "COND_STATUS_CD", "CONDID", "SICOND", "STDAGE"):
        CD[c] = pd.to_numeric(CD[c], errors="coerce")
    ft = pd.read_csv(REF_FT); f2g = dict(zip(ft.VALUE.astype(int), ft.TYPGRPCD.astype(int)))
    c = CD[(CD.COND_STATUS_CD == 1) & CD.PLT_CN.isin(set(frame_plts))]
    fp = c.groupby("PLT_CN").CONDPROP_UNADJ.sum().rename("forest_prop")
    top = c.sort_values(["PLT_CN", "CONDPROP_UNADJ", "CONDID"], ascending=[True, False, True]).drop_duplicates("PLT_CN")
    P = top[["PLT_CN", "FORTYPCD", "SICOND", "STDAGE"]].set_index("PLT_CN").join(fp).reset_index()
    P["type"] = [TYPES.get(f2g.get(int(x), 999), "other") if pd.notna(x) else "other" for x in P.FORTYPCD]
    P["origin"] = None
    for name, lo, hi in ORIGINS:
        P.loc[(P.STDAGE >= lo) & (P.STDAGE <= hi), "origin"] = name
    P["site"] = np.nan; cuts = {}
    for t, g in P[P.SICOND > 0].groupby("type"):
        q1, q2 = np.quantile(g.SICOND, [1 / 3, 2 / 3]); cuts[t] = [float(q1), float(q2)]
        P.loc[g.index, "site"] = np.where(g.SICOND <= q1, 1, np.where(g.SICOND <= q2, 2, 3))
    ok = P.site.notna() & P.origin.notna()
    P["grouped"] = ok
    rng = np.random.default_rng(seed); P["sampled"] = False
    for k, g in P[ok].sort_values("PLT_CN").groupby(["type", "site", "origin"]):
        idx = g.index.values if len(g) <= cap else g.index.values[np.sort(rng.permutation(len(g))[:cap])]
        P.loc[idx, "sampled"] = True
    gs = P[ok].groupby(["type", "site", "origin"]).agg(n=("PLT_CN", "size"), m=("sampled", "sum"))
    rel = dict(frame_plots=int(len(P)), grouped=int(ok.sum()), not_grouped_no_sicond=int(P.site.isna().sum()),
               not_grouped_no_stdage=int(P.origin.isna().sum()), sampled=int(P.sampled.sum()), sicond_tertile_cuts_ft=cuts,
               cap_per_group=cap, seed=seed,
               group_plots_frame_sampled={f"{t}|{int(s)}|{o}": [int(r.n), int(r.m)] for (t, s, o), r in gs.iterrows()})
    return P, rel


def metrics(S, D, H):
    """stems ha-1, DBH cm, height m of one stand -> TPH (DBH >= 2.49 cm, the FIA 1.0 in threshold less engine rounding), BAPH m2 ha-1, top height m (100 largest ha-1)"""
    S = np.asarray(S, float); D = np.asarray(D, float); H = np.asarray(H, float)
    k = (S > 0) & (D >= DMIN) & np.isfinite(D)
    S, D, H = S[k], D[k], H[k]
    tph = float(S.sum()); ba = float((S * KBA * D ** 2).sum())
    if tph <= 0:
        return tph, ba, np.nan
    o = np.argsort(-D, kind="stable"); s, h = S[o], H[o]
    cum = np.cumsum(s); w = np.clip(100.0 - (cum - s), 0.0, s)
    if w.sum() <= 0:
        w = s
    ok = np.isfinite(h) & (w > 0)
    return tph, ba, float((w[ok] * h[ok]).sum() / w[ok].sum()) if ok.any() else np.nan


def plot_values(R, stands, groups):
    """R: list of dict(stand, ok, m=[(TPH, BAPH, HT) per offset]); stands: DataFrame stand_id, PLT_CN, CONDPROP_UNADJ.
    Returns per plot and offset values of sampled plots whose every frame stand ran, and the count of dropped plots."""
    ok = {r["stand"]: r["m"] for r in R if r.get("ok")}
    S = stands[stands.PLT_CN.isin(groups[groups.sampled].PLT_CN)]
    bad = set(S.loc[~S.stand_id.isin(ok), "PLT_CN"])
    rows = []
    G = groups.set_index("PLT_CN")
    for p, g in S[~S.PLT_CN.isin(bad)].groupby("PLT_CN"):
        fp = float(G.at[p, "forest_prop"]); n = len(ok[g.stand_id.iloc[0]])
        for k in range(n):
            t = b = hw = hn = 0.0
            for sid, cp in zip(g.stand_id, g.CONDPROP_UNADJ):
                tph, ba, ht = ok[sid][k]
                t += cp * tph; b += cp * ba
                if np.isfinite(ht):
                    hw += cp * ht; hn += cp
            rows.append(dict(PLT_CN=p, offset=STEP * k, TPH=t / fp, BAPH=b / fp, HT=hw / hn if hn > 0 else np.nan))
    V = pd.DataFrame(rows).merge(groups[["PLT_CN", "type", "site", "origin", "STDAGE"]], on="PLT_CN")
    return V, len(bad)


def group_means(V, engine, arm):
    """group mean trajectories (released): plot means of TPH, BAPH, HT and age; QMD from the mean BAPH and TPH"""
    V = V.assign(age=V.STDAGE + V.offset)
    g = V.groupby(["type", "site", "origin", "offset"]).agg(age=("age", "mean"), HT=("HT", "mean"), TPH=("TPH", "mean"),
                                                            BAPH=("BAPH", "mean"), n_plots=("PLT_CN", "nunique"),
                                                            n_ht=("HT", "count")).reset_index()
    g["QMD"] = np.sqrt(g.BAPH / g.TPH.where(g.TPH > 0) / KBA)
    g.insert(0, "arm", arm); g.insert(0, "engine", engine)
    return g


def fia_percentiles(F, groups):
    """observed plot BAPH and SDI percentiles by forest type over every frame plot (current inventory, live DBH >= 1 in)"""
    rows = []
    for st, d in F["states"].items():
        for sid, t in d["tg"].items():
            u = t.TPA_UNADJ.values * HA
            rows.append(dict(PLT_CN=t.PLT_CN.iloc[0], tph=float(u.sum()), ba=float((u * KBA * (t.DIA.values * 2.54) ** 2).sum())))
    X = pd.DataFrame(rows).groupby("PLT_CN").sum().join(groups.set_index("PLT_CN")[["type", "forest_prop"]], how="inner")
    X["BAPH"] = X.ba / X.forest_prop; X["TPH"] = X.tph / X.forest_prop
    X["QMD"] = np.sqrt(X.BAPH / X.TPH / KBA); X["SDI"] = X.TPH * (X.QMD / 25.4) ** 1.605
    out = []
    for t, g in X.groupby("type"):
        out.append(dict(type=t, n_plots=len(g), BAPH_p99=float(np.quantile(g.BAPH, 0.99)), BAPH_p999=float(np.quantile(g.BAPH, 0.999)),
                        SDI_p99=float(np.quantile(g.SDI, 0.99)), SDI_p999=float(np.quantile(g.SDI, 0.999)),
                        BAPH_median=float(g.BAPH.median()), SDI_median=float(g.SDI.median())))
    return pd.DataFrame(out)
