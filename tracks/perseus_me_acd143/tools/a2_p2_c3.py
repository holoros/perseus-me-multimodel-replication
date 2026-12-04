#!/usr/bin/env python3
"""A2 P2: C3 hindcast component of a tree list chain file on the frozen T4 draw streams. Replays the preamble of
tools/score/score.py main (domains, bd1, area weights, H1 setup, bdc from SeedSequence(seed).spawn(4)[2]) and the C3 block of
tools/mpi2/ext.py (frame_all, domain matrices, ratio, ln, MIN_UNITS) verbatim on a chain parquet, then the wmean of score.py.
Gate: the acd141 csi14 chain file must reproduce S|acd141|acd_v141|C3|primary pt and bt of me_state/mpi23/work/draws_a.npz to 1e-12.
usage: a2_p2_c3.py CHAIN.parquet OUT.json [--shuffle-seed N] [--check-key S|acd141|acd_v141|C3|primary]
Aggregates only are written (S point, 95 percent interval, per bin and domain counts), never chain values."""
import argparse, json, sys
from pathlib import Path
import numpy as np, pandas as pd, yaml
A2 = Path.home() / "perseus_me/tracks/acd142"
for p in ("tools/score", "tools/hindcast_all", "workflow/scripts", "engines/fvs", "tools/hindcast"):
    sys.path.insert(0, str(A2 / p))
import score as S
import aggregate_all as AA
ap = argparse.ArgumentParser(); ap.add_argument("chain"); ap.add_argument("out"); ap.add_argument("--shuffle-seed", type=int, default=None)
ap.add_argument("--check-key", default=""); a = ap.parse_args()
cfg = yaml.safe_load((A2 / "config/score/score_v1.yaml").read_text()); R = Path(cfg["run_root"]); B = int(cfg["bootstrap"]["draws"]); seed = int(cfg["bootstrap"]["seed"])
ft = pd.read_csv(cfg["ref_forest_type"]["path"]); ft2grp = dict(zip(ft.VALUE.astype(int), ft.TYPGRPCD.astype(int)))
E = cfg["evalid"]; inv = R / "inventory"
cur = S.fia_current(inv, E["current"]); grm = S.fia_grm(inv, E["grm"]); grp = S.plot_group(cur["CD"], ft2grp)
nrem = grp[grp.index.isin(grm["remeasured"])].value_counts()
kept = sorted(int(g) for g, n in nrem.items() if n >= cfg["domains"]["min_remeasured_plots"] and g != 999)
domains = [str(g) for g in kept] + ["other"]; dom = grp.map(lambda g: str(g) if g in kept else "other")
ss = np.random.SeedSequence(seed).spawn(4); bd1 = S.BD(inv, E["current"], B, np.random.default_rng(ss[0])); K = len(domains)
A_pt = bd1.point(S.dom_matrix(bd1, cur["area"], dom, domains)); aw = A_pt[:K] / A_pt[:K].sum()
H = S.h1_setup(A2 / "config/hindcast/perseus_me_hindcast.yaml", R / "hindcast/restricted"); _, CDh, _ = S.read_inv(H["Bv"])
gh = S.plot_group(CDh, ft2grp).map(lambda g: str(g) if g in kept else "other"); bdc = S.BD(H["Bv"], H["ev"], B, np.random.default_rng(ss[2]))
O, OFF, h1, nvp = H["O"], H["OFF"], H["h1"], H["nvp"]; h1s = set(h1); FLOOR = S.FLOOR


def ln(m, f):
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(f > 0, np.log(np.maximum(m, FLOOR * f) / f), np.nan)


def frame_all(Pq, hb):
    Pr = AA.chain_level(Pq, {k: v for k, v in OFF.items() if k[0] in set(Pq.chain_id)}, 30)
    failed = h1s - set(Pq.chain_id)
    M = O.merge(Pr, on=["chain_id", "visit"], how="left", suffixes=("_o", "_p")); M = M[~M.chain_id.isin(failed)].copy()
    M["offset"] = [OFF.get((c, v), np.nan) for c, v in zip(M.chain_id, M.visit)]
    M["bin"] = [H["AH"].bin_of(o, H["bins"]) for o in M.offset]
    sub = M[M.bin == hb]
    keep = [c for c, v in zip(sub.chain_id, sub.visit) if c in set(nvp[nvp >= v].index) & h1s]
    sub = sub[sub.chain_id.isin(set(keep)) & sub.agc_stock_p.notna()]
    return pd.DataFrame(dict(chain_id=sub.chain_id.values, unit=sub.chain_id.map(H["unit"]).astype(str).values, y=sub.agc_stock_p.values, x=sub.agc_stock_o.values))


Pq = pd.read_parquet(a.chain)
if a.shuffle_seed is not None:     # row shuffle check: chain values reassigned among chains (seed N); the score must change
    rng = np.random.default_rng(a.shuffle_seed); ids = Pq.chain_id.unique(); perm = dict(zip(ids, rng.permutation(ids))); Pq = Pq.assign(chain_id=Pq.chain_id.map(perm))
pt, bt, nch_all = [], [], {}
for hb in cfg["quantities"]["C3"]:
    fr = frame_all(Pq, hb); fr["dom"] = fr.chain_id.map(H["v1plt"]).astype(str).map(gh).fillna("other"); ud = dict(zip(fr.unit, fr.dom))
    Yy = S.dom_matrix(bdc, fr.groupby("unit").y.sum(), ud, domains); Yx = S.dom_matrix(bdc, fr.groupby("unit").x.sum(), ud, domains)
    nch = np.array([(fr.dom == k).sum() for k in domains] + [len(fr)])
    r_pt = bdc.point(Yy) / bdc.point(Yx); r_bt = bdc.boot(Yy) / bdc.boot(Yx)
    e_pt = ln(r_pt, np.ones_like(r_pt)); e_bt = ln(r_bt, np.ones_like(r_bt))
    e_pt[:K][nch[:K] < S.MIN_UNITS] = np.nan; e_bt[:, :K][:, nch[:K] < S.MIN_UNITS] = np.nan
    pt.append(np.abs(e_pt[:K])); bt.append(np.abs(e_bt[:, :K])); nch_all[hb] = [int(x) for x in nch]
pt = np.array(pt); bt = np.stack(bt, 1)


def wmean(x):
    w = np.broadcast_to(aw, x.shape); v = np.isfinite(x)
    per_q = np.nansum(np.where(v, x * w, 0), -1) / np.where(v, w, 0).sum(-1)
    return np.nanmean(per_q, -1)


s_pt = float(wmean(pt[None])[0]); s_bt = wmean(bt)
pts = lambda s: 100.0 * np.maximum(0.0, 1.0 - (np.exp(np.asarray(s, float)) - 1.0) / 0.50)
res = dict(chain_file_md5=__import__("hashlib").md5(Path(a.chain).read_bytes()).hexdigest(), S_pt=s_pt, S_lo95=float(np.percentile(s_bt, 2.5)), S_hi95=float(np.percentile(s_bt, 97.5)),
           P2_points=float(pts(s_pt)), P2_lo95=float(np.percentile(pts(s_bt), 2.5)), P2_hi95=float(np.percentile(pts(s_bt), 97.5)), chains_by_bin_domain_statewide=nch_all,
           domains=domains, shuffle_seed=a.shuffle_seed)
if a.check_key:
    z = np.load(R / "mpi23/work/draws_a.npz"); res["gate"] = dict(key=a.check_key, abs_diff_pt=float(abs(z[a.check_key + "|pt"][0] - s_pt)),
                                                                 max_abs_diff_bt=float(np.max(np.abs(z[a.check_key + "|bt"] - s_bt))))
Path(a.out).write_text(json.dumps(res, indent=1)); print(json.dumps({k: v for k, v in res.items() if k != "chains_by_bin_domain_statewide"}, default=float))
