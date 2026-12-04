# lineage: file as published in PR 2 or 3, original md5 539ed7a134c952de3ec1d3a97ab319b0
# path roots replaced by PME_* environment variables or expanduser forms: 5 literal path(s) now resolve through the home directory (~/perseus_me); logic otherwise unchanged; see reproduce/lineage/withheld_rewrite.tsv
"""Assemble the equal-weight ensembles with 14.3 (E3_a143, E8f_a143) next to the old W a3 rows, on the common basis with C5 net in place of P4.
Stage 1 S (C1 primary_sw, C2 a1b_common, C3 primary, C4bfm primary_sw) from the ensfw stage 1 npz (tag a; tag s checked), C5 net from the registered C5
draw stream (frames of the IMF2 track plus 14.3 pair rows), P3 from the ensemble Bakuzis lines (noR5). MPI via imf2_lib.mpi_from (same weights).
Aggregates only. usage: assemble_ens.py"""
import json, os, sys
from pathlib import Path
import numpy as np, pandas as pd
E = Path(__import__("os").path.expanduser("~/perseus_me/tracks/acd143/ensfw")); RE = Path(__import__("os").path.expanduser("~/perseus_me/me_state/acd143/work/ensfw")); OUT = E / "out/assemble"; OUT.mkdir(parents=True, exist_ok=True)
os.environ["IMF_OUT"] = str(OUT); sys.path.insert(0, str(E / "imf2tools"))
import imf2_lib as L, swap143 as SW  # noqa: E402
sys.path.insert(0, __import__("os").path.expanduser("~/perseus_me/me_state/v26_W/rc_a3/code/repo/tools/mpi2")); sys.path.insert(0, __import__("os").path.expanduser("~/perseus_me/me_state/v26_W/rc_a3/code/repo/tools/composite"))
sys.path.insert(0, __import__("os").path.expanduser("~/perseus_me/me_state/v26_W/rc_a3/code/repo/tools/score"))
import mpi2 as M2  # noqa: E402
doms, aw, _, _, _ = L.domains(); K = len(doms)
C2 = pd.read_parquet(L.RS_IN / "c2_frame.parquet"); C5 = pd.read_parquet(L.RS_IN / "c5_frame.parquet")
Mp2 = np.load(L.RS_IN / "c2_Mp.npy"); Mp5 = np.load(L.K7W / "c5_a/c5h_a_Mp.npy")
v2 = SW.c2_vals(C2.pair_id.values); v5 = SW.c5_vals(C5.pair_id.values)
for i, q in enumerate(L.Q):
    C2[f"a143_{q}"] = v2[:, i]; C5[f"a143_{q}"] = v5[:, i]
MIX = {"E3": ["osm", "fvsd", "fvsa"], "E3_a143": ["osm", "fvsd", "a143"],
       "E8f": ["osm", "fvsd", "fvsa", "cem", "landis", "cbmg", "cbma"], "E8f_a143": ["osm", "fvsd", "a143", "cem", "landis", "cbmg", "cbma"]}
KEY = {"E3": "ensemble|E3_fvs_osm", "E3_a143": "ensemble|E3_a143", "E8f": "ensemble|E8f", "E8f_a143": "ensemble|E8f_a143"}


def c2S(mem, C=None, M=None):
    C = C2 if C is None else C; M = Mp2 if M is None else M
    p = L.mix_pred(C, mem); s, b, r = L.comp_S(p, C, C.pstar.values & np.isfinite(p["n"]), doms, aw, M); return s, b, r


def c5S(mem, C=None, M=None):
    C = C5 if C is None else C; M = Mp5 if M is None else M
    cov = np.logical_and.reduce([np.isfinite(C[f"{e}_n"].values) for e in mem]); dom = C.dom.values
    mp = [L.dmeans(C[f"{e}_n"].values, cov, dom, doms, M) for e in mem]
    mpt = np.mean([x[0] for x in mp], 0); mbt = np.mean([x[1] for x in mp], 0)
    op, ob, _ = L.dmeans(C.obs_n.values, cov, dom, doms, M)
    return float(abs(L.ln(mpt, op)[K])), np.abs(L.ln(mbt, ob)[:, K]), int(cov.sum())


def stage1(tag):
    z = np.load(RE / f"s1/{tag}/mpi23_a.npz"); out = {}
    for m, k in KEY.items():
        g = lambda c, v: (float(z[f"S|{k}|{c}|{v}|pt"][0]), np.asarray(z[f"S|{k}|{c}|{v}|bt"], float))  # noqa: E731
        out[m] = dict(C1=g("C1", "primary_sw"), C2=g("C2", "a1b_common"), C3=g("C3", "primary"), C4=g("C4bfm", "primary_sw"))
    return out


Sa = stage1("a"); Ss = stage1("s"); ST = L.stored(); P3o = L.p3_exact()
# ---- gates for the old rows: stage 1 rebuild vs stored W a3 arrays
chk = {}
for m, mm in (("E3", "E3"), ("E8f", "E8f")):
    d = {}
    for c in ("C1", "C2", "C3", "C4"):
        d[c] = dict(pt=abs(Sa[m][c][0] - ST[mm][c][0]), bt=float(np.nanmax(np.abs(Sa[m][c][1] - ST[mm][c][1]))))
    chk[f"stage1_rebuild_vs_stored_{m}"] = d
# tag s (row order shuffled, seed 7 in the hook) vs tag a
chk["stage1_tag_s_vs_a"] = {m: {c: dict(pt=abs(Sa[m][c][0] - Ss[m][c][0]), bt=float(np.nanmax(np.abs(Sa[m][c][1] - Ss[m][c][1])))) for c in Sa[m]} for m in Sa}
# P3 points from the Bakuzis scores (tag a and tag s)
def p3pts(tag):
    b = M2.bakuzis(RE / f"p3/bk_{tag}/release/bakuzis_scores.csv"); return {m: 100.0 * b[("ensemble", k.split("|")[1], "noR5")]["realism"] for m, k in KEY.items()}, b
P3a, ba = p3pts("a"); P3s, bs = p3pts("s")
chk["P3_old_vs_stored"] = {m: abs(P3a[m] - P3o[m]) for m in ("E3", "E8f")}
chk["P3_tag_s_vs_a"] = {m: abs(P3a[m] - P3s[m]) for m in P3a}
# ---- C2 and C5 from the registered draws (frames); C2 cross-check against stage 1
R = {}; draws = {}
for m, mem in MIX.items():
    s2, b2, r2 = c2S(mem); s5, b5, n5 = c5S(mem)
    chk.setdefault("C2_frames_vs_stage1", {})[m] = dict(pt=abs(s2 - Sa[m]["C2"][0]), bt=float(np.nanmax(np.abs(b2 - Sa[m]["C2"][1]))))
    if m in ("E3", "E8f"):
        chk.setdefault("C5_old_vs_stored", {})[m] = dict(pt=abs(s5 - ST[m]["C5"][0]), bt=float(np.nanmax(np.abs(b5 - ST[m]["C5"][1]))))
    c1, c3, c4 = Sa[m]["C1"], Sa[m]["C3"], Sa[m]["C4"]
    pil, mp, mb = L.mpi_from(c1, (Sa[m]["C2"][0], Sa[m]["C2"][1]), c3, P3a[m], c4, (s5, b5))
    draws[m] = mb; lo, hi = np.percentile(mb, [2.5, 97.5])
    R[m] = dict(MPI=mp, lo=float(lo), hi=float(hi), **pil, S_C1=c1[0], S_C2=Sa[m]["C2"][0], S_C3=c3[0], S_C4=c4[0], S_C5=s5, C5_pairs=n5)
chk["old_MPI_vs_reported"] = {"E3": abs(R["E3"]["MPI"] - 83.1770), "E8f": abs(R["E8f"]["MPI"] - 76.8000)}
# ---- genuine row-order shuffle (seed 7): permute frame rows AND the matching draw-matrix columns
rg = np.random.default_rng(7); p2 = rg.permutation(len(C2)); p5 = rg.permutation(len(C5))
C2s = C2.iloc[p2].reset_index(drop=True); C5s = C5.iloc[p5].reset_index(drop=True); Mp2s = Mp2[:, p2]; Mp5s = Mp5[:, p5]
sh = {}
for m, mem in MIX.items():
    a2, ab2, _ = c2S(mem, C2s, Mp2s); a5, ab5, _ = c5S(mem, C5s, Mp5s)
    sh[m] = dict(C2_pt=abs(a2 - c2S(mem)[0]), C2_bt=float(np.max(np.abs(ab2 - c2S(mem)[1]))), C5_pt=abs(a5 - c5S(mem)[0]), C5_bt=float(np.max(np.abs(ab5 - c5S(mem)[1]))))
chk["frames_row_shuffle_seed7"] = sh
# ---- second path (independent code): pandas groupby / explicit row repetition for C2 and C5 S, point and 10 draws; R for MPI later
def second(m):
    mem = MIX[m]; Wt = pd.Series(aw, index=doms); out = {}
    p = L.mix_pred(C2, mem); d = pd.DataFrame({"dom": C2.dom.values, **{f"p_{q}": p[q] for q in L.Q}, **{f"o_{q}": C2[f"obs_{q}"].values for q in L.Q}})[C2.pstar.values & np.isfinite(p["n"])]
    idx = np.where(C2.pstar.values & np.isfinite(p["n"]))[0]

    def s2(df):
        v = []
        for q in L.Q:
            g = df.groupby("dom").agg(m=(f"p_{q}", "mean"), o=(f"o_{q}", "mean"), n=("dom", "size")); g = g[g.n >= L.MIN_UNITS]
            r = np.log(np.maximum(g.m, L.FLOOR * g.o) / g.o).abs(); w = Wt.reindex(g.index); v.append(float((r * w).sum() / w.sum()))
        return float(np.mean(v))
    out["C2_pt"] = s2(d); b = []
    for k in range(10):
        rr = np.repeat(idx, Mp2[k][idx]); b.append(s2(d.iloc[np.searchsorted(idx, rr)]))
    out["C2_bt10"] = b
    cov = np.logical_and.reduce([np.isfinite(C5[f"{e}_n"].values) for e in mem]); i5 = np.where(cov)[0]
    def s5(ix, w=None):
        ww = np.ones(len(ix)) if w is None else w; num = np.mean([np.sum(C5[f"{e}_n"].values[ix] * ww) / ww.sum() for e in mem]); return float(abs(np.log(num / (np.sum(C5.obs_n.values[ix] * ww) / ww.sum()))))
    out["C5_pt"] = s5(i5); out["C5_bt10"] = [s5(i5, Mp5[k][i5].astype(float)) for k in range(10)]
    return out
sp = {m: second(m) for m in MIX}
chk["second_path_C2C5"] = {m: dict(C2_pt=abs(sp[m]["C2_pt"] - R[m]["S_C2"]), C5_pt=abs(sp[m]["C5_pt"] - R[m]["S_C5"]),
                                  C2_bt=float(np.max(np.abs(np.array(sp[m]["C2_bt10"]) - Sa[m]["C2"][1][:10]))),
                                  C5_bt=float(np.max(np.abs(np.array(sp[m]["C5_bt10"]) - c5S(MIX[m])[1][:10])))) for m in MIX}
# ---- framework rows and paired comparisons
FW = {"old": E / "out/gate", "new": E / "out/swap_a143", "add": E / "out/swap_a143add"}
fw = {k: pd.read_csv(v / "work/main/imf2_scores.csv").set_index("method") for k, v in FW.items()}
fd = {k: np.load(v / "restricted/main/draws.npz") for k, v in FW.items()}
pair = []
def diff(a, b, name):
    d = a - b; lo, hi = np.percentile(d, [2.5, 97.5]); pair.append(dict(comparison=name, diff=float(np.mean(d)) if False else float(a.mean() - b.mean()), lo=float(lo), hi=float(hi), share_pos=float((d > 0).mean())))
for m in ("E3", "E8f"):
    pair.append(dict(comparison=f"{m}_a143 minus {m} (old)", **{k: v for k, v in zip(("diff", "lo", "hi", "share_pos"), (R[m + "_a143"]["MPI"] - R[m]["MPI"], *np.percentile(draws[m + "_a143"] - draws[m], [2.5, 97.5]), float((draws[m + "_a143"] > draws[m]).mean())))}))
for st in ("forecast", "oracle"):
    n, o = f"IMF2_V1_{st}", f"IMF2_V1_{st}"
    pair.append(dict(comparison=f"IMF2 V1 {st} (14.3) minus IMF2 V1 {st} (old)", diff=float(fw["new"].MPI[n] - fw["old"].MPI[o]), **dict(zip(("lo", "hi"), np.percentile(fd["new"][n] - fd["old"][o], [2.5, 97.5]))), share_pos=float((fd["new"][n] > fd["old"][o]).mean())))
    for m in ("E3", "E3_a143", "E8f", "E8f_a143"):
        pair.append(dict(comparison=f"IMF2 V1 {st} (14.3) minus {m}", diff=float(fw["new"].MPI[n] - R[m]["MPI"]), **dict(zip(("lo", "hi"), np.percentile(fd["new"][n] - draws[m], [2.5, 97.5]))), share_pos=float((fd["new"][n] > draws[m]).mean())))
        pair.append(dict(comparison=f"IMF2 V1 {st} (old) minus {m}", diff=float(fw["old"].MPI[o] - R[m]["MPI"]), **dict(zip(("lo", "hi"), np.percentile(fd["old"][o] - draws[m], [2.5, 97.5]))), share_pos=float((fd["old"][o] > draws[m]).mean())))
    pair.append(dict(comparison=f"IMF2 V1 {st} (14.3) minus OSM mortcal", diff=float(fw["new"].MPI[n] - fw["new"].MPI["osm_mc"]), **dict(zip(("lo", "hi"), np.percentile(fd["new"][n] - fd["new"]["osm_mc"], [2.5, 97.5]))), share_pos=float((fd["new"][n] > fd["new"]["osm_mc"]).mean())))
# P(rank 1) among {IMF2 V1 forecast, osm_mc, E3, E8f} old set and the 14.3 set
def prank(names, arrs):
    X = np.stack(arrs, 1); tie = np.abs(X - X.max(1, keepdims=True)) <= 1e-12; sh_ = tie / tie.sum(1, keepdims=True); return {n: float(sh_[:, i].mean()) for i, n in enumerate(names)}
pr = {"old_set": prank(["IMF2_V1_forecast_old", "osm_mc", "E3", "E8f"], [fd["old"]["IMF2_V1_forecast"], fd["old"]["osm_mc"], draws["E3"], draws["E8f"]]),
      "a143_set": prank(["IMF2_V1_forecast_a143", "osm_mc", "E3_a143", "E8f_a143"], [fd["new"]["IMF2_V1_forecast"], fd["new"]["osm_mc"], draws["E3_a143"], draws["E8f_a143"]]),
      "a143_set_oracle": prank(["IMF2_V1_oracle_a143", "osm_mc", "E3_a143", "E8f_a143"], [fd["new"]["IMF2_V1_oracle"], fd["new"]["osm_mc"], draws["E3_a143"], draws["E8f_a143"]])}
# ranking against the whole W a3 common basis table (C5 net view); new rows inserted
V = pd.read_csv(L.R / "v26_W/release/mpi26w_a3_views_common_basis.csv")
tab = V[["engine", "arm", "MPI_c5_net"]].dropna().copy(); tab["row"] = tab.engine + "." + tab.arm; tab = tab.rename(columns={"MPI_c5_net": "MPI"})[["row", "MPI"]]
tab = tab[~tab.row.isin(["ensemble.E3_fvs_osm", "ensemble.E8f"])]
base = pd.concat([tab, pd.DataFrame([dict(row="ensemble.E3_fvs_osm (old)", MPI=R["E3"]["MPI"]), dict(row="ensemble.E8f (old)", MPI=R["E8f"]["MPI"]),
        dict(row="IMF2 V1 forecast (old)", MPI=float(fw["old"].MPI["IMF2_V1_forecast"])), dict(row="IMF2 V1 oracle (old)", MPI=float(fw["old"].MPI["IMF2_V1_oracle"]))])])
new = pd.concat([tab, pd.DataFrame([dict(row="ensemble.E3_a143 (new)", MPI=R["E3_a143"]["MPI"]), dict(row="ensemble.E8f_a143 (new)", MPI=R["E8f_a143"]["MPI"]),
        dict(row="IMF2 V1 forecast (14.3)", MPI=float(fw["new"].MPI["IMF2_V1_forecast"])), dict(row="IMF2 V1 oracle (14.3)", MPI=float(fw["new"].MPI["IMF2_V1_oracle"]))])])
both = pd.concat([base.assign(set="old"), new.assign(set="new")]); 
base = base.sort_values("MPI", ascending=False).reset_index(drop=True); new = new.sort_values("MPI", ascending=False).reset_index(drop=True)
base.to_csv(OUT / "ranking_old.csv", index=False, float_format="%.4f"); new.to_csv(OUT / "ranking_new.csv", index=False, float_format="%.4f")
pd.DataFrame(pair).to_csv(OUT / "paired_differences.csv", index=False, float_format="%.4f")
pd.DataFrame(R).T.to_csv(OUT / "ensemble_rows.csv", float_format="%.4f")
np.savez_compressed(RE / "assemble_draws.npz", **draws)
json.dump(dict(checks=chk, prank=pr, P3=P3a, ensemble_rows=R), open(OUT / "assemble_checks.json", "w"), indent=1, default=float)
print(pd.DataFrame(R).T.round(3).to_string()); print(pd.DataFrame(pair).round(3).to_string()); print(json.dumps(pr, indent=1))
def mx(d):
    if isinstance(d, dict): return max(mx(v) for v in d.values())
    if isinstance(d, (list, tuple)): return max(mx(v) for v in d)
    return float(d)
for k, v in chk.items(): print("CHECK", k, "max", mx(v))
print("OLD MPI vs reported", chk["old_MPI_vs_reported"])
sys.stdout.flush(); os._exit(0)
