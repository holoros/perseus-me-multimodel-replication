#!/usr/bin/env python3
"""A2/A3 assembly shim: the acd143 arm A0 row of the PERSEUS-ME MPI through the frozen v2.3 stack (assemble23.py, mpi2.py, assemble22.py,
composite.py of tracks/acd142, imported unchanged). Nothing frozen is edited; the row enters in process:
  stage 1 (a2_score_run.py, once per tag a|s): tools/score/score.py with the registered hooks, v2.3 hook = ext23x (ext23.py + the a143 variant row);
          writes me_state/acd143/work/a2asm/<tag>/{draws,complete,mpi23}_<base>.npz with C1, C2, C3, C4bfm draws of the new row on the stored draw streams
  stage 2 (this file, mode row): BK row (P3, from the Bakuzis scores of the acd143 trajectory), harvest rows (P4, from the calibrated statewide
          scenario folder), C5 draws (c5_acd143.npz), then assemble23.views / pil -> pillar table, MPI, C5 net view; aggregates only.
modes:   gate   reproduce the acd141 reference row from the stored draws (MPI_registered 43.68 [41.68, 45.39]; MPI_c5_net 28.68 [26.68, 30.40])
         row    --tag a|s  [--bk SCORES.csv] [--scen DIR ...] [--shuffle-seed 7]: assemble the acd143 row (tag s is the row shuffle run)
usage:   a2_assemble.py gate | a2_assemble.py row --tag a --bk ...a2_bakuzis_scores.csv --scen .../scenarios --out DIR
Never prints identifiers; every number printed is an aggregate."""
import argparse, json, subprocess, sys
from pathlib import Path
import numpy as np
import pandas as pd
A142 = Path.home() / "perseus_me/tracks/acd142"
for p in ("tools/score", "tools/composite", "tools/mpi2", "tools/mpi21", "tools/mpi22", "tools/mpi23"):
    sys.path.insert(0, str(A142 / p))
import assemble23 as A23   # noqa: E402  frozen
import assemble22 as A22   # noqa: E402  frozen
import mpi2 as M2          # noqa: E402  frozen
EA = ("acd143", "acd_v143_A0"); PIL = A23.PIL
ME = Path.home() / "perseus_me/me_state"; HERE = Path(__file__).resolve().parent


def table(A, V, ea):
    out = {}
    for name, (H, D, o) in V.items():
        h = H[(H.engine == ea[0]) & (H.arm == ea[1])]
        if len(h):
            h = h.iloc[0]; out[name] = {k: float(h[k]) for k in PIL + ["MPI", "MPI_lo95", "MPI_hi95", "coverage"]}
    return out


def c5_view(A, V, ea, Z5):
    """C5 net view of assemble23.c5_sensitivity, for one row, with its C5 draws from the Z5 npz-like mapping"""
    rows = []
    for name, (H, D, o) in V.items():
        var = "a1b_statewide" if name == "common basis" else "a1b"; AA = dict(A); AA["D22"] = D
        r = H[(H.engine == ea[0]) & (H.arm == ea[1])]
        k = f"S|{ea[0]}|{ea[1]}|C5|{var}"
        if not len(r) or k + "|pt" not in Z5:
            continue
        pt, bt = A22.pil(AA, ea, o); c5p, c5b = float(M2.pts(Z5[k + "|pt"][0])), M2.pts(Z5[k + "|bt"])
        pt2, bt2 = pt.copy(), bt.copy(); pt2[3] = c5p; bt2[:, 3] = c5b[:bt2.shape[0]]   # equal length except in the 20 draw plumbing test (tag test)
        m, m2, mb2 = A22.mpi(pt), A22.mpi(pt2), A22.mpi(bt2)
        rows.append(dict(view=name, C5_variant=var, C5_points=c5p, C5_lo95=float(np.percentile(c5b, 2.5)), C5_hi95=float(np.percentile(c5b, 97.5)),
                         P4_registered=float(pt[3]), MPI_registered=float(m), MPI_C5_for_P4=float(m2), MPI_C5_lo95=float(np.percentile(mb2, 2.5)),
                         MPI_C5_hi95=float(np.percentile(mb2, 97.5))))
    return rows


def gate():
    A = A23.load("a", A23.W); V = A23.views(A); t = table(A, V, ("acd141", "acd_v141"))
    z5 = np.load(A23.R / "v23_D/release/c5_a.npz"); c5 = c5_view(A, V, ("acd141", "acd_v141"), z5)
    print(json.dumps(dict(acd141=t, c5=c5), indent=1, default=float))
    cb = t["common basis"]; g = c5[0]
    ok = (abs(cb["MPI"] - 43.6838) < 5e-4 and abs(cb["MPI_lo95"] - 41.6799) < 5e-4 and abs(cb["MPI_hi95"] - 45.3871) < 5e-4 and abs(g["MPI_C5_for_P4"] - 28.6838) < 5e-4)
    print("GATE", "PASS" if ok else "FAIL"); return 0 if ok else 1


def row(a):
    W = ME / "acd143/work/a2asm" / a.tag; base = "a" if a.tag in ("a", "test") else "s"
    A23.VARROWS.append(EA); A23.LABEL[EA] = "variant: acd143 arm A0 (A2/A3 shim; P2 and P3 no cuts, P1 C1 P4 P5 statewide with cut term active D13)"
    orig_h = A23.harvest
    if a.shuffle_seed is not None and base == "s":
        A23.harvest = lambda X, seed=None, v23=True, fia_rule="level": orig_h(X, a.shuffle_seed if seed is not None else None, v23, fia_rule)
    for d in ("bk_a", "bk_s"):   # registered ensemble P3 lines, copied read only
        if not (W / d).exists():
            import shutil; shutil.copytree(A23.W / d, W / d)
    A = A23.load(base, W)
    if a.bk:   # P3 row from the Bakuzis scores of the acd143 trajectory (score_v2.R, noR5 mode as acd141)
        b = pd.read_csv(a.bk)
        if a.shuffle_seed is not None and base == "s":   # row shuffle: flag counts reassigned among the relations of the row (seed N)
            rng = np.random.default_rng(a.shuffle_seed); i = b.index[(b.engine == EA[0]) & (b.arm == EA[1])]; b.loc[i, "groups_flagged"] = rng.permutation(b.loc[i, "groups_flagged"].values)
        tmp = W / "bk_acd143_scores.csv"; b.to_csv(tmp, index=False); BKn = M2.bakuzis(tmp)
        A["BK"].update({k: v for k, v in BKn.items() if k[:2] == EA}); M2.BK_ARM[EA] = EA
    if a.scen:   # P4 harvest rows: frozen mpi2.grid_rows / put_rows arithmetic on the calibrated statewide scenario folder(s)
        gr = M2.grid_rows([Path(x) for x in a.scen], EA[1])
        if a.shuffle_seed is not None and base == "s":   # row shuffle: scenario results reassigned among scenarios
            rng = np.random.default_rng(a.shuffle_seed); ks = [k for k in M2.SCEN if k in gr]; p = rng.permutation(len(ks)); gr = {k: gr[ks[j]] for k, j in zip(ks, p)}
        HVt = M2.put_rows(A["HVt"], EA[0], EA[1], gr); A["HVt"] = HVt
        A["HV"].update({k: v for k, v in M2.hv_from(HVt[(HVt.engine == EA[0]) & (HVt.arm == EA[1])]).items()})
    V = A23.views(A); t = table(A, V, EA)
    z = np.load(ME / "acd143/release/c5_frozen" / ("c5_acd143_shuf7.npz" if (a.shuffle_seed == 7 and base == "s") else "c5_acd143.npz"))
    Z5 = {}
    for k in z.files:
        if "|acd143|acd_v143|C5|" in "|" + k:
            Z5[k.replace("|acd143|acd_v143|C5|", "|acd143|acd_v143_A0|C5|")] = z[k]
    c5 = c5_view(A, V, EA, Z5)
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    res = dict(tag=a.tag, shuffle_seed=a.shuffle_seed, row=EA, pillars=t, c5=c5, bk=bool(a.bk), scen=a.scen)
    (out / f"a2_mpi_row_{a.tag}.json").write_text(json.dumps(res, indent=1, default=float))
    if "common basis" in t:   # second code path input
        cb = t["common basis"]; pd.DataFrame([dict(row=f"acd143_{a.tag}", **{p: cb[p] for p in PIL}, C5pts=c5[0]["C5_points"] if c5 else np.nan)]).to_csv(out / f"a2_pillars_{a.tag}.csv", index=False)
        r = subprocess.run(["Rscript", str(HERE / "a2_second.R"), str(out / f"a2_pillars_{a.tag}.csv")], capture_output=True, text=True); res["second_path"] = r.stdout.strip()
    print(json.dumps(res, indent=1, default=float)); return 0


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("mode", choices=["gate", "row"]); ap.add_argument("--tag", default="a"); ap.add_argument("--bk", default="")
    ap.add_argument("--scen", nargs="*", default=[]); ap.add_argument("--shuffle-seed", type=int, default=None); ap.add_argument("--out", default=str(ME / "acd143/release/a2"))
    a = ap.parse_args(); sys.exit(gate() if a.mode == "gate" else row(a))
