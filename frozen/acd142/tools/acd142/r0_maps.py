"""R0/R1: per-plot csi maps (restricted) for the C2 hold, treated and Bakuzis sets; release source counts only."""
import os, sys, json
from pathlib import Path
import numpy as np, pandas as pd
PME = Path.home() / "perseus_me"; R = PME / "me_state/acd142"; os.umask(0o077)
sys.path.insert(0, str(PME / "tracks/G/engines/acd141")); sys.path.insert(0, str(PME / "tracks/G/engines/fvs"))
import acd_site as AS, pairs as PG
E = pd.read_csv(R / "restricted/esi_by_pltcn.csv", dtype={"PLT_CN": str}); E["PLT_CN"] = E.PLT_CN.str.strip()
# D3: a visit not located through its own PREV_PLT_CN chain takes the true ESI of its physical plot (UNITCD-COUNTYCD-PLOT)
PL = pd.read_csv(Path.home() / "fia_data/ME_PLOT.csv", usecols=["CN", "UNITCD", "COUNTYCD", "PLOT"], dtype={"CN": str}); PL["CN"] = PL.CN.str.strip()
PL["pk"] = PL.UNITCD.astype(str) + "-" + PL.COUNTYCD.astype(str) + "-" + PL.PLOT.astype(str)
E = E.merge(PL[["CN", "pk"]], left_on="PLT_CN", right_on="CN", how="left")
TK = E[E.esi_src == "true"].groupby("pk").esi.median()
assert E[E.esi_src == "true"].groupby("pk").esi.nunique().max() == 1
fix = (E.esi_src != "true") & E.pk.map(TK).notna()
E.loc[fix, "esi"] = E.loc[fix, "pk"].map(TK); E.loc[fix, "esi_src"] = "true_plotkey"
E = E.set_index("PLT_CN")
C = AS.cond_table("~/fia_data", "ME"); LF = AS.largest_forest(C)
PB = PG.prepare(pd.read_csv(PME / "pairs/me_state_std/pairs_built.csv", dtype={"pair_id": str, "t1_id": str}))
sets = {"c2hold": PB[PB.half == "hold"].t1_id.str.strip().unique(),
        "treated": pd.read_csv(PME / "me_state/v23_D/restricted/build/treated_pairs.csv", dtype={"t1_id": str}).t1_id.str.strip().unique(),
        "bakuzis": pd.read_csv(PME / "me_state/bakuzis/restricted/plot_groups.csv", dtype={"PLT_CN": str}).query("sampled").PLT_CN.str.strip().unique()}
rel = []
for s, ids in sets.items():
    rows = []
    for cn in ids:
        e = E.loc[cn] if cn in E.index else None
        lf = LF.get(int(cn))
        rows.append(dict(PLT_CN=cn, esi=float(e.esi) if e is not None else 14.0, esi_src=e.esi_src if e is not None else "missing_14",
                         sicond=float(lf["csi"]) if lf else 14.0, sicond_src=lf["csi_src"] if lf else "no_forest_cond_14"))
    D = pd.DataFrame(rows)
    for arm in ("esi", "sicond"):
        f = R / f"restricted/csimap_{s}_{arm}.csv"; D[["PLT_CN", arm]].rename(columns={arm: "csi"}).to_csv(f, index=False); os.chmod(f, 0o600)
    f = R / f"restricted/csimap_{s}_c14.csv"; D[["PLT_CN"]].assign(csi=14.0).to_csv(f, index=False); os.chmod(f, 0o600)
    for arm in ("esi", "sicond"):
        for src, g in D.groupby(f"{arm}_src"):
            rel.append(dict(set=s, arm=arm, source=src, n=len(g), p05=round(g[arm].quantile(.05), 2), p50=round(g[arm].median(), 2), p95=round(g[arm].quantile(.95), 2)))
    both = D[(D.esi_src == "true") & (D.sicond_src == "sicond_x_0.3048")]
    rel.append(dict(set=s, arm="esi_vs_sicond_true_only", source=f"r={np.corrcoef(both.esi, both.sicond)[0,1]:.3f}; mean diff esi-sicond={np.mean(both.esi-both.sicond):.2f} m",
                    n=len(both), p05=np.nan, p50=np.nan, p95=np.nan))
out = pd.DataFrame(rel); out.to_csv(R / "release/r0_csi_sources_by_set.csv", index=False); print(out.to_string())
