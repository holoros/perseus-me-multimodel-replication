# lineage: derived from tools/acd142/r0_maps.py (source md5 8ba092de03ec65170d94a228ca0cda0d) by reproduce/lineage/derive_public_maps.py
# public-coordinate path: reads esi_by_pltcn.csv built by reproduce/public/r0_esi_public.R; env PME_HOME, PME_FIA_ROOT
"""R0/R1: per-plot csi maps (restricted) for the C2 hold, treated and Bakuzis sets; release source counts only."""
import os, sys, json
from pathlib import Path
import numpy as np, pandas as pd
PME = Path(os.environ.get("PME_HOME", str(Path.home() / "perseus_me"))); FIA = os.environ["PME_FIA_ROOT"]; R = PME / "me_state/acd142"; os.umask(0o077)
sys.path.insert(0, str(PME / "tracks/G/engines/acd141")); sys.path.insert(0, str(PME / "tracks/G/engines/fvs"))
import acd_site as AS, pairs as PG
E = pd.read_csv(R / "restricted/esi_by_pltcn.csv", dtype={"PLT_CN": str}); E["PLT_CN"] = E.PLT_CN.str.strip()
# public path: every visit keeps the ESI read at its own public (fuzzed, swapped) position, 14 m fallback; no cross-visit propagation
E = E.set_index("PLT_CN")
C = AS.cond_table(FIA, "ME"); LF = AS.largest_forest(C)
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
    both = D[(D.esi_src == "public") & (D.sicond_src == "sicond_x_0.3048")]
    rel.append(dict(set=s, arm="esi_vs_sicond_public_only", source=f"r={np.corrcoef(both.esi, both.sicond)[0,1]:.3f}; mean diff esi-sicond={np.mean(both.esi-both.sicond):.2f} m",
                    n=len(both), p05=np.nan, p50=np.nan, p95=np.nan))
out = pd.DataFrame(rel); out.to_csv(R / "release/r0_csi_sources_by_set.csv", index=False); print(out.to_string())
