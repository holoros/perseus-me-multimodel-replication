"""R0.3 tree linkage check on a 5% sample of C2 hold plots (seed 20261107). Release: counts and shares only."""
import sys, json
from pathlib import Path
import numpy as np, pandas as pd
PME = Path.home() / "perseus_me"; R = PME / "me_state/acd142"
sys.path.insert(0, str(PME / "tracks/G/engines/fvs")); import pairs as PG
PB = PG.prepare(pd.read_csv(PME / "pairs/me_state_std/pairs_built.csv", dtype={"pair_id": str, "t1_id": str}))
H = PB[PB.half == "hold"].copy(); H["t1_id"] = H.t1_id.str.strip()
ids = np.sort(H.t1_id.unique()); rng = np.random.default_rng(20261107)
samp = set(rng.choice(ids, size=int(round(0.05 * len(ids))), replace=False))
T = pd.read_csv(Path.home() / "fia_data/ME_TREE.csv", usecols=["CN", "PLT_CN", "PREV_TRE_CN", "SUBP", "TREE", "SPCD", "DIA", "PREVDIA", "STATUSCD"],
                dtype={"CN": str, "PLT_CN": str, "PREV_TRE_CN": str}, low_memory=False)
for c in ("CN", "PLT_CN", "PREV_TRE_CN"): T[c] = T[c].str.strip()
TB = pd.read_csv(PME / "pairs/me_state_std/trees_built.csv", dtype={"pair_id": str, "tree_cn": str}); TB["tree_cn"] = TB.tree_cn.str.strip()
pid = set(H[H.t1_id.isin(samp)].pair_id); t1 = TB[TB.pair_id.isin(pid)]
A = T.set_index("CN").loc[t1.tree_cn]
t2 = T[T.PREV_TRE_CN.isin(set(t1.tree_cn))].drop_duplicates("PREV_TRE_CN", keep=False).set_index("PREV_TRE_CN")
dup = T[T.PREV_TRE_CN.isin(set(t1.tree_cn))].PREV_TRE_CN.duplicated().sum()
J = A.join(t2, rsuffix="_2", how="left")
J["linked"] = J.CN_2.notna() if "CN_2" in J else J.STATUSCD_2.notna()
S = J[J.STATUSCD_2 == 1]
ok = (S.SUBP_2 == S.SUBP) & (S.SPCD_2 == S.SPCD) & (S.TREE_2 == S.TREE) & ((S.PREVDIA_2 - S.DIA).abs() <= 0.05) & (S.DIA_2 >= S.DIA - 0.5)
res = dict(plots_sampled=len(samp), t1_trees=len(t1), linked=int(J.STATUSCD_2.notna().sum()), duplicate_prev_links=int(dup),
           status2=J.STATUSCD_2.value_counts(dropna=False).rename(lambda x: str(x)).to_dict(), survivors=len(S),
           survivors_all_checks=int(ok.sum()), share_all_checks=round(float(ok.mean()), 4),
           fail_subp=int((S.SUBP_2 != S.SUBP).sum()), fail_spcd=int((S.SPCD_2 != S.SPCD).sum()), fail_tree=int((S.TREE_2 != S.TREE).sum()),
           fail_prevdia=int(((S.PREVDIA_2 - S.DIA).abs() > 0.05).sum()), fail_dia=int((S.DIA_2 < S.DIA - 0.5).sum()),
           pass_98=bool(ok.mean() >= 0.98))
(R / "release/r0_tree_linkage.json").write_text(json.dumps(res, indent=1)); print(json.dumps(res, indent=1))
