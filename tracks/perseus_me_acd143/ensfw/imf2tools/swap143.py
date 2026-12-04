"""Swap the 14.1 candidate (key 'acd', C5RUN acd141/acd_v141) of the IMF2 frames for FVS-ACD 14.3 arm A0 (acd143 / acd_v143).
IMF_SWAP=a143    : replace the acd columns by 14.3 values (same key 'acd', so every lane that selected acd now sees 14.3)
IMF_SWAP=a143add : keep acd and add key a143 as an eleventh candidate (sensitivity)
Pair values are built with the same frozen function (gate_pairs.pair_table) as the registered rows: gross growth fvs_gg,
registered mortality fvs_mort_r, net fvs_net. Aggregates only are printed."""
import json, os, sys
from pathlib import Path
import numpy as np, pandas as pd
import imf2_lib as L
GP = L.GP; ME = L.R
A0C2 = ME / "acd143/restricted/runs/A0_c2hold/pair_rows.csv"; A0C5 = ME / "acd143/restricted/runs/A0_treated/pair_rows.csv"; ARM = "acd_v143"


def c2_vals(ids):
    PB = pd.read_csv(L.OV.parent / "pairs/me_state_std/pairs_built.csv", dtype={"pair_id": str})
    x = pd.read_csv(A0C2, dtype={"pair_id": str}); x = x[x.arm == ARM]
    T, _ = GP.pair_table(x, PB)
    T = T.assign(k=L.strip(T.pair_id)).drop_duplicates("k").set_index("k")
    return T[["fvs_gg", "fvs_mort_r", "fvs_net"]].reindex(ids).values.astype(float)


def c5_vals(ids):
    cfg = json.loads((L.K7W / "cfg_k7_a.json").read_text())
    P = pd.read_csv(cfg["treated_pairs"], dtype={"pair_id": str, "t1_id": str}).sort_values("pair_id").reset_index(drop=True)
    x = pd.read_csv(A0C5, dtype={"pair_id": str}); x = x[x.arm == ARM]
    T, _ = GP.pair_table(x, P[["pair_id", "B1_Mgha", "obs_gg", "obs_mort", "obs_net", "obs_surv"]])
    T = T.assign(k=L.strip(T.pair_id)).drop_duplicates("k").set_index("k")
    return T[["fvs_gg", "fvs_mort_r", "fvs_net"]].reindex(ids).values.astype(float)


def apply(C2, C5):
    mode = os.environ["IMF_SWAP"]; key = "acd" if mode == "a143" else "a143"
    v2 = c2_vals(C2.pair_id.values); v5 = c5_vals(C5.pair_id.values)
    for i, q in enumerate(L.Q):
        C2[f"{key}_{q}"] = v2[:, i]; C5[f"{key}_{q}"] = v5[:, i]
    if key == "a143" and "a143" not in L.ENGS:
        L.ENGS.append("a143")
    print(f"swap143 mode {mode}: C2 pairs with a 14.3 value {int(np.isfinite(v2[:,2]).sum())} of {len(C2)}; C5 {int(np.isfinite(v5[:,2]).sum())} of {len(C5)}", flush=True)
    return C2, C5
