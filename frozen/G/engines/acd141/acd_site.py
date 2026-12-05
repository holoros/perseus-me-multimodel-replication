"""Plot level site and thinning history for AcadianGY 14.1, track C fix C1 (docs/PERSEUS_ME_FIXES_PLAN.md).

csi: FIA COND SICOND (ft, base age SIBASE) x 0.3048 where SIBASE is 50 and SICOND > 0, else 14 m (the benchmark value
without ESI). The 14.1 user guide (docs/user-guide.md 3.2) gives csi in m and no species normalization, so this is a unit
conversion of the recorded site species' index. tst0: INVYR minus the most recent TRTYR among TRTCD1..3 = 10 (cutting)
with TRTYR known (1..8999) and not after INVYR; NaN elsewhere (user guide 3.3: never guessed).
Keys: stand_id = PLT_CN + "_" + CONDID (the tree list frame's condition id).
"""
from pathlib import Path
import numpy as np
import pandas as pd

FT2M = 0.3048
CSI_FALLBACK = 14.0


def cond_table(fia_root, st):
    c = pd.read_csv(Path(fia_root).expanduser() / f"{st}_COND.csv", low_memory=False, dtype={"PLT_CN": str},
                    usecols=["PLT_CN", "CONDID", "COND_STATUS_CD", "CONDPROP_UNADJ", "INVYR", "SICOND", "SIBASE",
                             "TRTCD1", "TRTYR1", "TRTCD2", "TRTYR2", "TRTCD3", "TRTYR3"])
    c["PLT_CN"] = c.PLT_CN.str.strip()
    ok = (c.SICOND > 0) & (c.SIBASE == 50)
    c["csi"] = np.where(ok, c.SICOND * FT2M, CSI_FALLBACK)
    c["csi_src"] = np.where(ok, "sicond_x_0.3048", "fallback_14m")
    yrs = []
    for i in (1, 2, 3):
        y, cd = c[f"TRTYR{i}"], c[f"TRTCD{i}"]
        yrs.append(y.where((cd == 10) & (y > 0) & (y < 9000) & (y <= c.INVYR)))
    c["tst0"] = c.INVYR - pd.concat(yrs, axis=1).max(axis=1)
    c["stand_id"] = c.PLT_CN + "_" + c.CONDID.astype(int).astype(str)
    return c


def by_stand(c):
    return c.set_index("stand_id")[["csi", "csi_src", "tst0"]].to_dict("index")


def largest_forest(c):
    """t1 stand attributes of the pair builder: largest forested condition, ties to the lowest CONDID; keyed by int PLT_CN"""
    f = c[c.COND_STATUS_CD == 1].sort_values(["PLT_CN", "CONDPROP_UNADJ", "CONDID"], ascending=[True, False, True])
    f = f.drop_duplicates("PLT_CN")
    return {int(k): v for k, v in f.set_index("PLT_CN")[["csi", "csi_src", "tst0"]].to_dict("index").items()}
