"""R0.2 Bakuzis: project_r1.py --csi map with 14 m everywhere (20 plot smoke) vs registered acd_v141_csi14 plot values."""
import json
from pathlib import Path
import numpy as np, pandas as pd
P = Path.home() / "perseus_me/me_state"
a = pd.read_parquet(P / "acd142/restricted/bakuzis_smoke/plot_values__acd141__acd_v141_c14smoke.parquet")
b = pd.read_parquet(P / "bakuzis/restricted/plot_values__acd141__acd_v141_csi14.parquet")
key = [c for c in a.columns if c in ("PLT_CN", "offset", "k", "age") and c in b.columns]
num = [c for c in a.columns if c not in key and a[c].dtype.kind == "f" and c in b.columns]
m = a.merge(b[b.PLT_CN.isin(set(a.PLT_CN))], on=key, suffixes=("_n", "_r"))
res = dict(plots=int(a.PLT_CN.nunique()), rows_new=len(a), rows_matched=len(m), key=key, cols=num)
res["maxrel"] = {c: float(np.nanmax(np.abs(m[c + "_n"] - m[c + "_r"]) / np.maximum(np.abs(m[c + "_r"]), 1e-12))) for c in num}
res["pass"] = bool(len(m) == len(a) and all(v <= 1e-6 for v in res["maxrel"].values()))
(P / "acd142/release/r0_bk_smoke_check.json").write_text(json.dumps(res, indent=1)); print(json.dumps(res, indent=1))
