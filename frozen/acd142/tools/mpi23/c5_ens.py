#!/usr/bin/env python3
# lineage: source tools/mpi23/c5_ens.py, original md5 517f4c4a9642882e46623e2123f71d35
# path roots, site names and scheduler ids replaced by PME_* variables or placeholders by reproduce/lineage/rewrite_frozen.py; logic otherwise unchanged; see reproduce/lineage/frozen_rewrite.tsv
"""MPI v2.3 ensemble C5 (track K3, prereg section 3): per treated pair mean (or median) of the member model rates over the
ensemble members that have a track D C5 run, on treated pairs where all of them have a value; evaluated only when at least half
of the members have a C5 run. Writes ensemble pair rows (restricted) and a score_c5.py config; the scoring itself is
tools/v23_D/score_c5.py (same seed and generator, so the treated pair resample equals the members'). Usage: c5_ens.py OUTDIR"""
import json, sys
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE))
from ext23 import ENS, SENS  # noqa: E402

R = Path((__import__("os").environ.get("PME_HOME", __import__("os").path.expanduser("~/perseus_me")) + "/me_state")); OUT = Path(sys.argv[1]); RS = R / "mpi23/restricted/c5ens"
OUT.mkdir(parents=True, exist_ok=True); RS.mkdir(parents=True, exist_ok=True)
cfg = json.loads((R / "v23_D/work/c5_cfg.json").read_text())
RUN = {"osm": ("osm", "segmented"), "fvsd": ("fvs", "default"), "fvsa": ("fvs", "acd_default"), "acd": ("acd141", "acd_v141")}
runs = {(r["engine"], r["arm"]): r for r in cfg["runs"]}
rates = {}
for k, ea in RUN.items():
    r = runs[ea]; x = pd.read_csv(r["rows"], dtype={"pair_id": str}); x = x[x.arm == r.get("rows_arm", ea[1])]
    ok = x.ok.astype(str).str.lower().isin(["true", "1"]); x = x[ok]
    rates[k] = pd.DataFrame(dict(g=(x.fvs_surv / x.cycle).values, m=(x.fvs_mort / x.cycle).values), index=x.pair_id.values)
rows, meta = [], []
for name, mem, how in [(e, m, "mean") for e, m in ENS.items()] + [(s, ENS[b], h) for s, (b, h) in SENS.items() if h == "median"]:
    mk = [k for k in mem if k in RUN]; ev = len(mk) >= len(mem) / 2.0
    meta.append(dict(ensemble=name, members=",".join(mem), c5_members=",".join(mk), evaluated=ev, rule="at least half of members with a C5 run"))
    if not ev:
        continue
    idx = sorted(set.intersection(*[set(rates[k].index) for k in mk]))
    G = np.stack([rates[k].loc[idx, "g"].values for k in mk]); M = np.stack([rates[k].loc[idx, "m"].values for k in mk])
    f = (lambda X: X.mean(0)) if how == "mean" else (lambda X: np.median(X, 0))
    d = pd.DataFrame(dict(pair_id=idx, arm=name, ok=True, note="", fvs_surv=f(G), fvs_mort=f(M), cycle=1.0))
    p = RS / f"pair_rows_{name}.csv"; d.to_csv(p, index=False, float_format="%.12g")
    rows.append(dict(engine="ensemble", arm=name, rows=str(p), rows_arm=name, in_sample="members' labels"))
    meta[-1]["treated_pairs"] = len(idx)
c = dict(cfg); c["runs"] = rows; c["out"] = str(OUT)
(OUT / "c5ens_cfg.json").write_text(json.dumps(c, indent=1)); pd.DataFrame(meta).to_csv(OUT / "c5ens_members.csv", index=False)
print(pd.DataFrame(meta).to_string())
