#!/usr/bin/env python3
"""A2 gate: reproduce the acd141 reference row (MPI_registered 43.68, MPI_c5_net 28.68) from the stored mpi23 draws by calling the
frozen v2.3 machinery (assemble23.load/views/c5_sensitivity, mpi2.score_all2) unchanged. Nothing in the frozen files is edited."""
import sys, json
from pathlib import Path
sys.path.insert(0, str(Path.home() / "perseus_me/tracks/acd142/tools/mpi23"))
import assemble23 as A23
A = A23.load("a", A23.W); V = A23.views(A); C5 = A23.c5_sensitivity(A, V)
out = {}
for name, (H, D, o) in V.items():
    h = H[(H.engine == "acd141") & (H.arm == "acd_v141")].iloc[0]
    out[name] = {k: float(h[k]) for k in ("P1", "P2", "P3", "P4", "P5", "MPI", "MPI_lo95", "MPI_hi95")}
c = C5[(C5.engine == "acd141") & (C5.arm == "acd_v141")]
out["c5"] = c.to_dict("records")
print(json.dumps(out, indent=1, default=float))
