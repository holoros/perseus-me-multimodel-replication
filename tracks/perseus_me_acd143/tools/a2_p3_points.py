#!/usr/bin/env python3
"""A2 P3: realism share per mode from a bakuzis_scores.csv through the frozen mpi2.bakuzis(); usage: a2_p3_points.py scores.csv [engine arm]"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path.home() / "perseus_me/tracks/acd142/tools/mpi2")); sys.path.insert(0, str(Path.home() / "perseus_me/tracks/acd142/tools/composite"))
sys.path.insert(0, str(Path.home() / "perseus_me/tracks/acd142/tools/score"))
import mpi2 as M2
b = M2.bakuzis(sys.argv[1])
for k, v in sorted(b.items()):
    if len(sys.argv) < 4 or (k[0], k[1]) == (sys.argv[2], sys.argv[3]):
        print(k, {x: (round(y, 6) if isinstance(y, float) else y) for x, y in v.items()}, "points", round(100 * v["realism"], 4))
