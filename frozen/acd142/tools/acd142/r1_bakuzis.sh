#!/bin/bash
# lineage: source tools/acd142/r1_bakuzis.sh, original md5 b6ee23d51942aa19783d9e9b3a5f025f
# path roots, site names and scheduler ids replaced by PME_* variables or placeholders by reproduce/lineage/rewrite_frozen.py; logic otherwise unchanged; see reproduce/lineage/frozen_rewrite.tsv
# R1 M4: step-aware checker v2 (score_v2.R, unchanged) on acd141 csi14 and sicond (registered trajectories, read only) and esi (new)
source ~/perseus_me/run/env.sh >/dev/null 2>&1
set -e; B=~/perseus_me/me_state/bakuzis/work; R=~/perseus_me/me_state/acd142; W=$R/work/bk_score_in; O=$R/work/bk_score_out
rm -rf $W $O; mkdir -p $W $O
cp $B/fia_percentiles.csv $B/traj__acd141__acd_v141_csi14.csv $B/traj__acd141__acd_v141_sicond.csv $W/
cp $R/work/bakuzis/traj__acd141__acd_v141_esi.csv $W/
cmp $R/work/bakuzis/fia_percentiles.csv $B/fia_percentiles.csv && echo "fia_percentiles identical to registered"
Rscript ~/perseus_me/tracks/acd142/tools/bakuzis/score_v2.R $W $O > $R/logs/bk_score.log 2>&1
python - <<'PY'
import pandas as pd
s = pd.read_csv((__import__("os").environ.get("PME_HOME", __import__("os").path.expanduser("~/perseus_me")) + "/me_state/acd142/work/bk_score_out/bakuzis_scores.csv"))
s = s[s.relation.str.match(r"R1b_|R7b_")][["arm", "relation", "groups_evaluated", "groups_not_evaluated", "groups_flagged"]]
s.to_csv((__import__("os").environ.get("PME_HOME", __import__("os").path.expanduser("~/perseus_me")) + "/me_state/acd142/release/r1_bakuzis_site_ordering.csv"), index=False); print(s.to_string())
reg = pd.read_csv((__import__("os").environ.get("PME_HOME", __import__("os").path.expanduser("~/perseus_me")) + "/me_state/bakuzis/release/bakuzis_scores.csv"))
reg = reg[(reg.engine == "acd141") & reg.relation.str.match(r"R1b_|R7b_")][["arm", "relation", "groups_flagged"]]
m = s.merge(reg, on=["arm", "relation"], suffixes=("", "_registered")); print("registered arms reproduced:", bool((m.groups_flagged == m.groups_flagged_registered).all()), len(m))
PY
