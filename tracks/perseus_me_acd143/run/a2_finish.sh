#!/bin/bash
# A2 resume chain (detached, nice 10, 3 workers). Safe to re-run: every stage skips when its output exists.
#   stage 1  P2 H1 chains (a2_h1.sh full)   -> me_state/acd143/restricted/a2/h1_full/acd143__acd143_A0__chain.parquet
#   stage 2  P3 Bakuzis projection (a2_bk.sh full) -> me_state/acd143/release/a2/bk_full/traj__acd143__acd_v143_A0.csv
#   stage 3  P3 score: frozen score_v2.R + mpi2.bakuzis() points, with the registered acd141 csi14 trajectory as an in-run gate (must give 57.6)
# usage: nohup setsid ~/perseus_me/tracks/acd143/run/a2_finish.sh > ~/perseus_me/me_state/acd143/logs/a2_finish.log 2>&1 < /dev/null &
source ~/perseus_me/run/env.sh
P=~/perseus_me; T=$P/tracks/acd143; R=$P/me_state/acd143; RA=$R/release/a2; RS=$R/restricted/a2; L=$R/logs
log() { echo "$(date -Is) $*"; }
busy() { pgrep -f "acd143_h1.py|acd143_project.py" > /dev/null; }
if [ ! -f $RS/h1_full/acd143__acd143_A0_meta.json ]; then
  while busy; do sleep 120; done      # a running stage of this chain (started by hand) is awaited first
  [ -f $RS/h1_full/acd143__acd143_A0_meta.json ] || { log "stage 1 start"; rm -rf $RS/h1_full; W=3 CHUNK=10 $T/run/a2_h1.sh full > $L/a2_h1_full.log 2>&1; }
fi
log "stage 1 done: $(tail -1 $L/a2_h1_full.log | cut -c1-300)"
python - <<'PY'
import json; from pathlib import Path
m = json.load(open(Path.home()/"perseus_me/me_state/acd143/restricted/a2/h1_full/acd143__acd143_A0_meta.json"))
k = ("chains", "chains_ok", "chains_failed", "chains_no_t1_trees", "input_coverage", "csi_counts", "wall_s", "failure_notes")
Path.home().joinpath("perseus_me/me_state/acd143/release/a2/h1_run_summary.json").write_text(json.dumps({x: m.get(x) for x in k}, indent=1))
PY
# stage 1b: P2 C3 on the frozen T4 draw streams (gate on acd141 csi14 reproduced exactly, see AMENDMENT A2), plus row shuffle seed 7
CH=$RS/h1_full/acd143__acd143_A0__chain.parquet
[ -f $RA/a2_p2_c3_acd143.json ] || python $T/tools/a2_p2_c3.py $CH $RA/a2_p2_c3_acd143.json > $L/a2_p2_c3.log 2>&1
[ -f $RA/a2_p2_c3_acd143_shuf7.json ] || python $T/tools/a2_p2_c3.py $CH $RA/a2_p2_c3_acd143_shuf7.json --shuffle-seed 7 > $L/a2_p2_c3_shuf7.log 2>&1
log "stage 1b done: $(tail -1 $L/a2_p2_c3.log | cut -c1-300)"
if [ ! -f $RA/bk_full/traj__acd143__acd_v143_A0.csv ]; then
  while busy; do sleep 120; done
  [ -f $RA/bk_full/traj__acd143__acd_v143_A0.csv ] || { log "stage 2 start"; rm -rf $RA/bk_full $RS/bk_full; W=3 CHUNK=4 $T/run/a2_bk.sh full > $L/a2_bk_full.log 2>&1; }
fi
log "stage 2 done: $(tail -1 $L/a2_bk_full.log | cut -c1-300)"
Wd=$R/work/a2_p3_in; Od=$R/work/a2_p3_out; rm -rf $Wd $Od; mkdir -p $Wd $Od
B=$P/me_state/bakuzis/work
cp $B/fia_percentiles.csv $B/traj__acd141__acd_v141_csi14.csv $RA/bk_full/traj__acd143__acd_v143_A0.csv $Wd/
cmp $RA/bk_full/fia_percentiles.csv $B/fia_percentiles.csv && echo "fia_percentiles identical to registered"
Rscript $P/tracks/acd142/tools/bakuzis/score_v2.R $Wd $Od > $L/a2_p3_score.log 2>&1; log "score_v2 rc $?"
cp $Od/bakuzis_scores.csv $RA/a2_bakuzis_scores.csv
python $T/tools/a2_p3_points.py $RA/a2_bakuzis_scores.csv > $RA/a2_p3_points.txt 2>&1
log "stage 3 done"; cat $RA/a2_p3_points.txt
