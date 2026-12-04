#!/bin/bash
# A3: waits for P3 (release/a2/a2_bakuzis_scores.csv and a2_p3_points.txt from tracks/acd143/run/a2_finish.sh), then runs the shim row mode for tag a and tag s
# (row shuffle of the stage 1 inputs already done, D23; the P4 and P3 shuffles of a2_assemble.py apply to tag s) and the gate. Safe to re-run.
# usage: nohup setsid ~/perseus_me/tracks/acd143/tools/a2_asm/a2_finish_rows.sh > ~/perseus_me/me_state/acd143/logs/a3_finish_rows.log 2>&1 < /dev/null &
source ~/perseus_me/run/env.sh
R=~/perseus_me/me_state/acd143; RA=$R/release/a2; H=~/perseus_me/tracks/acd143/tools/a2_asm; SC=$R/release/a3/acd143_c1/scenarios
until [ -s $RA/a2_bakuzis_scores.csv ] && [ -s $RA/a2_p3_points.txt ]; do sleep 120; done
sleep 30; echo "$(date -Is) P3 present"; cat $RA/a2_p3_points.txt | head -5
cd $H
python a2_assemble.py gate > $R/logs/a3_gate_final.log 2>&1; tail -1 $R/logs/a3_gate_final.log
python a2_assemble.py row --tag a --bk $RA/a2_bakuzis_scores.csv --scen $SC --out $RA > $R/logs/a3_row_a.log 2>&1; echo "row a rc $?"
python a2_assemble.py row --tag s --shuffle-seed 7 --bk $RA/a2_bakuzis_scores.csv --scen $SC --out $RA > $R/logs/a3_row_s.log 2>&1; echo "row s rc $?"
echo "$(date -Is) rows done"
