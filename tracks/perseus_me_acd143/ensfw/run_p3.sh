#!/bin/bash
source ~/perseus_me/run/env.sh
E=~/perseus_me/tracks/acd143/ensfw; RE=~/perseus_me/me_state/acd143/work/ensfw
t=$1; seed=$2
rm -rf $RE/p3/bk_$t
cd $E && python -W ignore tools/ens_p3.py $RE/p3/src $RE/p3/bk_$t $seed > $E/logs/p3_$t.log 2>&1; echo "p3 $t rc=$?" >> $E/logs/p3_$t.log
cd ~/perseus_me/me_state/v26_W/rc_a3/code/repo && Rscript tools/bakuzis/score_v2.R $RE/p3/bk_$t $RE/p3/bk_$t/release > $E/logs/p3_score_$t.log 2>&1; echo "score_v2 $t rc=$?" >> $E/logs/p3_score_$t.log
