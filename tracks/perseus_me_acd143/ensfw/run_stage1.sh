#!/bin/bash
source ~/perseus_me/run/env.sh; umask 077
E=~/perseus_me/tracks/acd143/ensfw; RE=~/perseus_me/me_state/acd143/work/ensfw; export PME_R=~/perseus_me/me_state/v26_W/rc_a3/ovl/me_state
for t in a s; do ( cd $E; python -W ignore $E/tools/ens_stage1.py $t > $E/logs/stage1_$t.log 2>&1; echo "rc=$?" >> $E/logs/stage1_$t.log ) & done
wait
