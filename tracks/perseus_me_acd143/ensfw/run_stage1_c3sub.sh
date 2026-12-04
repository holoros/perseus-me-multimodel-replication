#!/bin/bash
source ~/perseus_me/run/env.sh; umask 077
E=~/perseus_me/tracks/acd143/ensfw; export PME_R=~/perseus_me/me_state/v26_W/rc_a3/ovl/me_state
cd $E; python -W ignore $E/tools/ens_stage1.py c3sub > $E/logs/stage1_c3sub.log 2>&1; echo "rc=$?" >> $E/logs/stage1_c3sub.log
