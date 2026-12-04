#!/bin/bash
source ~/perseus_me/run/env.sh
E=~/perseus_me/tracks/acd143/ensfw
export IMF_OUT=$E/out/gate
cd $E/imf2tools
python imf2_run.py main > $E/logs/gate_imf_main.log 2>&1
python imf2_run.py shuf7 --shuffle 7 > $E/logs/gate_imf_shuf7.log 2>&1
echo done >> $E/logs/gate_imf_main.log
