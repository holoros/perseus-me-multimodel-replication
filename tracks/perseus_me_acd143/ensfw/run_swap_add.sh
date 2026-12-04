#!/bin/bash
source ~/perseus_me/run/env.sh
E=~/perseus_me/tracks/acd143/ensfw; cd $E/imf2tools
export IMF_SWAP=a143add IMF_OUT=$E/out/swap_a143add; mkdir -p $IMF_OUT; chmod 700 $IMF_OUT
python imf2_run.py main > $E/logs/swap_a143add_main.log 2>&1
python imf2_run.py shuf7 --shuffle 7 > $E/logs/swap_a143add_shuf7.log 2>&1
echo done > $E/logs/swap_add_done.txt
