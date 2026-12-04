#!/bin/bash
source ~/perseus_me/run/env.sh
E=~/perseus_me/tracks/acd143/ensfw
cd $E/imf2tools
for mode in a143 a143add; do
  export IMF_SWAP=$mode IMF_OUT=$E/out/swap_$mode; mkdir -p $IMF_OUT; chmod 700 $IMF_OUT
  python imf2_run.py main > $E/logs/swap_${mode}_main.log 2>&1
  python imf2_run.py shuf7 --shuffle 7 > $E/logs/swap_${mode}_shuf7.log 2>&1
done
echo done > $E/logs/swap_done.txt
