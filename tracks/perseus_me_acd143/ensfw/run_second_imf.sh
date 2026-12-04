#!/bin/bash
source ~/perseus_me/run/env.sh
E=~/perseus_me/tracks/acd143/ensfw; cd $E/imf2tools
export IMF_SWAP=a143 IMF_OUT=$E/out/swap_a143
python imf2_second.py main > $E/logs/second_swap_a143.log 2>&1; echo rc=$? >> $E/logs/second_swap_a143.log
