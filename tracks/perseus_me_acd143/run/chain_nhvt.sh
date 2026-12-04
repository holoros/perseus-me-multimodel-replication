#!/bin/bash
# NH/VT acd143 chain: one worker pool of 3, nice 10, sequential over state x set x arm. Writes only me_state/acd143_nhvt.
source ~/perseus_me/run/env.sh; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
T=~/perseus_me/tracks/acd143; R=~/perseus_me/me_state/acd143_nhvt; I=$R/inputs; export TMPDIR=$R/work/tmp
export ACD_SDIB_MAP=$I/nhvt_sdib_base.csv
run1() { st=$1; set_=$2; arm=$3; nm=$4; shift 4
  out=$R/restricted/runs/${arm}_${st}_${set_}
  [ -f $out/run_meta.json ] && { echo "skip $out"; return; }
  nice -n 10 python $T/tools/run_r143_state.py --state $st --engine acd143 --workers 3 --set $set_ --half all --esi-map $I/nhvt_esi.csv --eco-map $I/nhvt_pltcn_eco.csv --arm-name $nm --out $out "$@" > $R/logs/${arm}_${st}_${set_}.log 2>&1
  echo "$(date -Is) $arm $st $set_ rc $?"; }
arms() { # arm name mort cut dg dht lref
  export ACD143_MORT=$3 ACD143_CUT=$3 ACD143_DG=$4 ACD143_DHT=$4 ACD143_LREF=$5
  for st in NH VT; do
    if [ "$set_filter" != "treated" ]; then run1 $st c2hold $1 $2; fi
    run1 $st treated $1 $2 --managed; done; }
case "$1" in
  smoke) export ACD143_MORT=1 ACD143_CUT=1 ACD143_DG=1 ACD143_DHT=1 ACD143_LREF=0
    for st in NH VT; do for s in c2hold treated; do m=""; [ $s = treated ] && m=--managed
      nice -n 10 python $T/tools/run_r143_state.py --state $st --engine acd143 --workers 2 --set $s --half all --head 20 --esi-map $I/nhvt_esi.csv --eco-map $I/nhvt_pltcn_eco.csv --arm-name acd_v143_smoke $m --out $R/restricted/runs/smoke_${st}_$s > $R/logs/smoke_${st}_$s.log 2>&1; echo "smoke $st $s rc $?"; done; done ;;
  full) arms A0 acd_v143 1 1 0; arms S1 acd_v143_S1 1 0 0; arms S2 acd_v143_S2 0 1 0; arms S3 acd_v143_S3 1 1 1.6094379 ;;
esac
