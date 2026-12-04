# acd143 pair run helper. usage: arm_run <set> <arm> <outdir_name> [extra args]; switches via env
source ~/perseus_me/run/env.sh; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
T=~/perseus_me/tracks/acd143; R=~/perseus_me/me_state/acd143; A=~/perseus_me/me_state/acd142; RR=$A/restricted; S=$A/sdimax
export TMPDIR=$R/work/tmp
arm_run() { set_=$1; arm=$2; out=$3; shift 3
  export ACD_SDIB_MAP=$S/me_sdib_base.csv
  nice -n 10 python $T/tools/run_r143.py --engine acd143 --workers ${W:-3} --set $set_ --csi-map $RR/csimap_${set_}_sicond.csv --esi-map $RR/csimap_${set_}_esi.csv --eco-map $S/me_pltcn_eco.csv --arm-name $arm --out $R/restricted/runs/$out "$@"; }
