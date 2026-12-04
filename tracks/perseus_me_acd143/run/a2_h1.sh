#!/bin/bash
# A2 P2 H1 hindcast chains for acd143 arm A0. usage: a2_h1.sh OUTTAG [extra args]  (workers W default 3; nice 10)
source ~/perseus_me/run/env.sh; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
P=~/perseus_me; T=$P/tracks/acd143; R=$P/me_state/acd143; A=$P/me_state/acd142
export TMPDIR=$R/work/tmp; mkdir -p $TMPDIR; tag=$1; shift
cd $P/tracks/G
nice -n 10 python $T/tools/acd143_h1.py --restricted $P/me_state/hindcast_all/restricted --cfg $T/run/h1_cfg.yaml --engine acd143 --csi sicond \
  --esi-map $A/restricted/esi_by_pltcn.csv --eco-map $A/sdimax/me_pltcn_eco.csv --sdib-map $A/sdimax/me_sdib_base.csv \
  --out $R/restricted/a2/h1_$tag --workers ${W:-3} --chunk ${CHUNK:-10} "$@"
