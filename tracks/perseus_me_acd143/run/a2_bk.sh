#!/bin/bash
# A2 P3 Bakuzis projection for acd143 arm A0. usage: a2_bk.sh OUTTAG [extra args]  (workers W, default 3; nice 10)
source ~/perseus_me/run/env.sh; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
P=~/perseus_me; T=$P/tracks/acd143; R=$P/me_state/acd143; A=$P/me_state/acd142; RR=$A/restricted
export TMPDIR=$R/work/tmp; mkdir -p $TMPDIR; tag=$1; shift
cd $P/tracks/G
nice -n 10 python $T/tools/acd143_project.py --engine acd143 --csi map --csi-map $RR/csimap_bakuzis_sicond.csv --esi-map $RR/csimap_bakuzis_esi.csv \
  --eco-map $A/sdimax/me_pltcn_eco.csv --sdib-map $A/sdimax/me_sdib_base.csv --csi-label acd_v143_A0 \
  --inv $P/me_state/inventory --aoi $P/me_state/aoi/aoi.json --host profiles/firebreather/host.yaml \
  --out $R/release/a2/bk_$tag --restricted $R/restricted/a2/bk_$tag --workers ${W:-3} --chunk ${CHUNK:-4} "$@"
