#!/bin/bash
# lineage: source tools/acd142/run_task_a1.sh, original md5 961671e88f84d8098e5d1326a8fac5a5
# path roots, site names and scheduler ids replaced by PME_* variables or placeholders by reproduce/lineage/rewrite_frozen.py; logic otherwise unchanged; see reproduce/lineage/frozen_rewrite.tsv
# A1 regional R1 task driver: copy of ~/jobs/v142p50/scripts/run_task_p50.sh (PREREG50 g2 = 14.1 frozen environment),
# generalized to the A1 sets (SRC_TST=UNKNOWN for every set, as PREREG19/50 used for every set they ran), frames from
# me_state/acd142/restricted/regional, SITE_FILE by arm (esi8 = frame file; esi9na = site9 file, same column name).
# Usage: bash run_task_a1.sh <arm> <set> <keep file> <name>. Refuses to overwrite. No coordinates.
set -euo pipefail
ARM=$1; SET=$2; KF=$3; NAME=$4
HOME=${PME_JOBS_DIR:?set PME_JOBS_DIR, see config/paths.example.yaml}/v142p50/home; RG=${PME_HOME:?set PME_HOME, see config/paths.example.yaml}/me_state/acd142/restricted/regional; FR=$RG/frames
export PAIRS_FILE=$FR/bench_gyr_${SET}_pairs.csv INIT_FILE=$FR/bench_gyr_${SET}_tree_init.csv T2_FILE=$FR/bench_gyr_${SET}_tree_t2.csv
case "$ARM" in esi8|r4a_e1|r2a_q1|r2a_off|r2b) export SITE_FILE=$FR/bench_gyr_${SET}_site_esi.csv ;; esi9na) export SITE_FILE=$RG/site9/bench_gyr_${SET}_site_esi9na.csv ;; *) exit 2 ;; esac
export STAND_KEEP_FILE=$RG/$KF; unset CHUNK_FROM CHUNK_TO || true
mkdir -p $RG/out/$ARM/$SET; export CONFIG_TAG=$RG/out/$ARM/$SET/${NAME}_SERVERONLY
[ ! -e "${CONFIG_TAG}_results.csv" ] || { echo "REFUSE ${CONFIG_TAG}_results.csv exists"; exit 3; }
chk() { local m; m=$(md5sum "$1" | cut -d' ' -f1); [ "$m" = "$2" ] || { echo "FATAL md5 $1 $m != $2"; exit 4; }; }
export OMP_NUM_THREADS=1 R_DATATABLE_NUM_THREADS=1 R_LIBS_USER=${PME_R_LIBS_USER:?set PME_R_LIBS_USER, see config/paths.example.yaml}
export USE_HIER_ING=FALSE USE_HIER_MORT=FALSE HIER_POSTDIR=$HOME/v13_kickoff SPLIT=TRUE
export BREAK=0.62 BG=0.020 BS=0.80 IRC=0.58 IRK=8 SDMAX=1.0
export USE_BRMS=TRUE USE_ANCHOR=TRUE NB_BREAK=0.70 QC_BREAK=0.62 NB_AFAC=0.579 QC_AFAC=0.111
export B0NEW=-1.88365516930746 B1NEW=0.497878016309701 B2NEW=-0.0293425859449079
export ONSET=0.55 IMULT=2.5 LEV3=1 LEV3_LO=0.35 LEV3_HI=0.45 LEV3_QMIN=18 V132=0 INDOMAIN=1
chk $HOME/magplot/verify/p4e/model_b0b1b2.r 04a0b71da081ae98d1473391c9976896
chk $HOME/AcadianGY_13.1.r 5894df6013c701d09e7ba67ba6c2f090
export ACD_V14_BASE=$HOME/magplot/verify/p4e/model_b0b1b2.r LINKED=1 LINKED_SPRE=1 LINKED_COEF=$HOME/magplot/verify/p23/v14_coef_bundle_2026-09-08.rds
chk $LINKED_COEF 4740de88af8231677d828dec8e5b753c
export MODEL_FILE=$HOME/v14_0_4_20260917/AcadianGY_14.0.4.r; chk $MODEL_FILE 61f95d99f896e8e513930d6e33a7391a
export DBA_V1404=1 LINKED_MODE=L2 SMALLTREE=0
export V141=1 V141_FILE=$HOME/v14_1_20260923/AcadianGY_14.1.r V141_COEF=$HOME/magplot/verify/gydbreg20260916/v141_20260923/work/v141_option3_offline_coefs_r5_2026-09-23.rds
export V141_RELCAP=2.9848 V141_DLO=12.7 V141_DHI=15.0 V141_REPORT_DIR=$RG/out/counters_${ARM}_${SET}
chk $V141_FILE 0bf27dde81240e6bdf59c9a90f0051bd; chk $V141_COEF c8f02f5841e98b93cb532b6fa9b1fc51
export LSDG_V141=1 THIN_V141=1 SRC_TST=UNKNOWN
unset HTFIX_B ING_MIN_FROM_SCORE P50_ONESTEP P50_TRACE || true
[ "$ARM" = r4a_e1 ] && export ING_MIN_FROM_SCORE=1   # R4a: PREREG50 arm E1
RUNNER=$HOME/runner_p50_fb.R; chk $RUNNER 7bd249b2e63ffc056600a62cc2345456
unset ACD_Q_SURV ACD_Q_OVERRIDE ACD_Q_COEF ACD_Q_MODEL ACD_Q_SGMAP || true
case "$ARM" in r2a_q1|r2a_off|r2b)   # R2a (PREREG_R2R5, A2): runner copy with a Q1 switch after the v141 overlay; r2a_off = switch off, reproduction smoke
  T=${PME_HOME:?set PME_HOME, see config/paths.example.yaml}/tracks/acd142/tools/acd142; RUNNER=$T/runner_p50_r2a.R; chk $RUNNER 3d5ecb09acca6c75234c57b89efbb744 ;;
esac
if [ "$ARM" = r2b ]; then   # A2.2: each block uses only the LOJO fit that excluded it; NB uses the fit on ME, NS, QC
  case "$SET" in nspool_c) LO=NS ;; qc_c) LO=QC ;; nb_c) LO=none ;; *) LO=ME ;; esac
  export ACD_Q_SURV=1 ACD_Q_OVERRIDE=$T/r2a_q1_override.R ACD_Q_MODEL=M3 ACD_Q_COEF=${PME_HOME:?set PME_HOME, see config/paths.example.yaml}/me_state/acd142/restricted/r2b/r2b_coef_no${LO}.csv ACD_Q_SGMAP=${PME_HOME:?set PME_HOME, see config/paths.example.yaml}/me_state/v25_Q/work/sg_map.csv
  chk $ACD_Q_OVERRIDE 25a5dadc1eb3bb5e891241a204ccea91; [ -s "$ACD_Q_COEF" ] || { echo "FATAL no $ACD_Q_COEF"; exit 4; }
fi
if [ "$ARM" = r2a_q1 ]; then
  export ACD_Q_SURV=1 ACD_Q_OVERRIDE=$T/r2a_q1_override.R ACD_Q_MODEL=M3 ACD_Q_COEF=${PME_HOME:?set PME_HOME, see config/paths.example.yaml}/me_state/v25_Q/restricted/q1_coef.csv ACD_Q_SGMAP=${PME_HOME:?set PME_HOME, see config/paths.example.yaml}/me_state/v25_Q/work/sg_map.csv
  chk $ACD_Q_OVERRIDE 25a5dadc1eb3bb5e891241a204ccea91
fi
export TREE_OUT=$CONFIG_TAG P50_TRACE=${CONFIG_TAG}_ingmin_trace.csv
cd $HOME/magplot/verify
Rscript $RUNNER > ${CONFIG_TAG}.log 2>&1
