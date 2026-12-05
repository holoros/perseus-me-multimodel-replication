#!/bin/bash
# lineage: source tools/hindcast_all/h1_all.sbatch, original md5 4b7ce0a4bef8d479d2c248eb6dc444e0
# path roots, site names and scheduler ids replaced by PME_* variables or placeholders by reproduce/lineage/rewrite_frozen.py; logic otherwise unchanged; see reproduce/lineage/frozen_rewrite.tsv
# submit with sbatch --account="$PME_SBATCH_ACCOUNT" (the account line is a placeholder); logs go to ./logs/
#SBATCH --account=<account>
#SBATCH --job-name=tA_h1
#SBATCH --partition=cpu
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=32
#SBATCH --mem=96G
#SBATCH --time=04:00:00
#SBATCH --output=logs/%x_%j.log
# PERSEUS-ME hindcast all engines, track A (docs/PERSEUS_ME_HINDCAST_ALL_ADDENDUM.md). STAGE=build: chain build (unchanged
# T3 builder), CEM lists and a smoke run (MAXC chains per tree list arm). STAGE=engines: FVS default rerun, OSM continuous,
# acd141 csi14 and sicond. STAGE=cem: CEM run and extraction. STAGE=aggregate: aggregation and acceptance.
set -uo pipefail
umask 077
REPO=${PME_CLUSTER_ROOT:?set PME_CLUSTER_ROOT, see config/paths.example.yaml}/tA_hindcast
H=${PME_A3_ME_STATE:?set PME_A3_ME_STATE, see config/paths.example.yaml}/hindcast_all
CFG=config/hindcast/perseus_me_hindcast_all.yaml
FIA=${PME_FIA_ROOT:?set PME_FIA_ROOT, see config/paths.example.yaml}
NC=${SLURM_CPUS_PER_TASK:-8}
cd $REPO
echo "start $(date -Iseconds) stage=$STAGE $(git rev-parse HEAD) dirty=$(git status --short | wc -l)"
mkdir -p $H/restricted $H/release $H/logs && chmod 700 $H/restricted
export TMPDIR=$H/restricted/tmp_$SLURM_JOB_ID; mkdir -p $TMPDIR
py() { source ${PME_VENV:?set PME_VENV, see config/paths.example.yaml}/bin/activate; }
type module > /dev/null 2>&1 || source /etc/profile.d/lmod.sh
rchk() { command -v Rscript > /dev/null || { echo "Rscript not on PATH after module load"; exit 1; }; echo "Rscript $(command -v Rscript)"; }
case $STAGE in
build)
  module purge; module load gcc/12.3.0 R/4.5.2; rchk; py     # venv after the modules: a second activate restores the old PATH
  python3 tools/hindcast/build_chains.py --fia-root $FIA --cfg $CFG --restricted $H/restricted --counts $H/release/chain_counts.json \
    > $H/logs/build_$SLURM_JOB_ID.txt 2>&1 || { echo build failed; exit 1; }
  tail -1 $H/logs/build_$SLURM_JOB_ID.txt
  python3 tools/hindcast_all/cem_lists.py --restricted $H/restricted --fia-root $FIA --counts $H/release/cem_lists_counts.json
  for x in "osm csi14" "acd141 csi14" "acd141 sicond"; do set -- $x
    python3 tools/hindcast_all/run_treelist_h1.py --restricted $H/restricted --cfg $CFG --engine $1 --csi $2 --out $H/restricted/smoke \
      --workers 4 --chunk 4 --max-chains ${MAXC:-8}
  done ;;
engines)
  module purge; module load gcc/12.3.0 R/4.5.2; rchk; py
  python3 engines/fvs/run_hindcast.py --restricted $H/restricted --cfg $CFG --arms default --out $H/restricted/values --workers $NC \
    || echo "fvs failed"
  for x in "osm csi14" "acd141 csi14" "acd141 sicond"; do set -- $x
    python3 tools/hindcast_all/run_treelist_h1.py --restricted $H/restricted --cfg $CFG --engine $1 --csi $2 --out $H/restricted/values \
      --workers $NC || echo "$1 $2 failed"
  done ;;
cem)
  module purge; module load gcc/12.3.0 R/4.4.0 proj/9.2.1 gdal/3.7.3 geos/3.12.0; rchk
  export R_LIBS=${HOME}/R/cardinal_libs/4.4.0:${HOME}/R/cardinal_libs:${HOME}/R/x86_64-pc-linux-gnu-library/4.4; unset R_LIBS_USER
  export REPO RUN=$H/restricted/cem_run_$SLURM_JOB_ID CYCLES=6 CEM_SUBJECT_PLOTS=$H/restricted/cem_subject_plots.csv \
    CEM_EXCLUDE_PAIRS=$H/restricted/cem_exclude_pairs.csv CEM_RNG_SEED=20261029 FIA_DATA_DIR=$FIA CPUS=$NC \
    ENGINE_CONFIG=${PME_CEM_CONFIG:?set PME_CEM_CONFIG, see config/paths.example.yaml} ENGINE_DATA=${PME_CEM_DATA:?set PME_CEM_DATA, see config/paths.example.yaml}
  bash tools/hindcast_all/cem_h1.sh
  grep -E "Donor exclusion|Hindcast subject filter|Baseline mode|include_remeasured|Untreated-donor|Wrote" $RUN/run.log
  A=$(ls -d $RUN/output/ME_*_h1_hindcast)/per_plot_projections.rds
  mkdir -p $H/restricted/values
  Rscript tools/hindcast_all/cem_extract.R $A $H/restricted/values/cem__engine_seeded_v2.csv ;;
aggregate)
  py
  python3 tools/hindcast_all/aggregate_all.py --restricted $H/restricted --cfg $CFG --values $H/restricted/values --release $H/release ;;
esac
rc=$?
rm -rf $TMPDIR; chmod -R go-rwx $H/restricted
echo "end rc=$rc $(date -Iseconds)"
