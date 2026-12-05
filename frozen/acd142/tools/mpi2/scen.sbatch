#!/bin/bash
# lineage: source tools/mpi2/scen.sbatch, original md5 1ac9af69ce3bfe56880cee8956cf0f62
# path roots, site names and scheduler ids replaced by PME_* variables or placeholders by reproduce/lineage/rewrite_frozen.py; logic otherwise unchanged; see reproduce/lineage/frozen_rewrite.tsv
# submit with sbatch --account="$PME_SBATCH_ACCOUNT" (the account line is a placeholder); logs go to ./logs/
#SBATCH --account=<account>
#SBATCH --job-name=tE_scen
#SBATCH --partition=cpu
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=48
#SBATCH --mem=160G
#SBATCH --time=02:30:00
#SBATCH --output=logs/tE_scen_%j.log
# MPI v2 (docs/PERSEUS_ME_MPI2_PLAN.md section 4): scenarios of the track B recalibrated arms with the T5 arguments.
# ENGINE=osm|acd141|fvs; STEP=frozen (no_harvest, conservation, intensive, biomass) | fiam (no_harvest plus bau_fia_matched at
# KR; TAG names the run: pilot, first, c1). Factors from $R/mortcal/release/calibration_factors.csv. Plot values: mode 700.
set -uo pipefail
R=${PME_A3_ME_STATE:?set PME_A3_ME_STATE, see config/paths.example.yaml}; O=$R/mpi2/scen; PV=$R/mpi2/plotlevel/plot_values
W=${PME_CLUSTER_ROOT:?set PME_CLUSTER_ROOT, see config/paths.example.yaml}/tE_work; REPO=${PME_CLUSTER_ROOT:?set PME_CLUSTER_ROOT, see config/paths.example.yaml}/tE_mpi2
SCEN=config/scenarios/ma_06_scenarios_FROZEN_2026-10-19.yml; RID=me_state_9b48fdeb
FIA_AREA=121890.832863468          # targets.csv harvested_area_rate, ha per year (as T5)
export TMPDIR=$W/tmp XDG_CACHE_HOME=$W/cache
mkdir -p $TMPDIR $XDG_CACHE_HOME $O $R/mpi2/logs $PV; chmod 700 $R/mpi2/plotlevel $PV
cd $REPO; echo "start $(date -Iseconds) $(git rev-parse HEAD) dirty=$(git status --short | wc -l) host=$(hostname -s) job=${SLURM_JOB_ID:-none}"
ENGINE=${ENGINE:?osm acd141 fvs}; STEP=${STEP:?frozen or fiam}; TAG=${TAG:-$STEP}; NW=${SLURM_CPUS_PER_TASK:-8}
case $ENGINE in
  osm) export OSM_MORT_SCALAR=0.8807;; acd141) export ACD_MORT_MULT=0.6368;; fvs) export MMF_FVS_BAIMULT=0.8985;;
esac
D=$O/${ENGINE}_$TAG; [ -e $D ] && { echo "REFUSE $D exists"; exit 2; }
P=$PV/${ENGINE}_$TAG; mkdir -p $P; chmod 700 $P
if [ "$STEP" = frozen ]; then MG=no_harvest,conservation,intensive,biomass; FM=""; else MG=no_harvest; FM="--fia-matched $FIA_AREA --fia-matched-kr ${KR:?KR}"; fi
if [ "$ENGINE" = fvs ]; then
  source ${PME_VENV:?set PME_VENV, see config/paths.example.yaml}/bin/activate
  [ "$STEP" = frozen ] && X="--management $MG" || X="--management bau $FM"
  mkdir -p $D
  python3 engines/fvs/run_scenarios.py --inv $R/inventory --aoi $R/aoi/aoi.json --host profiles/cardinal/host.yaml \
    --arms default_growcal --verdicts $R/mortcal/plotlevel/work/gate_verdicts_mortcal.csv --meta $R/mortcal/plotlevel/work/gate_fvs/engine_meta.json \
    --scenarios $SCEN $X --allow-failed --max-stands 0 --seed 20261029 --workers $NW --run-id $RID --cycle-grid \
    --out $D/raw --keep-plot-values $P > $R/mpi2/logs/fvs_${TAG}_${SLURM_JOB_ID}.stdout 2>&1
else
  module purge; module load gcc/12.3.0 R/4.5.2
  source ${PME_VENV:?set PME_VENV, see config/paths.example.yaml}/bin/activate
  which Rscript >/dev/null || { echo "Rscript not on PATH"; exit 3; }
  python3 engines/treelist/run_treelist.py --engine $ENGINE --inv $R/inventory --aoi $R/aoi/aoi.json --host profiles/cardinal/host.yaml \
    --scenarios $SCEN --perseus-rule 0.1,0.5 --perseus-seed 20261102 --seed 20261029 --workers $NW --chunk 20 --horizon-executed \
    --arm-suffix _mortcal --no-perseus --managements $MG $FM --run-id ${RID}_tE_${ENGINE}_$TAG --out $D \
    --keep-plot-values $P > $R/mpi2/logs/${ENGINE}_${TAG}_${SLURM_JOB_ID}.stdout 2>&1
fi
echo "end rc=$? $(date -Iseconds)"
