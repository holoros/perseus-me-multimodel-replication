#!/bin/bash
# lineage: source tracks/acd143/tools/a3_statewide/a143_run.sh, original md5 37a6f86bf1821b6f9a49ce6a109d475f
# rewritten by reproduce/lineage/rewrite_withheld.py (path roots replaced by PME_* environment variables or expanduser forms); logic otherwise unchanged; see reproduce/lineage/withheld_rewrite.tsv
# A3 job body (sourced by the sbatch scripts). env: MODE=gate141|pilot|full  TAG  [LIMIT]  [KR]  [CHUNK]  [ACD143_CUT etc]
# gate141 runs the ORIGINAL engines/treelist/run_treelist.py (acd141, frozen repo) on the first LIMIT stands;
# pilot and full run code/run_treelist143.py (acd143 A0). Refuses to overwrite an existing output folder.
set -uo pipefail
A=${PME_A3_WORK:?set PME_A3_WORK, see config/paths.example.yaml}
RS=${PME_A3_ME_STATE:?set PME_A3_ME_STATE, see config/paths.example.yaml}
REPO=${PME_FROZEN_REPO:?set PME_FROZEN_REPO, see config/paths.example.yaml}
SCEN=config/scenarios/ma_06_scenarios_FROZEN_2026-10-19.yml; RID=me_state_9b48fdeb; FIA_AREA=121890.832863468
export TMPDIR=$A/work/tmp XDG_CACHE_HOME=$A/work/cache OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p $TMPDIR $XDG_CACHE_HOME $A/out/plot_values $A/out/stand_results $A/work/ckpt $A/work/audit
chmod 700 $A/out/plot_values $A/out/stand_results $A/work/ckpt $A/work/audit
eval "${PME_MODULE_SETUP:-:}"   # site module setup (the OSC Cardinal module lines are in reproduce/ENVIRONMENT.md)
source "${PME_VENV:?set PME_VENV, see config/paths.example.yaml}/bin/activate"
cd $REPO
echo "start $(date -Iseconds) repo=$(git rev-parse --short HEAD) dirty=$(git status --short | wc -l) host=$(hostname -s) job=${SLURM_JOB_ID:-none} mode=$MODE tag=$TAG limit=${LIMIT:-0} kr=${KR:-NA} cuts=${ACD143_CUT:-NA}"
Rscript --version 2>&1 | head -1
D=$A/out/$TAG; [ -e $D ] && { echo "REFUSE $D exists"; exit 2; }
COMMON="--inv $RS/inventory --aoi $RS/aoi/aoi.json --host profiles/${PME_HOST_PROFILE:-cardinal}/host.yaml --scenarios $SCEN --perseus-rule 0.1,0.5 --perseus-seed 20261102 --seed 20261029 --workers ${SLURM_CPUS_PER_TASK:-8} --chunk ${CHUNK:-20} --horizon-executed --fia-matched $FIA_AREA"
[ -n "${LIMIT:-}" ] && COMMON="$COMMON --limit $LIMIT"
if [ "$MODE" = gate141 ]; then
  /usr/bin/time -v python3 engines/treelist/run_treelist.py --engine acd141 $COMMON --fia-matched-kr ${KR:?KR} --run-id ${RID}_a3gate_$TAG --out $D \
    --keep-plot-values $A/out/plot_values/$TAG --stand-results $A/out/stand_results/$TAG
else
  mkdir -p $A/work/ckpt/$TAG $A/work/audit/$TAG; chmod 700 $A/work/ckpt/$TAG $A/work/audit/$TAG
  export ACD143_MORT=${ACD143_MORT:-1} ACD143_CUT=${ACD143_CUT:-1} ACD143_DG=${ACD143_DG:-1} ACD143_DHT=${ACD143_DHT:-1} ACD143_LREF=${ACD143_LREF:-0}
  X="--engine acd143 --maps-dir $A/maps --ckpt-dir $A/work/ckpt/$TAG --audit-dir $A/work/audit/$TAG --run-id ${RID}_a3_$TAG --out $D --stand-results $A/out/stand_results/$TAG"
  if [ "$MODE" = pilot ]; then
    /usr/bin/time -v python3 $A/code/run_treelist143.py $COMMON $X --managements no_harvest --no-perseus --fia-matched-kr 1
  else
    /usr/bin/time -v python3 $A/code/run_treelist143.py $COMMON $X --fia-matched-kr ${KR:?KR} --keep-plot-values $A/out/plot_values/$TAG
  fi
fi
echo "end rc=$? $(date -Iseconds)"
