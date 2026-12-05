#!/bin/bash
# lineage: source tools/mpi21/jobs.sbatch, original md5 dae97dd221c4c97102f933550a4b6c1f
# path roots, site names and scheduler ids replaced by PME_* variables or placeholders by reproduce/lineage/rewrite_frozen.py; logic otherwise unchanged; see reproduce/lineage/frozen_rewrite.tsv
# submit with sbatch --account="$PME_SBATCH_ACCOUNT" (the account line is a placeholder); logs go to ./logs/
#SBATCH --account=<account>
#SBATCH --partition=cpu
#SBATCH --nodes=1 --ntasks=1
#SBATCH --time=04:00:00
#SBATCH --output=logs/%x_%j.log
# MPI v2.1 compute (docs/PERSEUS_ME_MPI21_ADDENDUM.md). ITEM=f2 (Bakuzis of the recalibrated arms), f3 (acd_v141site per stand
# gate and H1), f4 (seeded cbm_af gate, runs A and B). Plot, stand and chain values go to mode 700 folders under $R/mpi21.
set -uo pipefail
umask 077
R=${PME_A3_ME_STATE:?set PME_A3_ME_STATE, see config/paths.example.yaml}; M=$R/mpi21; RS=$M/restricted; WK=$M/work
REPO=${PME_CLUSTER_ROOT:?set PME_CLUSTER_ROOT, see config/paths.example.yaml}/tF_close; HOST=profiles/cardinal/host.yaml; FIA=${PME_FIA_ROOT:?set PME_FIA_ROOT, see config/paths.example.yaml}
mkdir -p $RS $WK $M/logs $M/tmp; chmod 700 $RS $WK $M/tmp
export TMPDIR=$M/tmp/$SLURM_JOB_ID XDG_CACHE_HOME=$M/tmp/cache; mkdir -p $TMPDIR $XDG_CACHE_HOME
cd $REPO; echo "start $(date -Iseconds) item=$ITEM $(git rev-parse HEAD) dirty=$(git status --short | wc -l) host=$(hostname -s)"
NC=${SLURM_CPUS_PER_TASK:-8}
py() { source ${PME_VENV:?set PME_VENV, see config/paths.example.yaml}/bin/activate; }
case $ITEM in
f2)
  module purge; module load gcc/12.3.0 R/4.5.2; py
  BW=$WK/bakuzis; BR=$RS/bakuzis; mkdir -p $BW
  BK="--inv $R/inventory --aoi $R/aoi/aoi.json --host $HOST --out $BW --restricted $BR --workers $NC --chunk 5"
  MMF_FVS_BAIMULT=0.8985 python3 tools/bakuzis/project.py --engine fvs --arms default,default_growcal $BK; echo "fvs rc=$? $(date -Iseconds)"
  cp $BR/plot_groups.parquet $BR/plot_groups_fvs.parquet
  OSM_MORT_SCALAR=0.8807 python3 tools/bakuzis/project.py --engine osm $BK; echo "osm rc=$? $(date -Iseconds)"
  cp $BR/plot_groups.parquet $BR/plot_groups_osm.parquet
  ACD_MORT_MULT=0.6368 python3 tools/bakuzis/project.py --engine acd141 --csi csi14 $BK; echo "acd141 rc=$? $(date -Iseconds)"
  SW=$WK/bakuzis_v2_work; SR=$M/bakuzis_v2/release; rm -rf $SW $M/bakuzis_v2; mkdir -p $SW $SR
  cp $R/fixes/bakuzis_v2/work/* $SW/
  cp $BW/traj__fvs__default_growcal.csv $BW/traj__osm__continuous_mortcal.csv $BW/traj__acd141__acd_v141_csi14_mortcal.csv $SW/
  Rscript tools/bakuzis/score_v2.R $SW $SR > $M/logs/score_v2_$SLURM_JOB_ID.txt 2>&1; echo "score_v2 rc=$?"
  python3 tools/mpi21/checks.py f2 $R $M; echo "check rc=$?" ;;
f2s)    # rescoring after the score_v2 driver note fix (job <jobid> projections reused), then every check
  module purge; module load gcc/12.3.0 R/4.5.2; py
  SW=$WK/bakuzis_v2_work; SR=$M/bakuzis_v2/release; rm -rf $M/bakuzis_v2; mkdir -p $SR
  Rscript tools/bakuzis/score_v2.R $SW $SR > $M/logs/score_v2_$SLURM_JOB_ID.txt 2>&1; echo "score_v2 rc=$?"
  for c in f2 f3 f4; do python3 tools/mpi21/checks.py $c $R $M > /dev/null; echo "check $c rc=$?"; done ;;
f3)
  module purge; module load gcc/12.3.0 R/4.5.2; py
  CFG=config/hindcast/perseus_me_hindcast_all.yaml; H=$R/hindcast_all/restricted
  python3 tools/hindcast_all/run_treelist_h1.py --restricted $H --cfg $CFG --engine acd141 --csi sicond --out $RS/h1_smoke \
    --workers 4 --chunk 4 --max-chains 24; echo "h1 smoke rc=$? $(date -Iseconds)"
  python3 tools/hindcast_all/run_treelist_h1.py --restricted $H --cfg $CFG --engine acd141 --csi sicond --tst-from-trt \
    --out $RS/h1_values --workers $NC; echo "h1 site rc=$? $(date -Iseconds)"
  G=$WK/gate_acd141site; rm -rf $G $RS/stand_results
  python3 engines/treelist/run_treelist.py --engine acd141 --inv $R/inventory --aoi $R/aoi/aoi.json --host $HOST \
    --scenarios config/scenarios/ma_06_scenarios_FROZEN_2026-10-19.yml --perseus-rule 0.1,0.5 --perseus-seed 20261102 --seed 20261029 \
    --workers $NC --managements no_harvest --no-perseus --chunk 20 --csi-mode sicond --tst-from-trt --arm acd_v141site \
    --run-id mpi21_acd141site --out $G --stand-results $RS/stand_results > $M/logs/gate_acd141site_$SLURM_JOB_ID.txt 2>&1
  echo "gate rc=$? $(date -Iseconds)"
  python3 workflow/scripts/gate_score.py --targets $R/targets/targets.csv --gate config/gate/gate_v1.yaml \
    --components $G/gate_components.csv --out $G/gate_verdicts.csv; echo "gate_score rc=$?"
  python3 tools/mpi21/checks.py f3 $R $M; echo "check rc=$?" ;;
f4)
  B=$R/engines/cbm_af/build; C=$M/cbm_af; rm -rf $C; mkdir -p $C
  set +u; source ${PME_CBM_VENV:?set PME_CBM_VENV, see config/paths.example.yaml}/bin/activate; set -u
  for run in A B; do
    D=$C/run$run; mkdir -p $D
    python -c "import sys; sys.path[:0] = ['engines/cbm_af', 'engines']; from cbm_af import run as RUN; RUN.main('$B', 'gate', '$D/gate', seed=20261103)" \
      2>&1 | grep -v -E "Warning|warnings.warn"
    rm -rf $D/gate/work
    (cd engines/cbm_af && python -m cbm_af outputs $D/gate $D/no_bau $D/out $D/registered_scorer --aoi me_state --run-id mpi21_cbm_af_seed_run$run)
    echo "run$run rc=$? $(date -Iseconds)"
  done
  deactivate 2>/dev/null; py
  for run in A B; do
    python3 workflow/scripts/gate_score.py --targets $R/targets/targets.csv --gate config/gate/gate_v1.yaml \
      --components $C/run$run/out/gate_components.csv --out $C/run$run/out/gate_verdicts.csv; echo "gate_score run$run rc=$?"
  done
  python3 workflow/scripts/gate_score.py --targets $R/targets/targets.csv --gate config/gate/gate_v1.yaml \
    --components $R/engines/cbm_af/gate_components.csv --out $C/registered_unseeded_verdicts.csv; echo "gate_score registered rc=$?"
  python3 tools/mpi21/checks.py f4 $R $M; echo "check rc=$?" ;;
esac
rm -rf $TMPDIR
echo "end $(date -Iseconds)"
