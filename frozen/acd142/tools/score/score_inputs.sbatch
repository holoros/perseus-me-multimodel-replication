#!/bin/bash
# lineage: source tools/score/score_inputs.sbatch, original md5 5f110123b13814836e7c2ade46718808
# path roots, site names and scheduler ids replaced by PME_* variables or placeholders by reproduce/lineage/rewrite_frozen.py; logic otherwise unchanged; see reproduce/lineage/frozen_rewrite.tsv
# submit with sbatch --account="$PME_SBATCH_ACCOUNT" (the account line is a placeholder); logs go to ./logs/
#SBATCH --account=<account>
#SBATCH --job-name=t4_inputs
#SBATCH --partition=cpu
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=02:00:00
#SBATCH --output=logs/%x_%j.log
# PERSEUS-ME score T4 (docs/PERSEUS_ME_SCORE_PLAN.md): restricted per plot inputs for C1.
# 1. FVS 10 year no harvest gate, four arms, rerun with per stand retention (same command as the gate rule).
# 2. CEM per plot gate rates from the gate archive (converter arithmetic).
set -uo pipefail
umask 077
REPO=${PME_CLUSTER_ROOT:?set PME_CLUSTER_ROOT, see config/paths.example.yaml}/t4_score
R=${PME_A3_ME_STATE:?set PME_A3_ME_STATE, see config/paths.example.yaml}
RS=$R/score/restricted
mkdir -p $RS && chmod 700 $R/score/restricted
export TMPDIR=$RS/tmp_$SLURM_JOB_ID; mkdir -p $TMPDIR
cd $REPO; echo "start $(date -Iseconds) $(git rev-parse HEAD) dirty=$(git status --short | wc -l)"
source ${PME_VENV:?set PME_VENV, see config/paths.example.yaml}/bin/activate
t0=$(date +%s)
python3 engines/fvs/run_gate.py --inv $R/inventory --aoi $R/aoi/aoi.json --host profiles/cardinal/host.yaml \
  --arms default,fvsmodern_bayes,study_recal,acd_default --source fvs-modern --max-stands 0 --seed 20261029 \
  --workers ${SLURM_CPUS_PER_TASK:-16} --run-id t4_fvs_gate_rerun --out $RS/fvs_gate --keep-stand-values $RS/fvs_gate \
  > $R/score/logs/fvs_gate_$SLURM_JOB_ID.txt 2>&1
echo "fvs rc=$? wall $(( $(date +%s) - t0 )) s"
tail -40 $R/score/logs/fvs_gate_$SLURM_JOB_ID.txt | grep -v -E "[0-9]{12,}" | head -40
deactivate
t0=$(date +%s)
(set +u; module purge; module load gcc/12.3.0 R/4.4.0 proj/9.2.1 gdal/3.7.3 geos/3.12.0; set -u
 export R_LIBS=${HOME}/R/cardinal_libs/4.4.0:${HOME}/R/cardinal_libs:${HOME}/R/x86_64-pc-linux-gnu-library/4.4; unset R_LIBS_USER
 Rscript tools/score/cem_plot_gate.R --repo $REPO \
   --archive $(ls -d $R/engines/cem/runs/gate/output/ME_*_gate)/per_plot_projections.rds --state ME \
   --fia_dir ${PME_FIA_ROOT:?set PME_FIA_ROOT, see config/paths.example.yaml} --work ${PME_CEM_WORK:?set PME_CEM_WORK, see config/paths.example.yaml} \
   --donors ME,NH,VT,NY,MA,CT,RI --eval_year 2024 --out $RS/cem_plot_gate.csv.gz)
echo "cem rc=$? wall $(( $(date +%s) - t0 )) s"
rm -rf $TMPDIR; chmod -R go-rwx $RS
echo "end $(date -Iseconds)"
