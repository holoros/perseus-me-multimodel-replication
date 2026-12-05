#!/bin/bash
# lineage: source tools/mpi2/a1.sbatch, original md5 4e4b473f89eb8d5ca7f6b17f9418b5a8
# path roots, site names and scheduler ids replaced by PME_* variables or placeholders by reproduce/lineage/rewrite_frozen.py; logic otherwise unchanged; see reproduce/lineage/frozen_rewrite.tsv
# submit with sbatch --account="$PME_SBATCH_ACCOUNT" (the account line is a placeholder); logs go to ./logs/
#SBATCH --account=<account>
#SBATCH --job-name=tE_a1
#SBATCH --partition=cpu
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=2
#SBATCH --mem=48G
#SBATCH --time=00:40:00
#SBATCH --output=logs/tE_a1_%j.log
# MPI v2 amendment A1 (docs/PERSEUS_ME_MPI2_PLAN.md section 2): GRM observed gross per pair, acceptance (b)
set -uo pipefail
R=${PME_A3_ME_STATE:?set PME_A3_ME_STATE, see config/paths.example.yaml}
cd ${PME_CLUSTER_ROOT:?set PME_CLUSTER_ROOT, see config/paths.example.yaml}/tE_mpi2; echo "start $(date -Iseconds) $(git rev-parse HEAD) dirty=$(git status --short | wc -l)"
source ${PME_VENV:?set PME_VENV, see config/paths.example.yaml}/bin/activate
python3 tools/mpi2/a1_grm.py ${PME_FIA_ROOT:?set PME_FIA_ROOT, see config/paths.example.yaml} ${PME_CLUSTER_ROOT:?set PME_CLUSTER_ROOT, see config/paths.example.yaml}/perseus_me_runs/pairs/me_state_std/pairs_built.csv \
  $R/mpi2/plotlevel/a1 $R/gaterecon/restricted/obs_plot.parquet
echo "end rc=$? $(date -Iseconds)"
