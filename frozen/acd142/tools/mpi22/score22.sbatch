#!/bin/bash
# lineage: source tools/mpi22/score22.sbatch, original md5 3d030f382ad4d122b630af5cd0dedb56
# path roots, site names and scheduler ids replaced by PME_* variables or placeholders by reproduce/lineage/rewrite_frozen.py; logic otherwise unchanged; see reproduce/lineage/frozen_rewrite.tsv
# submit with sbatch --account="$PME_SBATCH_ACCOUNT" (the account line is a placeholder); logs go to ./logs/
#SBATCH --account=<account>
#SBATCH --job-name=tK_score
#SBATCH --partition=cpu
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=01:30:00
#SBATCH --output=logs/tK_score_%j.log
# MPI v2.2 stage 1: T4 scorer with the v2.1 hook (mpi21 ext_cfg), the track J hook and the v2.2 hook; tag a as read, tag s shuffled.
set -uo pipefail
umask 077
REPO=${PME_CLUSTER_ROOT:?set PME_CLUSTER_ROOT, see config/paths.example.yaml}/tK_mpi22; R=${PME_A3_ME_STATE:?set PME_A3_ME_STATE, see config/paths.example.yaml}; W=$R/mpi22/work
cd $REPO; echo "start $(date -Iseconds) $(git rev-parse HEAD) dirty=$(git status --short | wc -l)"
source ${PME_VENV:?set PME_VENV, see config/paths.example.yaml}/bin/activate
for t in ${TAGS:-a s}; do
  t0=$(date +%s)
  python3 tools/score/score.py --out $W/t4_$t --dump-draws $W/draws_$t.npz --mpi2-ext $W/ext_cfg.json --complete-ext $W/complete_cfg_$t.json --mpi22-ext $W/mpi22_cfg_$t.json > $W/score_$t.txt 2>&1
  echo "score $t rc=$? wall $(( $(date +%s) - t0 )) s"; grep -A3 Traceback $W/score_$t.txt | tail -4 | cut -c1-200
done
echo "end $(date -Iseconds)"
