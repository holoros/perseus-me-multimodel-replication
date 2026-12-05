#!/bin/bash
# lineage: source tools/score/score.sbatch, original md5 63783a14cfc959b7babdef474bce9c19
# path roots, site names and scheduler ids replaced by PME_* variables or placeholders by reproduce/lineage/rewrite_frozen.py; logic otherwise unchanged; see reproduce/lineage/frozen_rewrite.tsv
# submit with sbatch --account="$PME_SBATCH_ACCOUNT" (the account line is a placeholder); logs go to ./logs/
#SBATCH --account=<account>
#SBATCH --job-name=t4_score
#SBATCH --partition=cpu
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=02:00:00
#SBATCH --output=logs/%x_%j.log
# PERSEUS-ME score T4: components, composite, bootstrap, acceptance (docs/PERSEUS_ME_SCORE_PLAN.md).
# DRAWS=0 uses the config (1,000); OUT empty writes $R/score/release; REPRO=1 runs twice and checks equality, then the leak scan.
set -uo pipefail
umask 022
REPO=${PME_CLUSTER_ROOT:?set PME_CLUSTER_ROOT, see config/paths.example.yaml}/t4_score
cd $REPO; echo "start $(date -Iseconds) $(git rev-parse HEAD) dirty=$(git status --short | wc -l)"
source ${PME_VENV:?set PME_VENV, see config/paths.example.yaml}/bin/activate
ARGS="--draws ${DRAWS:-0}"
[ -n "${OUT:-}" ] && ARGS="$ARGS --out $OUT"
[ "${REPRO:-0}" = 1 ] && ARGS="$ARGS --check-repro"
t0=$(date +%s)
python3 tools/score/score.py $ARGS
echo "rc=$? wall $(( $(date +%s) - t0 )) s end $(date -Iseconds)"
