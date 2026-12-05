#!/bin/bash
# lineage: source tools/composite/composite.sbatch, original md5 1280db2badd83a412f8bff1ff09fbe93
# path roots, site names and scheduler ids replaced by PME_* variables or placeholders by reproduce/lineage/rewrite_frozen.py; logic otherwise unchanged; see reproduce/lineage/frozen_rewrite.tsv
# submit with sbatch --account="$PME_SBATCH_ACCOUNT" (the account line is a placeholder); logs go to ./logs/
#SBATCH --account=<account>
#SBATCH --job-name=t7_composite
#SBATCH --partition=cpu
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=01:00:00
#SBATCH --output=logs/%x_%j.log
# PERSEUS-ME composite T7 (docs/PERSEUS_ME_COMPOSITE_PLAN.md): T4 scorer with the draws hook (twice), MPI, sensitivity,
# acceptance, then the scorecard figure.
set -uo pipefail
umask 022
REPO=${PME_CLUSTER_ROOT:?set PME_CLUSTER_ROOT, see config/paths.example.yaml}/t7_composite
R=${PME_A3_ME_STATE:?set PME_A3_ME_STATE, see config/paths.example.yaml}
cd $REPO; echo "start $(date -Iseconds) $(git rev-parse HEAD) dirty=$(git status --short | wc -l)"
mkdir -p $R/composite/work && chmod 700 $R/composite/work
source ${PME_VENV:?set PME_VENV, see config/paths.example.yaml}/bin/activate
t0=$(date +%s)
python3 tools/composite/composite.py
echo "composite rc=$? wall $(( $(date +%s) - t0 )) s"
deactivate
source ${PME_CBM_VENV:?set PME_CBM_VENV, see config/paths.example.yaml}/bin/activate
python3 tools/composite/figure.py $R/composite/release
echo "figure rc=$?"
chmod -R go-rwx $R/composite/work
echo "end $(date -Iseconds)"
