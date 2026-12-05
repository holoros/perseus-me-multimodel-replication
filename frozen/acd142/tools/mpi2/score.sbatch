#!/bin/bash
# lineage: source tools/mpi2/score.sbatch, original md5 250034d8503b8e787e35f86f1c390163
# path roots, site names and scheduler ids replaced by PME_* variables or placeholders by reproduce/lineage/rewrite_frozen.py; logic otherwise unchanged; see reproduce/lineage/frozen_rewrite.tsv
# submit with sbatch --account="$PME_SBATCH_ACCOUNT" (the account line is a placeholder); logs go to ./logs/
#SBATCH --account=<account>
#SBATCH --job-name=tE_mpi2
#SBATCH --partition=cpu
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=01:30:00
#SBATCH --output=logs/tE_mpi2_%j.log
# MPI v2 scoring (docs/PERSEUS_ME_MPI2_PLAN.md): v1 reproduction, T4 scorer with the mpi2 hook twice, headline, sensitivities,
# acceptance, scorecard. ACD_TAG names the released acd141_mortcal calibration run (first or c1).
set -uo pipefail
umask 022
REPO=${PME_CLUSTER_ROOT:?set PME_CLUSTER_ROOT, see config/paths.example.yaml}/tE_mpi2; R=${PME_A3_ME_STATE:?set PME_A3_ME_STATE, see config/paths.example.yaml}
cd $REPO; echo "start $(date -Iseconds) $(git rev-parse HEAD) dirty=$(git status --short | wc -l)"
mkdir -p $R/mpi2/work && chmod 700 $R/mpi2/work
source ${PME_VENV:?set PME_VENV, see config/paths.example.yaml}/bin/activate
ACD_TAG=${ACD_TAG:-auto}; [ "$ACD_TAG" = auto ] && { [ -e $R/mpi2/scen/acd141_c1/scenarios/trajectory.csv ] && ACD_TAG=c1 || ACD_TAG=first; }
echo "acd141 mortcal calibration run: $ACD_TAG"
python3 tools/mpi2/make_cfg.py $R/mpi2/work/mpi2_cfg.json $ACD_TAG > /dev/null
t0=$(date +%s)
python3 tools/mpi2/mpi2.py $R/mpi2/work/mpi2_cfg.json
echo "mpi2 rc=$? wall $(( $(date +%s) - t0 )) s"
deactivate
source ${PME_CBM_VENV:?set PME_CBM_VENV, see config/paths.example.yaml}/bin/activate
python3 tools/mpi2/figure2.py $R/mpi2/release
echo "figure rc=$?"
chmod -R go-rwx $R/mpi2/work $R/mpi2/plotlevel
echo "end $(date -Iseconds)"
