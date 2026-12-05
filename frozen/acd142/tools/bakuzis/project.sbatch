#!/bin/bash
# lineage: source tools/bakuzis/project.sbatch, original md5 a8cc96bc19a4339ae1ba7021850b1b61
# path roots, site names and scheduler ids replaced by PME_* variables or placeholders by reproduce/lineage/rewrite_frozen.py; logic otherwise unchanged; see reproduce/lineage/frozen_rewrite.tsv
# submit with sbatch --account="$PME_SBATCH_ACCOUNT" (the account line is a placeholder); logs go to ./logs/
#SBATCH --account=<account>
#SBATCH --job-name=t6_bk
#SBATCH --partition=cpu
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=32
#SBATCH --mem=96G
#SBATCH --time=04:00:00
#SBATCH --output=logs/%x_%j.log
# Bakuzis T6 projections (docs/PERSEUS_ME_BAKUZIS_PLAN.md). ENGINE=fvs|acd141|osm, ARMS (fvs), CSI (acd141),
# LIMIT=N plots for a smoke run (outputs under t6_work/smoke). Writes $R/bakuzis/{work,restricted} only.
set -uo pipefail
R=${PME_A3_ME_STATE:?set PME_A3_ME_STATE, see config/paths.example.yaml}; REPO=${PME_CLUSTER_ROOT:?set PME_CLUSTER_ROOT, see config/paths.example.yaml}/t6_bakuzis
W=${PME_CLUSTER_ROOT:?set PME_CLUSTER_ROOT, see config/paths.example.yaml}/t6_work
export TMPDIR=$W/tmp; mkdir -p $TMPDIR
cd $REPO
echo "start $(date -Iseconds) $(git rev-parse HEAD) dirty=$(git status --short | wc -l) engine=$ENGINE"
module purge; module load gcc/12.3.0 R/4.5.2
source ${PME_VENV:?set PME_VENV, see config/paths.example.yaml}/bin/activate
if [ "${LIMIT:-0}" != 0 ]; then OUT=$W/smoke/out; RS=$W/smoke/restricted; else OUT=$R/bakuzis/work; RS=$R/bakuzis/restricted; fi
mkdir -p $OUT
python3 tools/bakuzis/project.py --engine $ENGINE --arms "${ARMS:-}" --csi ${CSI:-csi14} --inv $R/inventory --aoi $R/aoi/aoi.json \
  --host profiles/cardinal/host.yaml --out $OUT --restricted $RS --workers ${SLURM_CPUS_PER_TASK:-8} --chunk ${CHUNK:-5} \
  --limit-plots ${LIMIT:-0}
echo "end rc=$? $(date -Iseconds)"
