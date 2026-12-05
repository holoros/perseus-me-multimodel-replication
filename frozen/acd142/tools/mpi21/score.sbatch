#!/bin/bash
# lineage: source tools/mpi21/score.sbatch, original md5 a7dab4f8e9e41a27e3291a69c6019b3e
# path roots, site names and scheduler ids replaced by PME_* variables or placeholders by reproduce/lineage/rewrite_frozen.py; logic otherwise unchanged; see reproduce/lineage/frozen_rewrite.tsv
# submit with sbatch --account="$PME_SBATCH_ACCOUNT" (the account line is a placeholder); logs go to ./logs/
#SBATCH --account=<account>
#SBATCH --job-name=tF_mpi21
#SBATCH --partition=cpu
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=01:30:00
#SBATCH --output=logs/tF_mpi21_%j.log
# MPI v2.1 scoring (docs/PERSEUS_ME_MPI21_ADDENDUM.md F5): T4 scorer with the extended hook twice (v2 tables rewritten for
# acceptance a), v2.1 headline, sensitivities, changes, acceptance, scorecard.
set -uo pipefail
umask 022
REPO=${PME_CLUSTER_ROOT:?set PME_CLUSTER_ROOT, see config/paths.example.yaml}/tF_close; R=${PME_A3_ME_STATE:?set PME_A3_ME_STATE, see config/paths.example.yaml}
cd $REPO; echo "start $(date -Iseconds) $(git rev-parse HEAD) dirty=$(git status --short | wc -l)"
mkdir -p $R/mpi21/work $R/mpi21/release && chmod 700 $R/mpi21/work
source ${PME_VENV:?set PME_VENV, see config/paths.example.yaml}/bin/activate
python3 - <<PY
import json
c = json.load(open("$R/mpi2/work/mpi2_cfg.json"))
c["ext"].update(f1_a1b=True, f3_stand_results="$R/mpi21/restricted/stand_results/stand_results__acd141__mpi21_acd141site.parquet",
                f3_h1_values="$R/mpi21/restricted/h1_values/acd141__acd_v141site__chain.parquet",
                f4_cbm_af_verdicts="$R/mpi21/cbm_af/runA/out/gate_verdicts.csv")
json.dump(c, open("$R/mpi21/work/mpi21_cfg.json", "w"), indent=1)
PY
t0=$(date +%s)
python3 tools/mpi21/mpi21.py $R/mpi21/work/mpi21_cfg.json
echo "mpi21 rc=$? wall $(( $(date +%s) - t0 )) s"
deactivate
source ${PME_CBM_VENV:?set PME_CBM_VENV, see config/paths.example.yaml}/bin/activate
python3 tools/mpi2/figure2.py $R/mpi21/release mpi21
echo "figure rc=$?"
chmod -R go-rwx $R/mpi21/work $R/mpi21/restricted
echo "end $(date -Iseconds)"
