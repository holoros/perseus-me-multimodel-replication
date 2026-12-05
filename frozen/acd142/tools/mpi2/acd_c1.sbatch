#!/bin/bash
# lineage: source tools/mpi2/acd_c1.sbatch, original md5 26bebc5742d510bb6912164554fd0495
# path roots, site names and scheduler ids replaced by PME_* variables or placeholders by reproduce/lineage/rewrite_frozen.py; logic otherwise unchanged; see reproduce/lineage/frozen_rewrite.tsv
# submit with sbatch --account="$PME_SBATCH_ACCOUNT" (the account line is a placeholder); logs go to ./logs/
#SBATCH --account=<account>
#SBATCH --job-name=tE_acdc1
#SBATCH --partition=cpu
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=48
#SBATCH --mem=160G
#SBATCH --time=01:30:00
#SBATCH --output=logs/tE_acdc1_%j.log
# MPI v2 plan section 4, acd141 acd_v141_mortcal: T5 secant correction after the first calibrated run (KR1 = k_r of that run).
# Runs scen.sbatch inline with STEP=fiam TAG=c1 when the first run misses R* by more than 1 percent; otherwise nothing.
set -uo pipefail
S=${PME_A3_ME_STATE:?set PME_A3_ME_STATE, see config/paths.example.yaml}/mpi2/scen
cd ${PME_CLUSTER_ROOT:?set PME_CLUSTER_ROOT, see config/paths.example.yaml}/tE_mpi2
source ${PME_VENV:?set PME_VENV, see config/paths.example.yaml}/bin/activate
python3 tools/mpi2/calib.py $S/acd141_pilot/scenarios $S/acd141_first/scenarios ${KR1:?KR1} > $S/acd141_calib.json
cat $S/acd141_calib.json
KR=$(python3 -c "import json; d=json.load(open('$S/acd141_calib.json'))['acd_v141_mortcal']; print(format(d['kr_secant'], '.6f') if d['secant_needed'] else 'NONE')")
deactivate
echo "secant k_r: $KR"
[ "$KR" = NONE ] && { echo "first run within 1 percent; no correction"; exit 0; }
ENGINE=acd141 STEP=fiam TAG=c1 KR=$KR bash tools/mpi2/scen.sbatch
