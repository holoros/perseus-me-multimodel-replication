#!/bin/bash
# lineage: source tools/mpi22/stage2.sbatch, original md5 31eef83135d7abef0ed4322da4d5e489
# path roots, site names and scheduler ids replaced by PME_* variables or placeholders by reproduce/lineage/rewrite_frozen.py; logic otherwise unchanged; see reproduce/lineage/frozen_rewrite.tsv
# submit with sbatch --account="$PME_SBATCH_ACCOUNT" (the account line is a placeholder); logs go to ./logs/
#SBATCH --account=<account>
#SBATCH --job-name=tK_stage2
#SBATCH --partition=cpu
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=01:00:00
#SBATCH --output=logs/tK_stage2_%j.log
# MPI v2.2 stage 2: P3 lines and score_v2.R (a, s), assembly, second code path, LANDIS orientation check, scorecard, README.
set -uo pipefail
REPO=${PME_CLUSTER_ROOT:?set PME_CLUSTER_ROOT, see config/paths.example.yaml}/tK_mpi22; R=${PME_A3_ME_STATE:?set PME_A3_ME_STATE, see config/paths.example.yaml}; W=$R/mpi22/work; REL=$R/mpi22/release
cd $REPO; SHA=$(git rev-parse HEAD); echo "start $(date -Iseconds) $SHA dirty=$(git status --short | wc -l)"
module purge; module load gcc/12.3.0 R/4.5.2
source ${PME_VENV:?set PME_VENV, see config/paths.example.yaml}/bin/activate
umask 077
rm -rf $W/bk_a $W/bk_s $W/rel21_repro
python3 tools/mpi22/p3_22.py $R/mpi21/work/bakuzis_v2_work $W/bk_a > $W/p3_a.txt 2>&1; echo "p3 a rc=$?"
python3 tools/mpi22/p3_22.py $R/mpi21/work/bakuzis_v2_work $W/bk_s 20261104 > $W/p3_s.txt 2>&1; echo "p3 s rc=$?"
for t in a s; do Rscript tools/bakuzis/score_v2.R $W/bk_$t $W/bk_$t/release > $W/score_v2_$t.txt 2>&1; echo "score_v2 $t rc=$?"; done
umask 022; mkdir -p $REL
python3 tools/mpi22/assemble22.py > $W/assemble.txt 2>&1; echo "assemble rc=$?"; grep -A4 Traceback $W/assemble.txt | tail -5 | cut -c1-200
python3 tools/mpi22/assemble_r1.py > $W/assemble_r1.txt 2>&1; echo "assemble_r1 rc=$?"; grep -A4 Traceback $W/assemble_r1.txt | tail -5 | cut -c1-200
python3 tools/mpi22/verify22.py > $W/verify.txt 2>&1; echo "verify rc=$?"; grep -A4 Traceback $W/verify.txt | tail -5 | cut -c1-200
deactivate; module load gdal/3.7.3 geos/3.12.0 proj/9.2.1 > /dev/null 2>&1
source ${PME_CBM_VENV:?set PME_CBM_VENV, see config/paths.example.yaml}/bin/activate
python3 tools/mpi22/landis_orient.py $REL/landis_orientation.json > $W/orient.txt 2>&1; echo "orient rc=$?"; grep -A4 Traceback $W/orient.txt | tail -5 | cut -c1-200
python3 tools/mpi22/figure22.py $REL > $W/figure.txt 2>&1; echo "figure rc=$?"; grep -A4 Traceback $W/figure.txt | tail -5 | cut -c1-200
python3 tools/mpi22/figure_r1.py $REL > $W/figure_r1.txt 2>&1; echo "figure_r1 rc=$?"; grep -A4 Traceback $W/figure_r1.txt | tail -5 | cut -c1-200
deactivate; source ${PME_VENV:?set PME_VENV, see config/paths.example.yaml}/bin/activate
python3 tools/mpi22/readme22.py $SHA "${STAGE1:-see logs} (stage 1), $SLURM_JOB_ID (stage 2)" > $W/readme.txt 2>&1; echo "readme rc=$?"; grep -A4 Traceback $W/readme.txt | tail -5 | cut -c1-200
python3 tools/mpi22/readme_r1.py $SHA "${STAGE1:-see logs} (stage 1), $SLURM_JOB_ID (stage 2)" > $W/readme_r1.txt 2>&1; echo "readme_r1 rc=$?"; grep -A4 Traceback $W/readme_r1.txt | tail -5 | cut -c1-200
chmod -R go-rwx $W $R/mpi22/restricted
echo "end $(date -Iseconds)"
