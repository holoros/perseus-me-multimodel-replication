#!/bin/bash
# CEM H1 hindcast run (docs/PERSEUS_ME_HINDCAST_ALL_ADDENDUM.md). The engine copy, locale pin, flag set and ME extras of
# engines/cem/run_cem.sh, with: --baseline_year 1999 --baseline_window 5, --no_harvest_all, baseline climate, 20 sims,
# CYCLES cycles, the subject list patch (engines/cem/patches/subject_plots.R) and the donor exclusion hook
# (engines/cem/patches/donor_exclusion.R). RUN must be inside a restricted folder (mode 700); the log is filtered of
# LAT, LON and PLT_CN lines as in run_cem.sh.
# Env: REPO RUN CYCLES CEM_SUBJECT_PLOTS CEM_EXCLUDE_PAIRS CEM_RNG_SEED ENGINE_CONFIG ENGINE_DATA FIA_DATA_DIR CPUS
set -uo pipefail
export LC_ALL=C.UTF-8 LC_COLLATE=C.UTF-8
case "$RUN" in *restricted*) ;; *) echo "ABORT RUN outside a restricted folder"; exit 1;; esac
[ -e "$RUN" ] && { echo "ABORT $RUN exists"; exit 1; }
for f in "$CEM_SUBJECT_PLOTS" "$CEM_EXCLUDE_PAIRS"; do [ -s "$f" ] || { echo "ABORT $f missing or empty"; exit 3; }; done
ENGINE_SRC=$(readlink -f "$REPO/engines/cem/engine_seeded")
mkdir -p "$RUN"; chmod 700 "$RUN"; cd "$RUN"
cp -r "$ENGINE_SRC/R" "$ENGINE_SRC/run_projection.R" .
[ -e "$ENGINE_SRC/.here" ] && cp "$ENGINE_SRC/.here" .
ln -s "$(readlink -f "$ENGINE_CONFIG")" config; ln -s "$(readlink -f "$ENGINE_DATA")" data
ANCHOR="^  data_list <- prepare_fia_data(CONFIG)$"
patch() { grep -c "$ANCHOR" run_projection.R | grep -qx 1 || { echo "ABORT patch anchor not unique"; exit 2; }
          sed -i "/$ANCHOR/r $REPO/engines/cem/patches/$1" run_projection.R; }
patch donor_exclusion.R; patch subject_plots.R
export CEM_SUBJECT_PLOTS CEM_EXCLUDE_PAIRS CEM_RNG_SEED
md5sum R/*.R run_projection.R > ENGINE_MD5.txt
TAG=h1_hindcast
GEN="--untreated_donors --include_remeasured --use_brms_sdimax --use_disturbance --use_potter_vcc \
 --save_per_plot --skip_supply --skip_report_figs --no_econ --use_owner_stratification --use_owner_balanced --no_harvest_all"
EXTRA="--use_decoupled_climate --use_maine_econ --use_county_harvest --use_v4_prod_mult --v4_prod_mult_strength 1.0"
RUNARGS="--n_sims 20 --cycles $CYCLES --baseline_year 1999 --baseline_window 5"
echo "CEM ME $TAG cycles=$CYCLES seed=$CEM_RNG_SEED engine=$ENGINE_SRC locale=$LC_COLLATE host=$(hostname -s) cpus=$CPUS $(date)" | tee RUN_SPEC.txt
Rscript run_projection.R --state ME $RUNARGS --cores "$CPUS" --scenario_set bau --tag "$TAG" $GEN $EXTRA 2>&1 \
  | grep -v -E "LAT|LON|PLT_CN" > run.log
echo "rc=${PIPESTATUS[0]} $(date)" | tee -a RUN_SPEC.txt
chmod -R go-rwx "$RUN"
ls -d output/ME_*_$TAG
