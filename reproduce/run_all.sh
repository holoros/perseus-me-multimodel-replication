#!/usr/bin/env bash
# PERSEUS-ME ACD 14.3 reproduction driver (public-coordinate path). Runs, in order: validate, sitemaps, projections, assembly, statewide, ensfw, row.
# Every stage ends with a gate (reproduce/lib/gates.py; values and tolerances in reproduce/reference_values.yaml): tier 1 structural/checksum gates stop the
# driver on failure, tier 2 prints the published reference values and never fails. Positions: only public FIADB LAT/LON are read; nothing else is accepted.
# usage: reproduce/run_all.sh [--dry-run] [--paths FILE] [--stage a,b,...] [--shuffle-seed N] [--statewide-run] [--list]
#   --dry-run   parse config and contract, print every command that would run, check that every referenced script exists; run nothing else
#   --stage     comma list from: validate sitemaps projections assembly statewide ensfw row (default: all, in this order)
#   --statewide-run  launch the statewide pilot (and the full run when PME_KR is set) through a143_run.sh instead of only verifying existing output
# Long stages (projections, assembly, statewide, ensfw) take hours: run detached, e.g.  nohup setsid reproduce/run_all.sh --stage projections > run.log 2>&1 < /dev/null &
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"; REPO="$(dirname "$HERE")"; TRK="$REPO/tracks/perseus_me_acd143"
DRY=0; PATHS="$REPO/config/paths.yaml"; STAGES="validate,sitemaps,projections,assembly,statewide,ensfw,row"; SEED=1; SW=0
while [ $# -gt 0 ]; do case "$1" in
  --dry-run) DRY=1;; --paths) PATHS="$2"; shift;; --stage) STAGES="$2"; shift;; --shuffle-seed) SEED="$2"; shift;; --statewide-run) SW=1;;
  --list) echo "$STAGES" | tr ',' '\n'; exit 0;; -h|--help) sed -n 1,14p "$0"; exit 0;; *) echo "unknown option $1" >&2; exit 2;; esac; shift; done
if [ ! -f "$PATHS" ]; then
  if [ "$DRY" = 1 ]; then echo "note: $PATHS missing, using config/paths.example.yaml for the dry run"; PATHS="$REPO/config/paths.example.yaml"
  else echo "STOP: copy config/paths.example.yaml to config/paths.yaml and edit it (missing: $PATHS)" >&2; exit 1; fi; fi
eval "$(python3 "$HERE/lib/load_paths.py" "$PATHS")"
PME_FROZEN_REPO="${PME_FROZEN_REPO:-$REPO/frozen/t5_rerun}"   # empty frozen_repo = the public copy shipped in this repository
export PME_HOME PME_FIA_ROOT PME_FROZEN_STACK PME_FROZEN_REPO PME_A3_WORK PME_A3_ME_STATE PME_STAGE_DIR PME_VENV PME_HOST_PROFILE PME_MODULE_SETUP PME_ESI_RASTER
PY="${PME_PYTHON:-python3}"; RS="${PME_RSCRIPT:-Rscript}"
G() { "$PY" "$HERE/lib/gates.py" "$@"; }
say() { echo; echo "== $*"; }
run() { echo "+ $*"; if [ "$DRY" = 0 ]; then "$@"; fi; }
need() { if [ -e "$1" ]; then echo "  found $1"; else echo "  MISSING script $1"; MISSING=1; fi; }
MISSING=0
ME="$PME_HOME/me_state"; A2="$ME/acd143/release/a2"; W="$ME/acd143/work/a2asm"; RST="$ME/acd143/restricted"
has() { case ",$STAGES," in *",$1,"*) return 0;; esac; return 1; }
[ "$DRY" = 1 ] && export CONTRACT_ALLOW_MISSING=1
for s in $(echo "$STAGES" | tr ',' ' '); do case "$s" in validate|sitemaps|projections|assembly|statewide|ensfw|row) ;; *) echo "unknown stage $s" >&2; exit 2;; esac; done

if has validate; then say "stage validate: inputs, layout, frozen stack, templates"
  need "$HERE/lib/gates.py"; need "$HERE/data_contract.yaml"; need "$HERE/reference_values.yaml"
  if [ "$(readlink -f "$HOME/perseus_me" 2>/dev/null || true)" != "$(readlink -f "$PME_HOME")" ]; then
    echo "  the tracks/ scripts address the tree as ~/perseus_me; it must resolve to PME_HOME"; echo "  fix: ln -s \"$PME_HOME\" \"\$HOME/perseus_me\""; [ "$DRY" = 1 ] || exit 1; fi
  if [ "$(readlink -f "$PME_HOME/tracks/acd143" 2>/dev/null || true)" != "$(readlink -f "$TRK")" ]; then
    echo "  the scripts address this track as ~/perseus_me/tracks/acd143; it must resolve to $TRK"; echo "  fix: mkdir -p \"$PME_HOME/tracks\" && ln -s \"$TRK\" \"$PME_HOME/tracks/acd143\""; [ "$DRY" = 1 ] || exit 1; fi
  [ -x "$(command -v "$RS")" ] && echo "  Rscript: $("$RS" --version 2>&1 | head -1)" || echo "  WARN Rscript not found"
  echo "  python: $("$PY" --version 2>&1) (pinned 3.11.18, see ENVIRONMENT.md)"
  [ -f "$PME_HOME/run/env.sh" ] || run mkdir -p "$PME_HOME/run"
  [ -f "$PME_HOME/run/env.sh" ] || run "$PY" "$HERE/lib/render_template.py" "$HERE/templates/pme_env.sh.tmpl" "$PME_HOME/run/env.sh"
  run "$PY" "$HERE/lib/render_template.py" "$TRK/run/h1_cfg.yaml.tmpl" "$TRK/run/h1_cfg.yaml"
  echo "+ G contract (read only, also in dry-run)"; G contract "$HERE/data_contract.yaml" || [ "$DRY" = 1 ]
  echo "+ G frozen (read only, also in dry-run)"; G frozen "$HERE/frozen_stack.tsv" || [ "$DRY" = 1 ]
  echo "+ G frozen_repo (public copies under frozen/, 115 stack files and the 4 t5_rerun files, against the lineage table, read only, also in dry-run)"; G frozen_repo "$HERE/lineage/frozen_rewrite.tsv" "$REPO/frozen" "$HERE/frozen_stack.tsv" "$HERE/data_contract.yaml" || [ "$DRY" = 1 ]
fi

if has sitemaps; then say "stage sitemaps: ESI at public positions, then csi maps"
  need "$HERE/public/r0_esi_public.R"; need "$HERE/public/r0_maps_public.py"
  run "$RS" "$HERE/public/r0_esi_public.R"
  run G esi_map "${PME_ESI_OUT:-$ME/acd142/restricted/esi_by_pltcn.csv}" "$PME_FIA_ROOT/ME_PLOT.csv"
  run "$PY" "$HERE/public/r0_maps_public.py"
  run G csimaps "$ME/acd142/restricted"
fi

if has projections; then say "stage projections: C2/C5 arms, P2 hindcast chains, P3 Bakuzis (hours; run detached)"
  for f in run/smoke.sh run/chainA.sh run/chainB.sh run/finish.sh run/a2_finish.sh; do need "$TRK/$f"; done
  ( cd "$TRK" && for f in run/smoke.sh run/chainA.sh run/chainB.sh run/finish.sh run/a2_finish.sh; do echo "+ bash $f"; [ "$DRY" = 1 ] || bash "$f"; done )
  run G projections "$A2"
fi

if has assembly; then say "stage assembly: acd141 gate, stage 1 scoring (tag a), real row-order shuffle (tag s), shuffle gate"
  AS="$TRK/tools/a2_asm"; for f in a2_assemble.py a2_prep_cfg.py a2_score_run.py a2_shuffle_inputs.py; do need "$AS/$f"; done
  SR="$RST/a3/acd143_c1/stand_results/stand_results__acd143__me_state_9b48fdeb_a3_acd143_c1.parquet"
  PR="$RST/runs/A0_c2hold/pair_rows.csv"; CH="$RST/a2/h1_full/acd143__acd143_A0__chain.parquet"; BF="$RST/a3/acd143_c1/plot_values/acd143__acd_v143_A0__bau_fia_matched.parquet"
  ( cd "$AS"
    echo "+ python a2_assemble.py gate"; [ "$DRY" = 1 ] || { "$PY" a2_assemble.py gate | tee "$ME/acd143/logs/repro_gate.log"; }
    [ "$DRY" = 1 ] || G acd141_log "$ME/acd143/logs/repro_gate.log"
    echo "+ python a2_prep_cfg.py a SR PR acd_v143 CH BF && python a2_score_run.py a"
    [ "$DRY" = 1 ] || { "$PY" a2_prep_cfg.py a "$SR" "$PR" acd_v143 "$CH" "$BF" && "$PY" a2_score_run.py a; }
    echo "+ python a2_prep_cfg.py s ... --shuffle-seed $SEED && python a2_shuffle_inputs.py $SEED && python a2_score_run.py s"
    [ "$DRY" = 1 ] || { "$PY" a2_prep_cfg.py s "$SR" "$PR" acd_v143 "$CH" "$BF" --shuffle-seed "$SEED" && "$PY" a2_shuffle_inputs.py "$SEED" && "$PY" a2_score_run.py s; } )
  run G shuffle "$W/a" "$W/s"
fi

if has statewide; then say "stage statewide: stage code and maps, optional launch, verify (cluster run of hours; see DATA.md)"
  SW_DIR="$TRK/tools/a3_statewide"; for f in a143_run.sh acd_engine.py mk143.py run_treelist143.py engine143.yaml verify_full.py acd143_state_chunk.R a3_stage_esi.py; do need "$SW_DIR/$f"; done
  run mkdir -p "$PME_A3_WORK/code" "$PME_A3_WORK/engine" "$PME_A3_WORK/maps"
  run cp -p "$SW_DIR"/acd_engine.py "$SW_DIR"/mk143.py "$SW_DIR"/run_treelist143.py "$SW_DIR"/a143_run.sh "$SW_DIR"/verify_full.py "$SW_DIR"/acd143_state_chunk.R "$PME_A3_WORK/code/"
  run "$PY" "$HERE/lib/render_template.py" "$SW_DIR/engine143.yaml" "$PME_A3_WORK/code/engine143.yaml"
  echo "+ rebuild run_treelist143.py from the frozen run_treelist.py and compare with the shipped copy (lineage gate)"
  if [ "$DRY" = 0 ]; then
    "$PY" "$SW_DIR/mk143.py" "$PME_FROZEN_REPO/engines/treelist/run_treelist.py" "$PME_A3_WORK/work_regen_run_treelist143.py"
    sed '2,3d' "$SW_DIR/run_treelist143.py" | cmp - "$PME_A3_WORK/work_regen_run_treelist143.py" && echo "PASS run_treelist143.py equals the rebuild from the frozen file"
    [ "$(md5sum "$PME_A3_WORK/engine/AcadianGY.R" | cut -c1-32)" = b137017bd29697712dff17a5423e9026 ] || { echo "FAIL engine AcadianGY.R md5 (expected b137017b..., holoros/fvs-acd production/14.3-f53216b production/AcadianGY.R)"; exit 1; }
    run "$PY" "$TRK/tools/a3_stage_esi.py"
    cp -p "$PME_STAGE_DIR/esi_by_pltcn_min.csv" "$ME/acd142/sdimax/me_sdib_base.csv" "$ME/acd142/sdimax/me_pltcn_eco.csv" "$PME_A3_WORK/maps/"
  fi
  TAGPILOT=acd143_pilot; TAGFULL=acd143_c1
  if [ "$SW" = 1 ]; then
    run env MODE=pilot TAG=$TAGPILOT bash "$PME_A3_WORK/code/a143_run.sh"
    echo "  k_r calibration uses the registered kr.py and kr2.py (md5 58ff2863..., 48e32b1c...), which are not in this repository: set PME_KR from them to run the full run."
    [ -n "${PME_KR:-}" ] && run env MODE=full TAG=$TAGFULL KR="$PME_KR" bash "$PME_A3_WORK/code/a143_run.sh"
  fi
  if [ "$DRY" = 1 ]; then echo "+ python verify_full.py $TAGFULL ; gates.py statewide $PME_A3_WORK/out/$TAGFULL"
  elif [ -f "$PME_A3_WORK/out/$TAGFULL/engine_meta.json" ]; then "$PY" "$SW_DIR/verify_full.py" $TAGFULL; G statewide "$PME_A3_WORK/out/$TAGFULL"
  else echo "SKIPPED verify: no statewide output at $PME_A3_WORK/out/$TAGFULL. Launch (scheduler, 48 cores): MODE=pilot TAG=$TAGPILOT bash $PME_A3_WORK/code/a143_run.sh ; then MODE=full TAG=$TAGFULL KR=<k_r> bash $PME_A3_WORK/code/a143_run.sh"; exit 3; fi
fi

if has ensfw; then say "stage ensfw: ensemble and framework recompute (needs the registered v2.6 W release tree, see DATA.md)"
  E="$TRK/ensfw"; for f in run_stage1.sh run_stage1_c3sub.sh run_p3.sh run_gate_imf.sh run_swap_imf.sh run_swap_add.sh run_second_imf.sh tools/assemble_ens.py; do need "$E/$f"; done
  if [ "$DRY" = 0 ]; then : "${PME_ENS_P3_SEED_A:?set PME_ENS_P3_SEED_A (seed of run_p3.sh for tag a; not recorded in RUN.md: unverified)}"; : "${PME_ENS_P3_SEED_S:?set PME_ENS_P3_SEED_S}"; fi
  ( cd "$E"; for c in "bash run_stage1.sh" "bash run_stage1_c3sub.sh" "bash run_p3.sh a ${PME_ENS_P3_SEED_A:-SEED_A}" "bash run_p3.sh s ${PME_ENS_P3_SEED_S:-SEED_S}" "bash run_gate_imf.sh" "bash run_swap_imf.sh" "bash run_swap_add.sh" "bash run_second_imf.sh" "python tools/assemble_ens.py"; do echo "+ $c"; [ "$DRY" = 1 ] || { if [ "${c%% *}" = python ]; then "$PY" ${c#python }; else $c; fi; }; done )
  run G ens_checks "$E/out/assemble/assemble_checks.json"
fi

if has row; then say "stage row: MPI row (tag a) and label-shuffle row (tag s, seed 7, D24), tier 2 comparison"
  AS="$TRK/tools/a2_asm"; SC="$ME/acd143/release/a3/acd143_c1/scenarios"
  ( cd "$AS"
    echo "+ python a2_assemble.py row --tag a --bk $A2/a2_bakuzis_scores.csv --scen $SC --out $A2"; [ "$DRY" = 1 ] || "$PY" a2_assemble.py row --tag a --bk "$A2/a2_bakuzis_scores.csv" --scen "$SC" --out "$A2"
    echo "+ python a2_assemble.py row --tag s --shuffle-seed 7 ..."; [ "$DRY" = 1 ] || "$PY" a2_assemble.py row --tag s --shuffle-seed 7 --bk "$A2/a2_bakuzis_scores.csv" --scen "$SC" --out "$A2" )
  [ "$DRY" = 1 ] && echo "+ gates.py row_csv $A2/a2_pillars_a.csv" || G row_csv "$A2/a2_pillars_a.csv"
  echo "Tier 2 values are the published run (not expected to match on public coordinates); see reproduce/README.md."
fi
[ "$MISSING" = 0 ] || { echo "dry-run found missing scripts"; exit 4; }
echo; echo "driver finished (dry-run=$DRY)"
