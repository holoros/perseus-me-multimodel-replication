# FVS engine

Pinned study binaries (`profiles/<host>/host.yaml`, `fvs.bin_dir`; FVSne md5 d764e677, FVSls md5 7a4883c1), the fvs-modern keyfile builder (md5 pinned) and the NSVB ratio emulator. `run_gate.py` writes the 10 year no harvest gate run; `run_scenarios.py` writes the 50 year scenario trajectories.

## Arms (`fvs.arms` in the AOI config; `engines/fvs/arms.py`, pins in `config/fvs/arms.yaml`)

| Arm | Keywords | Source and pin |
|:-|:-|:-|
| `default` | none | variant equations of the binary |
| `fvsmodern_bayes` (alias `calibrated`) | `FvsConfigLoader(variant, "calibrated")` | ne.json md5 e8f0c9ea (v1tag tree), ls.json md5 a7645db0 (fm_frame tree) |
| `study_recal` | the fvsmodern_bayes block with the registered per variant mortality recalibration: MORTMULT times kB with a species 0 record, species SDIMAX times kS, PMSDIL and PMSDIU, FIXMORT at 1 - (1 - fa)^5 per 5 year cycle | `config/fvs/study_recal_chosen_20261015.csv` (md5 ee99c734, copy of `s41/fvs/fvs_mortrecal_chosen_20261015.csv`); base blocks md5 71f62152 (ne) and f515d981 (ls), equal to the study's `s41/fvs/work/calkw_<variant>.txt`; `modkw` and `fixmort_lines` copied from `s41/fvs/fvsmr_run_20261015e.py` (md5 769527f6) |
| `study_recal_state` | as study_recal with the per state Lake States rows (MI, WI, MN) | same file; not applicable to NE, where the arm is dropped and the deviation recorded |
| `fvsconus` | none | raises `NotImplementedError`, see below |

`study_recal` is the study's pre-specified primary arm (plan of 15 October 2026; gate plan amendment of 15 October, item 5). Each arm carries its own calibration domain in `engine_meta.json` (`arm_domain`): the study arms are `in_domain` only in the states they were fitted on (NE: ME, NH, VT; LS: MI, WI, MN) and `extrapolation` elsewhere in the variant.

### fvs-conus

Not ready. `holoros/fvs-conus-pipeline` `CONUS_MODEL_SPECIFICATION.md` is a draft of new equation forms (ORGANON diameter growth, height growth, crown base and gompit survival, metric, ecodivision random effects, climate covariates), not multipliers on an FVS variant, so it cannot be applied through the fvs-modern config loader to the pinned binaries. Its Phase 4 (posterior export to a CONUS JSON, a CONUS variant in `config_loader.py`, engine integration) is absent from the clone, and the model needs per stand climate (ClimateNA EMT and TD) and ClimateSI or BGI inputs that the inventory bundle does not carry.

## Scenario stage

The five futures of `ma_06_scenarios_FROZEN_2026-10-19.yml` through the owner regimes and the rotation and removal scales as partial entries: entry every max(5, round(E x rotation_scale)) years snapped to the 5 year cycle, removal fraction min(0.9, f x removal_scale), each entry a THINDBH record over all diameters with that cutting efficiency (every record keeps 1 - f of its trees). `owner_regime`, `harvest_years` and the THINDBH record are copied from the study runner `~/ncasi_fvsne/fvs_ne_state_scope_runner_frame_resolved_DRAFT_2026-09-07.py` (md5 1880c575). Owner regime from FIA COND.OWNGRPCD (frozen default rule, so Industrial never fires). 10 cycles of 5 years; each stand starts from its FIA inventory tree list and offsets are reported from 2025; reports at 0, 10, 20, 30, 40 and 50. An entry dated at year 50 is not executed.

No ingrowth. The gated configuration has no regeneration keywords and the study defined none, so every row carries `ingrowth: none`. FVS-NE and FVS-LS add stump sprouts after a cut on their own; each harvest run sets `ESTAB / NOSPROUT` so no tree record is added. The study runner did not set NOSPROUT.

Pools: `ag_live` (NSVB aboveground live dry biomass after the entries of that year, Tg dry biomass) and `products` (cumulative removed aboveground live dry biomass, no decay and no end use). `scenario_removals.csv` gives removals and live stock change per 10 year period.

Guard: the engine level guard admits FVS when any arm passed in domain; `run_scenarios.py` then runs only the arms that passed in domain. With `allow_failed: true` every applicable arm runs and each row carries `arm_label` `demonstration_gate_<verdict>_<domain>`.

## Pair gate (gate.type: pairs)

`run_gate_pairs.py` scores the arms on the NCASI study's holdout remeasured pairs (rules pinned in `config/gate/gate_pairs_v1.yaml`, statement in `docs/GATE_TYPES.md`). `pairs.py` is a port of the study pair builder (`fvs/fvsgate_pairs_20261015.R`) and of the single cycle pair runner of `s41/fvs/fvsmr_run_20261015e.py`; `workflow/scripts/gate_pairs.py` ports the study scorer. Each pair's first visit tree list is projected one cycle of round(REMPER) years with the arm's keywords and compared with its observed growth and mortality. A county AOI scores the state's holdout pairs whose t2 COUNTYCD is in the AOI. The pair gate is reported; scenario admission stays on the totals gate. Every arm row carries an in sample label: the fvs-modern posterior records no plot list or holdout, so fvsmodern_bayes and the study arms built on it are labeled in sample (unknown). Results: `docs/PAIRGATE_RESULTS_2026-10-29.md`.

## Released counts

`engine_meta.json` of the gate and pair gate runs and `scenario_meta.json` of the scenario stage write per-variant, per half and class and per owner regime counts of 1 to min_plots_release - 1 as `"<N"` (`engines/fvs/counts.py`) before the file is written, so `tools/release_check.py` releases a polygon gate whose domain has a small variant cell instead of holding it on every invocation. Every released total is treated as a linear equation in the cells it sums, and further cells (`"suppressed"`) or totals (`"suppressed"`) are withheld until no hidden cell can be solved from the released cells and totals in any combination (a rank test). Gate run on a polygon AOI: the scopes are the whole breakdown (`stands_<arm>.frame`), each state, the conditions in variants with a binary (`runs` = arms x that total, `runs_ok`, `failures`, `stands_<arm>.run_ok` and `n_units` in `gate_components.csv`) and those without one (the skipped-variant count in `deviations`); a total that is withheld is written as `"suppressed"` or `"<N"` wherever it appears, and the state counts behind `--max-stands` and missing `FVS_VARIANT` are not written. The scenario stage uses the same binary total for `runs`, `runs_ok`, `failures` and the `stands_ok` and `stands_failed` columns of `scenario_removals.csv`. Pair gate: `counts_half_cls` and `holdout_pairs` are computed on the scored domain (the holdout half after any county subset) as one system, and `runs` (arms x holdout pairs) is released only with `holdout_pairs`. Attribute AOIs keep the per-breakdown rule (their per-variant counts are public attribute counts).
