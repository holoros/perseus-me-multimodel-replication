# Reproducing the PERSEUS-ME ACD 14.3 scorecard row (public-coordinate path)

`reproduce/run_all.sh` runs the chain in order and gates each stage. Read `DATA.md` first: it says which inputs you supply, which steps used non-public positions in the published run, and why the published numbers are **not** expected to reproduce exactly on public coordinates.

## Status on 4 Dec 2026 (what was actually run)
* Frozen stack: the 115 files of `frozen_stack.tsv` are staged under `frozen/` (72 byte copies, 43 path-parameterised, lineage in `lineage/frozen_rewrite.tsv`). Run on the authors' server in a scratch tree with the staged files: `--dry-run` of all seven stages (passes), stage `validate` (passes: contract 0 missing 0 failed, `frozen` gate 115 of 115, new `frozen_repo` gate 115 of 115), and a negative test (one byte changed in a staged file makes both gates fail). All 115 original md5 values were re-read on the server before staging. The staged files were syntax checked (Python compile, `bash -n`, R parse, YAML and JSON load, same result as the originals); none of their stages was run.
* Frozen T5 repo files (5 Dec 2026): the four md5 pinned `frozen_repo` files of the private holoros/multimodel-carbon (commit b92c437) are staged under `frozen/t5_rerun` as unchanged byte copies (lineage rows in `lineage/frozen_rewrite.tsv`, now 119 rows). The `frozen_repo` gate and the contract gate read them from this repository by default. Run on the authors' server in a scratch tree: `--dry-run` of all seven stages (passes), stage `validate` (passes: contract 0 missing 0 failed, `frozen` gate 115 of 115, `frozen_repo` gate 119 of 119), and a negative test (one byte changed in `frozen/t5_rerun/engines/treelist/tlcore.py` makes the contract gate and the `frozen_repo` gate fail). None of these files was run.
* Run for real on the authors' server, public FIADB positions only, in a scratch tree: stage `validate` (contract, layout, frozen-stack md5 list, template rendering) and stage `sitemaps` (ESI at public positions, csi maps, gates). All gates passed. The SICOND and 14 m csi maps are byte-identical to the published run; the ESI maps are public-coordinate references and differ from the published ESI maps by 0.85 to 0.90 m on average.
* Tested on published arrays: the row-order shuffle gate (531 arrays, max abs difference 1.1e-16), the ensemble checks gate and the tier 2 comparison, to exercise the gate code. These are not public-coordinate results.
* `--dry-run` of all seven stages passes (every referenced script exists, every command printed).
* **Not run:** stages `projections`, `assembly`, `statewide`, `ensfw` and `row` (hours of compute, the statewide run needs a 48 core cluster node, and the frozen scoring stack and registered release trees are not in a public repository). **No public-coordinate MPI row exists, and the published row has not been reproduced.** `reference_values.yaml` lists a public-coordinate reference only for the site-map step.

## Quick start
```
cd <repo>
cp config/paths.example.yaml config/paths.yaml        # edit roots; no tokens or credentials in this file
bash reproduce/run_all.sh --dry-run                        # plan, script check, contract check (read only)
bash reproduce/run_all.sh --stage validate,sitemaps        # needs the public FIADB CSVs and the ESI raster (DATA.md)
nohup setsid bash reproduce/run_all.sh --stage projections > projections.log 2>&1 < /dev/null &   # hours
```
Options: `--paths FILE`, `--stage a,b`, `--shuffle-seed N`, `--statewide-run`, `--list`. `run_all.sh --stage validate` fails with the exact `ln -s` command when `~/perseus_me` or `~/perseus_me/tracks/acd143` does not resolve to your roots (the shipped track scripts use those literal paths and were not edited).

## Stages and gates
| Stage | What it runs | Gate (tier 1 stops the run; tier 2 only reports) |
|---|---|---|
| validate | renders `run/env.sh` and `run/h1_cfg.yaml`, checks `data_contract.yaml`, `frozen_stack.tsv` and the staged copy under `frozen/` | tier 1: columns, row counts, md5 where public, no coordinate-like column in derived maps, 115 frozen-stack md5 (original or staged), the four frozen T5 repo file md5, staged copy (119 files) equals `lineage/frozen_rewrite.tsv` |
| sitemaps | `public/r0_esi_public.R`, `public/r0_maps_public.py` | tier 1: columns, unique ids, row count equals the public plot table, md5 equal to the public-coordinate reference when your snapshot md5 equals the pinned one, SICOND and 14 m map md5 |
| projections | `run/smoke.sh`, `chainA.sh`, `chainB.sh`, `finish.sh`, `a2_finish.sh` | tier 1: P2 chains ok and none failed, P3 files written; tier 2: published 1,732 chains |
| assembly | `a2_assemble.py gate`, stage 1 scoring tag a, real row-order shuffle (tag s: `a2_prep_cfg.py --shuffle-seed`, `a2_shuffle_inputs.py`, `a2_score_run.py s`) | tier 1: acd141 gate (43.6838 [41.6799, 45.3871], C5 net 28.6838, tol 5e-4), shuffle invariance at 1e-9 |
| statewide | stages code and maps, rebuilds `run_treelist143.py` from the frozen file and compares, optional launch, `verify_full.py` | tier 1: rebuild equals shipped copy, AcadianGY.R md5, 3,565 stands, no failures, stock check at 1e-9, no removals in no_harvest |
| ensfw | `ensfw/run_*.sh`, `tools/assemble_ens.py` | tier 1: every numeric check at 1.1e-3 (largest published value 1.03e-3) |
| row | `a2_assemble.py row` for tag a, label-shuffle tag s (seed 7, D24) | tier 1: five pillars present within 0..100; tier 2: published pillars and MPI 70.46 (67.92 to 72.82), C5 net 70.06, seed 20261103 and 1,000 bootstrap draws |

Each tolerance in `reference_values.yaml` carries its measured basis. Tier 2 values have no tolerance on purpose.

## What the gates establish
The lineage table (`lineage/frozen_rewrite.tsv`), the frozen stack list (`frozen_stack.tsv`) and the data contract (`data_contract.yaml`) live in this same repository as the files they describe. The `contract`, `frozen` and `frozen_repo` gates therefore check that the files and the tables agree with each other (consistency), not that the staged files are authentic copies of the authors' originals: whoever can edit the repository can edit a file and its table row together. Authenticity rests on the original md5 values read on the authors' server on 4 and 5 Dec 2026, which this repository records but cannot prove.

Two controls are different things. The row-order shuffle of the assembly stage permutes draw order and pillar order and must leave the MPI and its interval unchanged, so it is an invariance test with a tolerance. The seed-7 label shuffle of the row stage permutes labels and is a designed null that is expected to change the score, so it has no tolerance: in the authors' run it moves P3 from 86.61 to 83.20 and the MPI from 70.46 to 69.78 (`a2_mpi_row_a.json` against `a2_mpi_row_s.json`), and it is a control, not an invariance test.

Gate changes of 5 Dec 2026: the contract gate now counts a row-count mismatch as a failure (before, it printed the mismatch and still passed), and `frozen_repo` now fails on any file under `frozen/` that is not a lineage row and refuses symlinks. `python3 reproduce/tests/test_gates.py` holds the negative tests (wrong row count, one changed byte, unlisted file, symlink, missing file) on temporary files; it needs only PyYAML.

## Known gaps for an outside user
These are stated as they are on 5 Dec 2026. Nothing below has been filled in with a guess.

1. The k_r calibration cannot be rerun. `kr.py` and `kr2.py` (md5 prefixes 58ff2863 and 48e32b1c) are not recoverable from any disk or repository that was searched: the authors' working tree and job folders (by file name and by the two md5 prefixes) and the file list of holoros/multimodel-carbon at b92c437 (by file name). Only the output `kr2_acd143.txt` and the already shipped `a143_run.sh` exist. `PME_KR` must therefore be taken from the published value (2.139209 then 2.173223, which belong to the published inputs) or recalibrated independently.
2. No statewide scheduler wrapper exists beyond the shipped `a143_run.sh`. The chain was submitted from the cluster and no wrapper was kept; the sbatch files under `frozen/` belong to other stages.
3. The seeds of the ensemble `run_p3.sh` step are not recorded anywhere. `PME_ENS_P3_SEED_A` and `PME_ENS_P3_SEED_S` are unverified. The seed is the second argument of `run_p3.sh` and only the row-shuffle seed of `p3_23.py` (a missing seed means no shuffle); the `ensfw` logs, run scripts, the four amendments, `RUN.md` and the work folders do not state the value used. The "seed 7" in the amendments names other steps.
4. The registered release trees read by the assembly and ensemble stages (`me_state/mpi23`, `v23_D`, `bakuzis`, `v26_W`) are not distributed.
5. Six scripts that the track scripts or `DATA.md` name are not distributed: `tools/acd142/r0_esi.R`, `tools/esi_r/e08_rd.R`, the three `tools/sdimax` R scripts (`me_plot_eco_map.R`, `build_me_sdib_maps.R`, `sdimax_fns.R`) and `tools/v25_K6/run_score_a2.py`.
6. There is no Dockerfile or Apptainer definition, and several version pins in `ENVIRONMENT.md` were copied from other documentation and are marked unverified. Public availability of the ESI raster and the brms SDImax lookup is unverified.
7. The track scripts under `tracks/` still contain `~/perseus_me` roots. Only the 14 previously withheld files were parameterised (lineage: `lineage/withheld_rewrite.tsv`); the files under `frozen/` were parameterised separately (lineage: `lineage/frozen_rewrite.tsv`).

Closed on 4 and 5 Dec 2026: the 115 files of `frozen_stack.tsv` (`tracks/acd142`, `tracks/G` of the authors' server, whose commits are absent from GitHub) are staged under `frozen/`, and the four `frozen_repo` files are staged under `frozen/t5_rerun`; all pass the md5 gates.

## Lineage of the previously withheld files
Besides the 14 withheld files, seven already published scripts that held a server home path (`ensfw/imf2tools/imf2_lib.py`, `ensfw/tools/assemble_ens.py`, `ens_mkcfg.py`, `ens_p3.py`, `ens_stage1.py`, `run/mkcfg_c5.py`, `tools/a143_second.R`) were rewritten the same way, and `RUN.md` had two scheduler job ids replaced; md5 values quoted in the amendments for those files refer to the originals (mapping in `lineage/withheld_rewrite.tsv`).

`lineage/stage_t5.py` stages the four `frozen/t5_rerun` files with the same substitution code (it loads it from `rewrite_frozen.py`) and appends their rows to the same table; run it after `rewrite_frozen.py`, which rewrites the table from `frozen_stack.tsv`. `lineage/rewrite_frozen.py` does the same for the staged frozen stack (`lineage/frozen_rewrite.tsv`; run it again from the original trees to regenerate `frozen/`; it needs the original names in `OLD_SERVER_HOME`, `OLD_ACCOUNT` and `OLD_ALLOC`, which this repository does not hold).

`lineage/rewrite_withheld.py` applies scripted substitutions to byte copies of the originals; each rewritten file starts with a header comment holding the original md5. `run_treelist143.py` was verified two ways: rebuilding it with the rewritten `mk143.py` from the frozen `run_treelist.py` (b92c437, md5 c4e6916c) reproduces the shipped file, and the original `mk143.py` reproduces the original md5 28b492a9. `lineage/derive_public_maps.py` derives `public/r0_maps_public.py` from the source `r0_maps.py` the same way.
