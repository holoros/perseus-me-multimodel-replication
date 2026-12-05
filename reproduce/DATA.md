# Data contract

Machine-readable version: `data_contract.yaml` (checked by `reproduce/lib/gates.py contract`). Gate values: `reference_values.yaml`.

## Positions: public coordinates only
This reproduction layer reads plot positions from one source only: the **public FIADB plot table** (`ME_PLOT.csv`, columns `LAT` and `LON`, the fuzzed and swapped positions that USDA Forest Service FIA publishes). Outside users supply that public download. This repository contains no plot coordinates and no plot-level data of any kind, and no script in `reproduce/` reads, asks for or accepts any other position source. Every table you build stays under your own `PME_HOME`, never in this repository (`.gitignore` covers the work folders).

### Which steps used non-public positions in the published run
The published results (MPI 70.46 [67.92, 72.82], C5 net view 70.06, pillars P1 37.79, P2 81.73, P3 86.61, P4 100, P5 69.74) were computed with ESI values extracted at positions that this repository does not distribute. The steps, from the source track and the amendments:
1. **ESI at plots (R0.1, `tools/acd142/r0_esi.R` of the frozen stack).** ESI v9na was read at the more precise subplot positions with a public-position fallback. Every ESI map downstream inherits this: the C2 hold-out, C5 treated and Bakuzis ESI csi maps (`r0_maps.py`, which also propagated a located value to other visits of the same plot), the P2 hindcast ESI map, and the statewide ESI table staged for the cluster run (AMENDMENT_A3 section 2).
2. **ESI covariate extraction for other arms** (`tools/esi_r/e08_rd.R`, `e10_cov.R`, `e11_growth_inputs.R` of the frozen stack) also use the same position store. The acd143 arm A0 scripts in this repository use only the `esi` and `sicond` maps, so these were not needed for A0; their role in the other arms of the scorecard is **unverified**.
3. Not audited: the builders of the inventory bundle (`me_state/inventory`), the pair tables, the hindcast chain frames, the Bakuzis plot groups and the stored registered draws of the frozen stack. Whether any of them used non-public positions is **unverified**; they are not in this repository.
The SDImax and ecoregion maps and the NH/VT sensitivity inputs were already built at public positions (AMENDMENT_A1, A3 and `me_plot_eco_map.R`).

### What this means for reproduction
* The public path replaces step 1 with `reproduce/public/r0_esi_public.R` (ESI at the public position, 14 m fallback) and `reproduce/public/r0_maps_public.py` (csi maps without cross-visit propagation).
* **The published numbers are not expected to reproduce exactly on public coordinates, and no claim of equivalence is made.** Measured on 4 Dec 2026: the public-position ESI maps differ from the maps of the published run by 0.85 to 0.90 m on average (95th percentile 2.3 to 2.8 m, maximum 6.3 m) for the three plot sets (`reference_values.yaml`, `public_reference`). The effect of that difference on the MPI has not been measured, because no public-coordinate MPI row exists yet.
* The published values are kept only as tier 2 reference values with **no tolerance** (a tolerance needs a measured public-versus-published difference of the MPI).
* Exact reproduction of the published row needs the position source of the published run, which is held under a data agreement and never distributed. Users without it can run every stage on public coordinates and obtain a public-coordinate row that is comparable in method, not in value.

## Restricted and proprietary inputs
| Item | Status |
|---|---|
| FIA positions more precise than the public ones | Restricted (data agreement), never distributed, not needed by this layer |
| Plot-level or pair-level files derived from them | Not in the repository; never to be pushed |
| JDI (J.D. Irving) data | Proprietary. No step of the acd143 chain reads it (a text search of the shipped scripts, the track and the frozen code found no JDI input); other engines of the wider scorecard were not audited. Any step that depends on JDI data cannot be reproduced from public inputs |
| ESI v9na Maine crop (`esi_v9na_30m_int16x10_MEcrop.tif`) | DRAFT release of the authors' product; public availability unverified. Pinned md5 `2775250a0649110003dd746b095b89d7` |
| brms SDImax lookup (`brms.SDImax.1-27-24.csv`) | Public availability unverified |

## Frozen scoring and engine stack (staged copy under `frozen/`)
`frozen/acd142` (86 files) and `frozen/G` (29 files) hold the 115 files listed in `frozen_stack.tsv`, copied from the authors' two working trees (acd142 at c1bb857b823d and G at 8c133d59, both with uncommitted changes, so the files may differ from those commits; neither commit is on GitHub). All 115 original md5 values were re-checked on the authors' server on 4 Dec 2026 before staging. 72 files are byte copies. 43 files had a server path, a cluster account or allocation code, or a scheduler job id replaced by `reproduce/lineage/rewrite_frozen.py` (133 lines in total; the logic is untouched, each rewritten file starts with a header holding the original md5, and `lineage/frozen_rewrite.tsv` lists original md5, staged md5 and the substitution counts for all 115 files; the JSON file cannot carry a header and is covered by the table only).
* Use: set `frozen_stack: <repo>/frozen/acd142` in `config/paths.yaml` and run `ln -s <repo>/frozen/G $PME_HOME/tracks/G`. Gate `frozen` accepts either the original md5 or the staged md5; gate `frozen_repo` checks `frozen/` against the lineage table (both run in stage validate).
* Roots: Python files resolve `PME_HOME` (default `~/perseus_me`); shell and sbatch files stop with a message naming the variable when one of `PME_HOME`, `PME_VENV`, `PME_A3_ME_STATE`, `PME_FIA_ROOT`, `PME_CLUSTER_ROOT`, `PME_CLUSTER_SCRATCH`, `PME_CLUSTER_HOME`, `PME_CBM_VENV`, `PME_CEM_CONFIG`, `PME_CEM_DATA`, `PME_CEM_WORK`, `PME_JOBS_DIR`, `PME_R_LIBS_USER` is unset (keys in `config/paths.example.yaml`). `G/engines/acd141/engine.yaml` holds `$PME_CLUSTER_ROOT` in its path values; whether the engine loader expands environment variables there is **unverified**. The `.sbatch` files are the authors' job scripts with placeholders, not generic templates: the account line reads `<account>` (submit with `sbatch --account="$PME_SBATCH_ACCOUNT"`) and logs go to `./logs/`. They have been syntax checked only (`bash -n`), never submitted from this repository.
* Positions: the staged files were searched for coordinate handling (field names such as LAT, LON, latitude, longitude, coord, true, fuzz and swap). No file reads a position column or accepts a position source. `G/tools/hindcast_all/cem_extract.R` loads the CEM engine's own per-plot archive, which carries the public LAT and LON, and drops both columns at once. `acd142/tools/score/score.py` (leak scan) and the two `NOSPROUT` runners only name coordinate columns in order to refuse or exclude them. No data-agreement-only code is shipped. Several scripts read or write plot-keyed intermediates under `me_state/*/restricted` and `pairs/`; those files are not distributed and none is in this repository.
* Not covered by the list, and therefore still not distributed: `tools/acd142/r0_esi.R`, `tools/esi_r/e08_rd.R`, `tools/sdimax/me_plot_eco_map.R`, `tools/sdimax/build_me_sdib_maps.R`, `tools/sdimax/sdimax_fns.R` and `tools/v25_K6/run_score_a2.py` (the last sits in the registered v2.6 W code tree). `engines/treelist/*` and `config/scenarios/*` come from holoros/multimodel-carbon, which is a private repository (checked 4 Dec 2026), so an outside user cannot fetch the four md5 pinned `frozen_repo` files either.

## Required inputs
Placement: every path is relative to a root set in `config/paths.yaml` (`pme_home`, `fia_root`, `frozen_stack`, `frozen_repo`). The scripts in `tracks/perseus_me_acd143` address the tree as `~/perseus_me` and the track as `~/perseus_me/tracks/acd143`; `run_all.sh --stage validate` prints the exact `ln -s` commands if your layout differs.

| Id | Where | Source | Required columns, units | Rows, md5 |
|---|---|---|---|---|
| fiadb_ME_PLOT | `fia_root/ME_PLOT.csv` | FIA DataMart (https://apps.fs.usda.gov/fia/datamart/), Maine state download; snapshot date of the pinned copy unverified | CN, INVYR, STATECD, UNITCD, COUNTYCD, PLOT, LAT, LON (public, decimal degrees WGS84) | 21,638; `0a69775195a7e78a81a04e97d68db020` |
| fiadb_ME_COND | `fia_root/ME_COND.csv` | same | PLT_CN, CONDID, SICOND (ft at SIBASE), SIBASE, COND_STATUS_CD, CONDPROP_UNADJ, FORTYPCD | 27,564; `193b92f411d03106d77623b888ae9885` |
| fiadb_ME_TREE | `fia_root/ME_TREE.csv` | same | PLT_CN, STATUSCD, DIA (in), DRYBIO_AG (lb), TPA_UNADJ | 1,030,866; `d86915c870ab51831a211b4fce57b96d` |
| fiadb_ME_TREE_GRM_COMPONENT | `fia_root/ME_TREE_GRM_COMPONENT.csv` | same | not listed | 756,788; `b8034af21a7678adf11c6f79f0a2617e` |
| fiadb_ME_POP_EVAL, ME_POP_STRATUM | `fia_root/` | same | CN, EVALID, ADJ_FACTOR_SUBP, ADJ_FACTOR_MICR | 117 and 5,206; `8264806d...`, `384701f5...` |
| esi_raster_maine | `esi_raster` | ESI v9na, see above | Int16 x 10, metres after /10, nodata -32768 | md5 `2775250a0649110003dd746b095b89d7` |
| eco_map | `pme_home/me_state/acd142/sdimax/me_pltcn_eco.csv` | built by `tools/sdimax/me_plot_eco_map.R` (frozen stack, needs `sf`) from public positions and the EPA Level III polygons | PLT_CN, l3, l2 | 21,638; `471eb0e8f2cbb0b7fbe06371b316a241` |
| sdib_map | `pme_home/me_state/acd142/sdimax/me_sdib_base.csv` | `tools/sdimax/build_me_sdib_maps.R` (frozen stack) | PLT_CN, sdib (trees/ha at 25.4 cm) | 19,115; `4a8a2fcfa9c9d88ee0187922dc04b92d` |
| frozen T5 repo files | `frozen_repo/` | holoros/multimodel-carbon at b92c437 | run_treelist.py, tlcore.py, acd141 engine, frozen scenario file | md5 in `data_contract.yaml` |
| AcadianGY.R | `a3_work/engine/AcadianGY.R` | holoros/fvs-acd `production/14.3-f53216b` | R source | `b137017bd29697712dff17a5423e9026` |
| frozen v2.3 stack | `frozen_stack`, `pme_home/tracks/G` | staged in this repository under `frozen/` (see the next section); the authors' original working trees are not in any public repository | 115 files | `frozen_stack.tsv` (original md5), `lineage/frozen_rewrite.tsv` (staged md5) |
| inventory bundle, pair tables, hindcast chain frames, Bakuzis plot groups, stored registered draws (`me_state/mpi23`, `me_state/v23_D`, `me_state/bakuzis`, `me_state/v26_W`) | `pme_home/me_state`, `pme_home/pairs` | built or released by the frozen stack | not listed | not distributed; builders not in the repository |

## Outputs of the public path and their reference md5
`esi_by_pltcn.csv` (PLT_CN, esi, esi_src) 21,638 rows, 18,591 public-position values and 3,047 at the 14 m fallback, md5 `8f68eb54cc2b5e8123edfa1119265768` for the pinned FIADB snapshot. The `sicond` and `c14` csi maps are byte-identical to the published run (they use the public COND table only); the ESI csi maps are public-coordinate references. All of these are tier 1 pins, and only apply when your `ME_PLOT.csv` md5 equals the pinned one.
