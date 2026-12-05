# Environment specification

Every version below was read from the machine that produced the published run, on 4 Dec 2026, unless it is marked **unverified**. Nothing here was guessed.

## Python
Python 3.11.18 with the pins in `requirements-python.txt` (numpy 2.1.3, pandas 2.2.3, pyarrow 18.1.0, PyYAML 6.0.2, pytest 8.3.4 and their dependencies). Thirteen packages are installed in the venv; no others are imported by the shipped scripts (checked by listing `import` lines in this repository). The public README of `holoros/northern-forest-mpi` says Python 3.9 for its scoring scripts: the acd143 chain used 3.11.18, so use that.

## R
R 4.5.1 (2025-06-13). Packages read from the install: data.table 1.18.6.1, yaml 2.3.12, jsonlite 2.0.0, parallel (base). `dplyr` 1.2.1 is installed on the server; `build_nhvt_maps.R` (NH and VT sensitivity maps, run on the cluster) also loads `sf`, which is not installed in this R 4.5.1; its version on the cluster is **unverified**. No `renv.lock` exists, because the server library is a plain system library; the list above is the complete set the shipped scripts load (`library(data.table)`, `library(dplyr)`, `library(sf)`, plus `yaml` and `jsonlite` by namespace). The frozen scoring stack (not in this repository) loads further packages that were not audited: **unverified**.

## System
GDAL 3.2.2 command line tools (`gdallocationinfo`, used by `reproduce/public/r0_esi_public.R`), Debian 11, kernel 5.10. The statewide run on OSC Cardinal used these modules, read from `a143_run.sh`: gcc 12.3.0, gdal 3.7.3, geos 3.12.0, proj 9.2.1, R 4.5.2. Set them through `module_setup` in `config/paths.yaml` (for example `module purge; module load gcc/12.3.0; module load gdal/3.7.3 geos/3.12.0 proj/9.2.1; module load R/4.5.2` on Cardinal). The R of the cluster (4.5.2) differs from the server (4.5.1).

## Engines and binaries (pins from the northern-forest-mpi README, PR 4, and from the amendments)
| Component | Pin | Where to get it | Status |
|---|---|---|---|
| FVS (fvs-modern) | commit `895f5aa03ba7d07aed326eb2e6ea6a2331f0936c`, build `bin-v1_20260906`; FVSne md5 `d764e6776d57d0e626cd2d447c4dad70`, FVSls md5 `7a4883c13ba1dd99547215c83ec1d647` | https://github.com/advanced-forestry-systems/fvs-modern | pins copied from the README; not re-hashed here: unverified |
| OSM (Open Stand Model) | 2.26.1 Acadian variant (banner 2.26.0), `OSM.ConsoleApp` md5 `6ae5235b50019dd80fa253ed284b27c9` | FORUS Research download page named in the README (not a repository) | copied from the README: unverified |
| AcadianGY 14.3 engine | `production/AcadianGY.R` md5 `b137017bd29697712dff17a5423e9026`, branch `production/14.3-f53216b` of https://github.com/holoros/fvs-acd | public | md5 gated by `run_all.sh` stage statewide |
| AcadianGY 14.1 | `engine/AcadianGY_14.1.r` md5 `0bf27dde81240e6bdf59c9a90f0051bd` at commit `14aceaec5a27` (PR 18); the same blob is at tag `research-14.1` (the file is not on fvs-acd `main`, which has moved on) | https://github.com/holoros/fvs-acd | VERIFIED on 5 Dec 2026 by an independent check: the blob md5 read from GitHub at the commit and at the tag equals the pin |
| LANDIS-II | image `landis-ii_v8_allext_v1.0.sif` md5 `7c255eedb76f248e4386f184e2d70dbe`, Biomass Succession v7, Biomass Harvest v6; landis2HPC commit unverified | https://github.com/holoros/landis2HPC | copied from the README: unverified; not used by the acd143 chain itself |
| libcbm | 2.10.2 (tag), CBM-CFS3; AIDB defaults version unverified | https://github.com/cat-cfs/libcbm_py | copied from the README: unverified; not used by the acd143 chain itself |
| Frozen T5 rerun repo | holoros/multimodel-carbon commit b92c437 (branch feat/perseus-me-rerun); `engines/treelist/run_treelist.py` md5 `c4e6916cc38fbbd05e9429c960cf2c28` | https://github.com/holoros/multimodel-carbon (private); the four pinned files are also staged in this repository under `frozen/t5_rerun` | md5 re-read from GitHub on 4 Dec 2026 and equal to AMENDMENT_A3; the four staged copies have the same md5 as the originals (5 Dec 2026) |
| Frozen v2.3 scoring stack, hindcast and engine libraries | local worktrees, not on GitHub | authors | file md5 list in `frozen_stack.tsv`; 115 of 115 listed files matched on the server |

## Container
No Dockerfile or Apptainer definition is provided. The server has no docker, apptainer, singularity or podman, so a definition could be neither built nor linted here, and an untested definition would claim more than has been checked. The environment above plus `config/paths.example.yaml` is the specification. Build the container from it and test with `reproduce/run_all.sh --dry-run` and the sitemaps stage.
