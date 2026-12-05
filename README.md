# perseus-me-multimodel-replication

Replication code for the PERSEUS-ME multi-model scorecard (Northern Forest). Data not included.

This repository holds the scripts, run wrappers, the staged frozen scoring stack, data contract, gate code and aggregate result tables behind the PERSEUS-ME ACD 14.3 scorecard row for Maine (and the New Hampshire and Vermont extension). It is a public, history-free copy of the reproducibility branch of a private working repository. It contains no data: no plot tables, no tree lists, no rasters and no per-plot files of any kind. The only tables shipped are aggregate scores, ratios and ranking rows under `tracks/perseus_me_acd143/results/`.

The only plot positions this code ever reads are the public FIADB LAT and LON columns published by the US Forest Service FIA program (fuzzed and swapped by the agency). No more precise positions are read, shipped or needed by the public path in `reproduce/public/`.

## How to run

Start with `reproduce/README.md` and `reproduce/DATA.md`. The first says which stages exist and which gates stop a run, the second lists every input you must supply, with source, columns, row counts and md5 where the input is public. The short version, run from your clone:

```
cd perseus-me-multimodel-replication
cp config/paths.example.yaml config/paths.yaml
bash reproduce/run_all.sh --dry-run
bash reproduce/run_all.sh --stage validate,sitemaps
```

Edit the roots in `config/paths.yaml` first. The dry run prints the plan and checks that every referenced script and the data contract resolve, and reads nothing else. The longer stages are described in `reproduce/README.md` and are meant to be launched with `nohup setsid` and a log file.

## Limits you should know about

The published scorecard numbers were computed with site index covariates extracted at plot positions that are not public. They are not expected to reproduce on the public FIADB coordinates. The public-position ESI maps differ from the published maps by 0.85 to 0.90 m on average; the effect on the multi-model performance index was not measured. The published values are kept as report-only reference values with no tolerance.

Only the validate and sitemaps stages and a dry run of all seven stages have been executed on the public path. The projections, assembly, statewide, ensfw and row stages have not been run there, so no public-coordinate scorecard row exists and the published row has not been reproduced from this repository.

The 115 files of the frozen v2.3 scoring and engine stack are staged under `frozen/` (checksums and lineage in `reproduce/lineage/frozen_rewrite.tsv`; further files the scripts name are not distributed, see `reproduce/DATA.md`), and the registered release trees are not distributed. The statewide run needs a cluster node (48 cores) and scheduler wrappers and the k_r calibration scripts that are not included. The seeds used by the ensfw `run_p3.sh` step are not recorded and are unverified. There is no Dockerfile. Several tool and vendor pins in `reproduce/ENVIRONMENT.md` were copied from other documentation and are marked unverified, as is the public availability of the ESI raster and the SDImax lookup.

Some track scripts still address the literal root `~/perseus_me`; `run_all.sh --stage validate` prints the `ln -s` commands needed to point it at your own roots.

## Model versions and sources

Model versions, engine sources and the vendor pins used here are documented in the public repository [holoros/northern-forest-mpi](https://github.com/holoros/northern-forest-mpi).

## License and citation

MIT License, see `LICENSE`. Citation metadata is in `CITATION.cff`; there is no DOI.
