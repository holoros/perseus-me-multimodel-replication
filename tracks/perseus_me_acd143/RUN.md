# PERSEUS-ME ACD 14.3 track: rerun guide and aggregate results (3 to 4 Dec 2026)

Scope: the MPI row for acd143 (AcadianGY 12.5.1 plus the 14.3 mortality, diameter and height switches, arm A0), the single-switch arms S1 to S3, the NH/VT sensitivity, the statewide Cardinal run, and the ensemble and framework swap. Registration and every change after it: `docs/PREREG_acd143.md` and `docs/AMENDMENT_A2`, `A4`, `DEVIATIONS.md` (md5 files alongside). Amendments A1 (NH/VT) and A3 (statewide Cardinal) exist in the source track but are not in this repository, see "Not in this repository".

Everything here is code, documents and aggregate tables. No FIA true coordinates, per-plot or per-pair values, plot-keyed maps or parquets are included. Paths in the scripts are relative to `~/perseus_me` on firebreather; inputs live under `me_state/` and are not distributed.

## Rerun commands

All on firebreather, with `source ~/perseus_me/run/env.sh` (done inside each script) and `python` from that environment. Run long steps detached, for example `nohup setsid <script> > <log> 2>&1 < /dev/null &`.

1. Maine C2 (hold-out pairs) and C5 (treated pairs) scoring, arms A0 and S1 to S3. Registered inputs come from `me_state/acd142`.
   ```
   cd ~/perseus_me/tracks/acd143
   bash run/smoke.sh                 # 20 pair plumbing check
   bash run/chainA.sh                # A0, c2hold then treated
   bash run/chainB.sh                # S1, S2, S3
   bash run/finish.sh                # score, shuffle seed 7, R second path, frozen C5 draws
   ```
2. Maine C2/C5 rescoring only (after runs exist): `python tools/a143_score.py <outdir>`, then `Rscript tools/a143_second.R <outdir> <second_path.csv>`; C5 net draws use `python run/mkcfg_c5.py` then `score_c5.py` (acd142 v23_D tools), as in `run/finish.sh`.
2b. NH/VT sensitivity chain (out of the Maine calibration domain), then scoring:
   ```
   cd ~/perseus_me/tracks/acd143
   bash run/chain_nhvt.sh smoke
   bash run/chain_nhvt.sh full
   python tools/score_nhvt.py <outdir>            # add --shuffle-seed 7 for the shuffle row
   ```
   Input maps are built with `tools/build_nhvt_maps.R` from a public-position extract (A1).
3. Full MPI row assembly (P2 hindcast chains, P3 Bakuzis, row and gate):
   ```
   cd ~/perseus_me/tracks/acd143
   nohup setsid run/a2_finish.sh > ~/perseus_me/me_state/acd143/logs/a2_finish.log 2>&1 < /dev/null &
   nohup setsid tools/a2_asm/a2_finish_rows.sh > ~/perseus_me/me_state/acd143/logs/a3_finish_rows.log 2>&1 < /dev/null &
   ```
   `a2_finish.sh` is safe to re-run (each stage skips when its output exists). `a2_finish_rows.sh` waits for P3, then runs `a2_assemble.py gate`, `row --tag a` and `row --tag s --shuffle-seed 7`. The gate reproduces the acd141 row (MPI 43.68) before the acd143 row is accepted. Tools: `tools/a2_asm/`, `tools/a2_p2_c3.py`, `tools/a2_p3_points.py`, `tools/a2_gate_repro.py`, `tools/acd143_h1.py`, `tools/acd143_project.py`.
4. Statewide run on OSC Cardinal: pilot, then jobs <jobid> (full run, 48 cores, tag acd143) and <jobid> (registered secant k_r step, tag acd143_c1, which feeds P1 C1, P4 and P5). Checks: `tools/a3_statewide/compare_cut.py`, `compare_gate.py`. The Cardinal launcher and engine wrappers are not in this repository (see below).
5. Ensemble and framework swap (separate pull request, directory `ensfw/`):
   ```
   cd ~/perseus_me/tracks/acd143/ensfw
   bash run_stage1.sh && bash run_stage1_c3sub.sh      # ensemble stage 1 (tags a, s)
   bash run_p3.sh <tag> <seed>                         # P3 for the ensemble rows, tags a and s
   bash run_gate_imf.sh                                # framework gate (old engine)
   bash run_swap_imf.sh                                # swap acd143 in (modes a143, a143add)
   bash run_second_imf.sh                              # second path
   python tools/assemble_ens.py                        # writes ensfw/out/assemble (copied to results/ensemble_framework)
   ```

## Aggregate results

Source files are in `results/`. Intervals are 95 percent.

| Item | Value | File |
|---|---|---|
| MPI registered (acd143 A0, common basis) | 70.46 (67.92 to 72.82) | results/maine/a2_pillars_a.csv and docs/AMENDMENT_A2 |
| MPI cut-plot (C5 net) view | 70.06 (67.05 to 72.06) | docs/AMENDMENT_A2 |
| MPI by-domain view | 66.35 | docs/AMENDMENT_A2 |
| Pillars P1 / P2 / P3 / P4 / P5 | 37.79 / 81.73 / 86.61 / 100 / 69.74 | results/maine/a2_pillars_a.csv |
| Maine C2 net growth ratio (3,636 hold-out pairs) | 0.638 (0.614 to 0.664) | results/maine/a143_c2_ratios.csv |
| Maine C5 net growth ratio (1,287 treated pairs) | 1.008 (0.949 to 1.072) | results/maine/a143_c5_ratios.csv |
| Ensemble E3 with acd143 vs old E3 | 81.19 (78.18 to 83.47) vs 83.18 | results/ensemble_framework/ensemble_rows.csv |
| Framework (IMF2 V1) forecast, 14.3 | 80.23 | results/ensemble_framework/ranking_new.csv |
| Framework observed-input row (listed as "oracle") | 85.20 | results/ensemble_framework/ranking_new.csv |

NH and VT distance scores (S, mean absolute log of the statewide ratio, lower is closer; sensitivity only, outside the Maine calibration domain). From `results/nhvt/nhvt_scores.csv`:

| State, view | acd143 A0 | registered fvs default |
|---|---|---|
| NH C2 (1,383 pairs) | 0.405 (0.363 to 0.447) | 0.491 |
| NH C5 (176 pairs) | 0.406 (0.248 to 0.560) | 0.433 |
| VT C2 (1,188 pairs) | 0.371 (0.320 to 0.424) | 0.664 |
| VT C5 (177 pairs) | 0.284 (0.068 to 0.481) | 0.754 |

## Caveats

- 14.3 is AcadianGY 12.5.1 plus switches; the thin.year cut term is active in the statewide harvest scenarios (D13). The 26.78 point MPI gain over acd141 is the whole package (baseline, treatment and inputs); effects of D13 and D20 are not isolated because no CUT=0 statewide run exists.
- P4 is saturated at 100 for both engines and carries no information.
- Intervals cover P1, P2, P5 and C5 sampling only; P3 and P4 have no interval. The ensemble interval is as reported in `ensemble_rows.csv`.
- The acd141 P1 of 0 is a floor clip (14.1), so the P1 gain is a lower bound.
- Row s (seed 7) is a label permutation null for P3 and a label shuffle for P4, not a row-order shuffle (D24).
- NH and VT use fuzzed public positions and are sensitivities, not evaluations.

## Not in this repository

Amendments A1 and A3 and `DEVIATIONS` entries that cite them are referenced but A1 and A3 are withheld, as are the Cardinal launcher and wrappers (`tools/a3_statewide/a143_run.sh`, `acd_engine.py`, `engine143.yaml`, `mk143.py`, `run_treelist143.py` and its diff, `verify_full.py`), `run/h1_cfg.yaml` and the ESI staging script. These contain cluster account paths, an inventory path outside the track, or coordinate-field name lists, and need a reviewed, path-parameterised version before release. Plot-level and pair-level files, parquets, maps keyed by plot, and all restricted folders are never pushed.

## Update 4 Dec 2026: reproducibility layer
Amendments A1 and A3, `run/h1_cfg.yaml.tmpl`, the statewide launcher and wrappers (`tools/a3_statewide/`) and the ESI staging script are now in this repository as path-parameterised copies (header comments hold the original md5). The driver, data contract, environment pins and the public-coordinate site-map path are in `../../reproduce/`; start with `reproduce/README.md` and `reproduce/DATA.md`. The statement above that these files are withheld is superseded.
