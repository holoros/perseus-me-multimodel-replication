# PERSEUS-ME acd143: FVS-ACD proposed 14.3 row for Maine (NH and VT sensitivity), pre-registration

Filed 2026-12-03 before any acd143 pair run was scored (only a 20 pair smoke per set, run to check the plumbing; no score computed).
Writes only tracks/acd143/ and me_state/acd143/. No FIA true coordinates are read or written here; per stand inputs are
the existing acd142 maps keyed by PLT_CN, which stay under me_state/acd142/restricted (mode 700) and are not copied into any output.

## 1. Model and facts established before filing
- Source: holoros/fvs-acd mirror ~/repos-mirror/fvs-acd, branch origin/production/14.3-f53216b, head 15ae825 (15ae8256cde5b5267141756b2f6315f62e085f27).
  Extracted with git show to tracks/acd143/engine/: AcadianGY.R md5 b137017bd29697712dff17a5423e9026, customRun_fvsRunAcadian.R md5 98ac0751e277fd79f213cd8e2e8e35c4 (both match the stated md5s).
- This is production AcadianGY 12.5.1 plus the proposed 14.3 switches, NOT the 14.1 stack: no linked L2 mortality, no 14.0.4 BAI target,
  no L and T terms, no ddbh.standcon. The acd143 row is therefore a different baseline than acd141; change versus acd141 mixes both.
- make_ops switches (all default FALSE/NA): use.treemort.v143, use.treemort.v143.cut, use.dg.v143, use.dht.v143, treemort.v143.lref (default log 5), sdimax.brms, eco.l3, juris.
- Crown ratio switch: none exists in make_ops of this file (grep: no crown or cr switch). Not applicable; recorded as not part of 14.3 here.
- make_stand() has no esi argument in this file; stand$esi must be set after the call or dg and dht v143 silently fall back (is.finite test). The wrapper sets it.
- dg v143 also takes juris (ops$juris), set to ME. The hazard eco term knows L3 3.4.3, 4.1.2, 5.1.3, 5.1.6, 5.2.3, 5.3.1, 8.1.1, 8.1.8, 8.1.9; unlisted codes (Maine 8.1.7) take 0 by the code.
- F12 check (tests/f12.sh, one synthetic stand, 5 annual steps): output differs from all switches off for every switch (outputs in tests/f12_*.csv).

## 2. Fixed configuration (primary arm A0)
All four 14.3 components on: use.treemort.v143, use.treemort.v143.cut, use.dg.v143, use.dht.v143 = TRUE.
Common to all arms: annual steps for the REMPER cycle (as acd141), use.ingrowth TRUE, ingrowth.min.dbh 5.0, ingrowth.thrshld 0 (as acd141; ingrowth.mult 2.5 and
standcon are not available in this file), caps 200 cm and 50 m, all multipliers 1.
Inputs per stand (pair), all from existing maps, no recomputation from coordinates:
- csi: csimap_{set}_sicond.csv (FIA SICOND x 0.3048 where SIBASE 50, else 14 m; the acd141 rule stated for this task). Note: the registered ME acd141 C2/C5 rows used csi 14 m; acd142 showed the csi choice moves C2 RMSE by 0.01 (1.4445 sicond vs 1.4535 csi14). Logged in DEVIATIONS.md.
- esi (m): csimap_{set}_esi.csv (column csi of that file), required by dg and dht v143.
- sdimax.brms (trees/ha at 25.4 cm): me_sdib_base.csv (acd142 sdimax track).
- eco.l3: me_pltcn_eco.csv l3.
- tst0: C2 hold, no thinning history passed (NA, so ysc undefined and the cut term is 0), same as the registered acd141 C2 run; C5 treated, tst0 = 0 (track D convention), carried as ops$thin.year = -tst0 so ysc = tst0 + annual step index - 1.
- treemort.v143.lref = 0 (ln 1 yr, annual steps; the function documents 0 as the one-year hazard). The shipped default log 5 is run as a flagged sensitivity S3 only.
## 3. Arms
| arm | switches | lref |
|-|-|-|
| A0 primary | mort, cut, dg, dht | 0 |
| S1 mortality only | mort, cut | 0 |
| S2 dg and dht only | dg, dht | 0 |
| S3 default lref | mort, cut, dg, dht | ln 5 |
Frames: C2 hold pairs (3,790) and C5 treated pairs (1,287), as the acd142 maps. Row convention of the registered runners (run_r1.py copy, tools/run_r143.py).
NH and VT: no ESI map and no brms SDImax or L3 map exist for those states in me_state; the 14.3 inputs are therefore not evaluable and no NH/VT value is claimed (sensitivity reported as not evaluable) unless found later and logged.
## 4. Scoring
Frozen scorers, not edited: tracks/multistate/tools/multistate/ms_score_x.py md5 f775cf4710c06f1673489d53424a7675 (the brief gave 25bf7b51..., which is ms_score.py md5 25bf7b515c067c4ba13debe717b21b0a; ms_score_x.py was changed 2026-11-13, previous copy md5 276b71ca...), tools/v23_D/score_c5.py md5 4a210c32e840558ad12ecaae522559a8, ncasi rc_core.py md5 aaa3d9048af4a2c30cbd60e0cb8ea771, ms_scorecard.py md5 f217686f457acdc83a163b202bb4afb7.
Bootstrap: plot-location cluster, 1,000 draws, seed 20261103. Join by explicit pair id. Row shuffle test (seed 7) must change the score. Two headline numbers recomputed by an independent code path.
MPI is claimed only if C2, C5, P2 (hindcast), P3 (Bakuzis) and C1 all run through the acd141 mechanism; otherwise only the pillars that ran are reported and the MPI is reported as not computed.
P3: Bakuzis run as the harness does, flags reported, no constant tuned (F16).
Deviations are logged in tracks/acd143/DEVIATIONS.md.
