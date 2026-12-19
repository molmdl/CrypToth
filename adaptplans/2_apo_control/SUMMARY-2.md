# SUMMARY-2 — Stage 2: apo control + REAL case-vs-control (weighted primary, all 10 probes)

*Executed 2026-12-19 against `2-PLAN.md` T1-T7.  Binding context:
`AGENTS.md`, `adaptplans/1_plan/DECISIONS.md` (D-2 un-postpone note, D-8,
D-12, D-15 FINAL), `2-PLAN.md`, `FLOWCHARTS.md`, `REPORT-FULL.md`,
`REPORT-BRIEF.md`, and the stage-1 summaries.  All paths are
repo-relative; no installs, no deletions, no git commits.*

Method references: Koseki et al. 2025 (J. Chem. Inf. Model. 65:5567,
doi:10.1021/acs.jcim.4c02111) and the DAIS paper (Comput. Struct.
Biotechnol. J. 21:2950, doi:10.1016/j.csbj.2023.05.009).  New modules
are clean-room implementations from the method descriptions, not derived
from AGPL sources.  Registered deviations carried throughout: weighted
primary vs the unweighted published method (D-5 -> D-15 section 1),
LOWESS smoothing (D-3), 3.5 A radii (D-4), GUDHI persistence backend
(D-7), and the 8 x 1 us apo cMD control replacing the original 5 x 5 ns
WAT runs (D-2 un-postpone / D-15 section 6).

---

## 1. Outcome

Stage 2 is complete and green.  The user-provided apo cMD ensemble was
loaded as three pairwise-disjoint 500-frame arms (`apo_ctrl` offset 0,
`apo_null_a` offset 40, `apo_null_b` offset 80 at 80,008 frames), with
the construct contract verified before any pairing: 121/121 C-alpha,
resid 1-121, identical C-alpha resname sequence to lig1, 0 HETATM, and
the data-derived frame count 80,008 = 8 x 10,001 at 100.0 ps matching
the user-verified inventory.

REAL weighted-primary pairs (`ligN_w0a` vs `apo_ctrl`) exist for all 10
probes: lig1/lig8 reuse the immutable stage-1 M5 arms; the other eight
weighted case arms were built by composition
(`pick_weighted_frames(weights, 500, phase=0)`).  All 10 uniform-mirror
sidecar pairs (`ligN_t0a` vs `apo_ctrl`), the apo-vs-apo machinery null,
and six FF joins per probe (60 joins) to the 52 merged fullset hotspots
were completed.  Combined tables, rankings, quantile tables, reports and
flowcharts are filled; no `[FILL: ...]` / `[TBD by executor]` markers
remain.

**Headline:** retained-admitted sets are non-empty for 6/10 real
weighted-primary probes (lig1, lig2, lig3, lig4, lig6, lig10); lig5,
lig7, lig8 and lig9 are flagged `calibration_needed_D8`.  The
all-probes-empty condition did **not** fire, so the D-15 section 3 demux
revisit trigger is **not fired** and was not acted on.  Constants were
not touched.  The unfiltered joins are the labeled informative sidecar
(D-15 section 4), not the primary method mirror.

## 2. Files created

### Source / tests (new; no existing module source edited)

```
adapted/control/__init__.py
adapted/control/arms.py
adapted/control/pairs.py
adapted/pilot/run_real.py
adapted/tests/test_control_arms.py
adaptplans/2_apo_control/SUMMARY-2.md
```

`adapted/pilot/run_real.py` is the stage-2 orchestrator (stage
subcommands `apo-arms`, `apo-null`, `inventory`, `real`, `sidecar`, `ff`,
`rerun-check`, `inventory-check`, `report`, `finalize`, `all`).  The
three stage-2 documents were modified only by replacing their markers.

### Generated artifacts (gitignored `adapted/out/`)

```
adapted/out/control/
    apo_construct_check.json  params_control.json  control_console.log
    apo_ctrl/ apo_null_a/ apo_null_b/
        # each: dais_frames/<system>.npz  dais_features.csv
        #       feature_atoms.npz  dais_series.npz
        #       run_fingerprint.json  params_pydais.json  pydais.log
    apo_null/
        dais_pairs.csv  id_features.csv  id_residues.csv  id_series.npz
        id_top20_positive.csv  id_top20_negative.csv  pair_report.json
        apo_null_report.md  dais_admitted/{id_features.csv,
        id_residues.csv,admitted_filter_report.json}
        params_pydais.json  pydais_pair.log

adapted/out/real/
    lig{2,3,4,5,6,7,9,10}_w0a/   # new weighted case arms (same layout)
    lig{1,8}_w0a                  # NOT created: stage-1 M5 reuse
    ligN/                         # all 10 probes
        picks.json                # 8 new-build probes; lig1/lig8 cite
                                  # adapted/out/weighting/<lig>/picks.json
        dais_pair_real/           # real_weighted_primary
        dais_pair_uniform_sidecar/# uniform_mirror_sidecar
        ff_merged_admitted/       # primary, run=real_weighted_admitted
        ff_merged_unfiltered/     # run=real_weighted_unfiltered
        ff_uniform_sidecar_admitted/    # run=real_uniform_admitted
        ff_uniform_sidecar_unfiltered/  # run=real_uniform_unfiltered
        ff_premerge_admitted/     # run=real_weighted_admitted_premerge
        ff_premerge_unfiltered/   # run=real_weighted_unfiltered_premerge
    ff_merged/
        ff_scores_merged_by_probe.csv   # 2080 rows (10 x 2 x 2 x 52)
        ff_scores_premerge_by_probe.csv # 190 rows (95 x 2)
        ff_ranked.csv                   # 1040 rows, per-(lig,filter) rank
        ff_join_summary.csv             # 60 rows
        ff_join_summary.json            # + zero-count spot-id lists
    id_quantiles.csv                    # 42 rows
    real_summary.csv  real_summary.json # 10 probes + flags + demux trigger
    real_report.md  report_fill_values.json
    stage1_inventory.json               # 28-file SHA-256 baseline
    stage1_inventory_check.json         # all_identical=true
    rerun_check/lig3_w0a/  rerun_check.json
    test_suite_stage2.log               # 116 tests, OK
    params_real.json                    # whole-stage provenance, LAST
    real_console.log

adapted/out/tests/stage2_console/       # command transcripts
adapted/out/tests/control/              # test-owned outputs only
```

## 3. Arm layout, constants and deviations

* Null-arm design (D-15 arm-layout): two disjoint 500-subsets, not
  250+250, so the null validates exactly the 500-vs-500 geometry of the
  real pairs and matches every stage-1 arm convention.  Offsets are
  data-derived: `n_frames // (4 * N_ARM_FRAMES)` = 40 and
  `n_frames // (2 * N_ARM_FRAMES)` = 80; all three index sets were
  asserted pairwise disjoint in the driver and in unit tests.
* Weighted case arms: `pick_weighted_frames(weights, 500, phase=0.0)`;
  `load_weights` asserted `n_frames == len(weights)` and
  `|sum(weights)-1| < 1e-6` (30,008 nominal; 50,008 lig8).  ESS is
  recorded per arm in `params_pydais.json` / `picks.json`.
* Constants are unchanged and were never edited:
  `ID_RETENTION_MIN = 5.0`, `ADMIT_GATE = 0.05`,
  `MULTIRUN_SD_DROP = 1.0`, `N_ARM_FRAMES = 500`, all M2 constants and
  `OCC_THRESHOLD_LFS`.  The contingency protocol is report-and-flag
  only; no constant was silently retuned.
* FF joins use `adapted.pyffscore.run.run_scoring` in process with the
  named constants.  The 52 merged fullset spots are the paper-faithful
  U-spots (D-15 section 7); per-lig pre-merge joins are labeled
  sidecars.  Zero-count spots are emitted (Count=Ave=Cor=0) and logged,
  never dropped.
* Deviations are restated in every new module docstring and in
  `REPORT-FULL.md` section 4: weighted-primary/uniform-control
  asymmetry (each arm represents its own system's ensemble), apo cMD
  control substitution, LOWESS, 3.5 A radii, GUDHI vertex-set location
  proxy, observed-range ID grid, arctan2 fix, unweighted Ave.Score, and
  no multi-run averaging yet (single t0 case stream; not presented as
  multi-run FF).

## 4. Verification

### Commands and results

```
PYTHONPATH=tmp/gudhi_pkg python -m unittest discover -s adapted/tests \
    -p 'test_control*.py' -v
# 12 tests, OK

PYTHONPATH=tmp/gudhi_pkg python -m unittest discover -s adapted/tests \
    -p 'test_*.py' -v 2>&1 | tee adapted/out/real/test_suite_stage2.log
# Ran 116 tests (104 pre-existing + 12 new), OK

PYTHONPATH=tmp/gudhi_pkg python -u -m adapted.pilot.run_real --stage apo-arms
# apo_construct_check: 121/121, resid 1-121, same resnames/resids,
# 0 HETATM, 80,008 frames, matches_inventory=true; 3 arms built

PYTHONPATH=tmp/gudhi_pkg python -u -m adapted.pilot.run_real --stage apo-null
# 89 anchors, 38 matched/scored, 30 admitted, 51 skipped;
# retained admitted 0 / unfiltered 7; apo_null_report.md written

PYTHONPATH=tmp/gudhi_pkg python -u -m adapted.pilot.run_real --stage inventory
# 28 files hashed -> stage1_inventory.json

PYTHONPATH=tmp/gudhi_pkg python -u -m adapted.pilot.run_real --stage real
# 10/10 pairs; lig1/lig8 case_arm_origin=stage1_m5_reuse;
# 8 new weighted arms case_arm_origin=stage2_build

PYTHONPATH=tmp/gudhi_pkg python -u -m adapted.pilot.run_real --stage sidecar
# 10/10 pairs, comparison=uniform_mirror_sidecar, weighted_primary=false

PYTHONPATH=tmp/gudhi_pkg python -u -m adapted.pilot.run_real --stage ff
# 2080 merged long rows; 190 premerge rows; 1040 ranked rows;
# 60 join-summary rows; 520/520 primary merged rows (10 x 52)

PYTHONPATH=tmp/gudhi_pkg python -u -m adapted.pilot.run_real --stage rerun-check
# lig3_w0a identical=true; per-file all true

PYTHONPATH=tmp/gudhi_pkg python -u -m adapted.pilot.run_real --stage inventory-check
# 28/28 identical, all_identical=true

PYTHONPATH=tmp/gudhi_pkg python -u -m adapted.pilot.run_real --stage report --quiet
# 42 quantile rows; zero markers remain in the three documents

PYTHONPATH=tmp/gudhi_pkg python -u -m adapted.pilot.run_real --stage finalize
# params_real.json written last; test_suite 116/OK recorded
```

### Determinism and immutability

`adapted/out/real/rerun_check.json`: `identical=true` for the lig3_w0a
rebuild; `dais_frames`, `dais_features`, `feature_atoms`, `dais_series`
all true (source and rebuild fingerprint SHA-256 recorded).
`stage1_inventory_check.json`: `all_identical=true` over the 28 reused
stage-1 inputs (2 M5 arms x 2 files + 10 uniform arms x 1 file + 4
fullset tables + 10 per-lig pre-merge residue tables).

### Spot-checks of filled numbers against artifacts (T6)

1. `id_quantiles.csv` lig4 `real_weighted_primary` admitted `q100` =
   7.119219787342551, matching the max admitted |ID| in
   `adapted/out/real/lig4/dais_pair_real/pair_report.json`.
2. `id_quantiles.csv` lig5 real retained-admitted = 0, matching
   `real_summary.json` and the `calibration_needed_D8` flag.
3. `ff_ranked.csv` lig4 spot 51 admitted Cor.Score = 0.5665984031079825
   (rank 1) and lig7 spot 1 unfiltered Cor.Score = 3.196095372207951
   (rank 1), matching the report/flowchart headline top-3 values.

### Runtime (121 C-alpha; measured in this run)

| Arm | PH wall s | Features | Anchor series |
|---|---:|---:|---:|
| apo_ctrl | 20.41 | 44,146 | 87 |
| apo_null_a | 25.18 | 44,296 | 89 |
| apo_null_b | 25.31 | 44,185 | 83 |
| lig2_w0a | 22.86 | 42,690 | 87 |
| lig3_w0a | 19.54 | 41,523 | 82 |
| lig4_w0a | 21.24 | 42,718 | 82 |
| lig5_w0a | 21.56 | 42,573 | 89 |
| lig6_w0a | 22.02 | 42,035 | 86 |
| lig7_w0a | 23.56 | 42,275 | 82 |
| lig9_w0a | 21.41 | 41,875 | 77 |
| lig10_w0a | 22.86 | 41,135 | 90 |

Pairs and FF joins are sub-second to ~1 s each; the full T1-T6 sequence
plus T7 checks completed in a few minutes, well inside the 15-minute
budget.

## 5. REAL weighted-primary results (headline)

Retention is `|ID| >= 5.0` on `id_features`; the admitted pre-filter is
the M4-semantics CSV copy.  `n_retained_admitted` is the primary readout;
`n_retained_unfiltered` is the informative sidecar.

| lig | case arm origin | n_scored | n_admitted | retained admitted | retained unfiltered | admitted |ID| median | admitted |ID| max | calibration |
|---|---|---:|---:|---:|---:|---:|---:|---|
| lig1 | stage1_m5_reuse | 37 | 32 | 1 | 5 | 2.49574 | 5.05144 | ok |
| lig2 | stage2_build | 34 | 30 | 1 | 4 | 1.96233 | 5.56705 | ok |
| lig3 | stage2_build | 34 | 28 | 1 | 7 | 2.68392 | 5.41592 | ok |
| lig4 | stage2_build | 33 | 28 | 2 | 5 | 2.21297 | 7.11922 | ok |
| lig5 | stage2_build | 41 | 33 | 0 | 7 | 1.66872 | 4.80356 | calibration_needed_D8 |
| lig6 | stage2_build | 30 | 23 | 1 | 8 | 2.06591 | 5.35170 | ok |
| lig7 | stage2_build | 31 | 20 | 0 | 9 | 1.66671 | 4.44741 | calibration_needed_D8 |
| lig8 | stage1_m5_reuse | 32 | 26 | 0 | 3 | 1.21951 | 4.80017 | calibration_needed_D8 |
| lig9 | stage2_build | 30 | 23 | 0 | 6 | 1.68408 | 4.52873 | calibration_needed_D8 |
| lig10 | stage2_build | 28 | 24 | 1 | 3 | 1.76284 | 5.70261 | ok |

Contingency outcome per probe: lig5, lig7, lig8 and lig9 have empty real
retained-admitted sets and are flagged `calibration_needed_D8`; their
admitted |ID| maxima are 4.80, 4.45, 4.80 and 4.53, respectively (all
below 5.0).  The other six probes retain 1-2 admitted features.  The
all-probes-empty condition is false, so `demux_revisit_trigger=false`.
Per-probe admitted + unfiltered quantile tables are in
`adapted/out/real/id_quantiles.csv` (42 rows).

### Apo-vs-apo machinery null (control data)

`apo_null_a` vs `apo_null_b`: 89 case anchors, 38 matched/scored, 30
admitted, 51 skipped/unmatched; retained admitted 0 / unfiltered 7.
NumPy-linear |ID| quantiles:

| subset | q0 | q25 | q50 | q75 | q90 | q95 | q99 | q100 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| all | 0.0405031 | 0.720765 | 1.58610 | 4.01992 | 5.49270 | 6.43709 | 6.99821 | 7.10999 |
| admitted | 0.0405031 | 0.437381 | 1.24518 | 2.04046 | 3.10604 | 4.08696 | 4.65967 | 4.86731 |

This is machinery sanity on control data: finite, sane-shaped and
deterministic.  **|ID| = 0 is the ideal, not the expectation.**  The
mechanical `calibration_needed_D8` flag appears because no admitted null
feature reaches 5.0; it is not a biological calibration claim.  The
null's unfiltered retained set has 7 features.

### FF headline (52 merged fullset spots)

| lig | nonzero FF spots admitted | total Count admitted | nonzero FF spots unfiltered | total Count unfiltered |
|---|---:|---:|---:|---:|
| lig1 | 50 | 120 | 52 | 612 |
| lig2 | 43 | 102 | 51 | 491 |
| lig3 | 38 | 99 | 49 | 783 |
| lig4 | 50 | 222 | 50 | 551 |
| lig5 | 0 | 0 | 51 | 983 |
| lig6 | 43 | 102 | 52 | 1094 |
| lig7 | 0 | 0 | 52 | 1258 |
| lig8 | 0 | 0 | 50 | 464 |
| lig9 | 0 | 0 | 48 | 643 |
| lig10 | 50 | 120 | 50 | 405 |

Top-ranked merged sites by Cor.Score (overall, across probes; full
per-(lig, filter) ranks are in `ff_ranked.csv`):

| filter | leaders |
|---|---|
| real_weighted_admitted | lig4 spot 51 = 0.566598 (rank 1); lig4 spot 36 = 0.557185 (rank 2); lig4 spot 29 = 0.514134 (rank 3) |
| real_weighted_unfiltered | lig7 spot 1 = 3.19610 (rank 1); lig7 spot 28 = 2.84359 (rank 2); lig7 spot 48 = 2.65943 (rank 3) |

The primary admitted table is sparse by scale (4 probes have no retained
admitted features), while the unfiltered sidecar is informative across
48-52 spots per probe.  It is not presented as the primary method
mirror.

## 6. Uniform-mirror sidecar contrast

The uniform sidecar (`ligN_t0a` vs `apo_ctrl`,
`comparison=uniform_mirror_sidecar`) is the published-method mirror kept
for validation traceability (D-5 history), not the headline.  Only lig3
has a non-empty retained-admitted set (1 feature); the other nine probes
are empty at the unchanged 5.0 retention (unfiltered retained counts:
lig1 2, lig2 6, lig3 7, lig4 3, lig5 5, lig6 4, lig7 4, lig8 4, lig9 5,
lig10 5).  Thus the weighted primary and the uniform mirror agree that
the admitted-ID scale is sparse, but they differ in which probes retain
an admitted feature (weighted: lig1/2/3/4/6/10; uniform: lig3 only).  No
cross-validation claim is made between them.

## 7. Label inventory (binding)

| Output | Label |
|---|---|
| Real pair reports / summaries | `comparison=real_weighted_primary`, `pseudo_null=false`, `machinery_validation=false`, `weighted_primary=true` |
| Uniform sidecar pair reports | `comparison=uniform_mirror_sidecar`, `weighted_primary=false` |
| Apo null pair report | `comparison=apo_vs_apo_machinery_null`, `pseudo_null=true`, `machinery_validation=true` |
| Merged/premerge FF `run` column | `real_weighted_admitted`, `real_weighted_unfiltered`, `real_uniform_admitted`, `real_uniform_unfiltered`, `real_weighted_admitted_premerge`, `real_weighted_unfiltered_premerge` |
| Stage-1 artifacts | frozen `machinery_null` / `machinery_null_weighted` (untouched) |

No stage-2 result is presented as multi-run FF averaging; that remains
gated on the user's t1/t2/t3 repeats.

## 8. Compliance

* No installs, no `sudo`, no deletions by any mechanism, no git commits,
  no git config changes.  Working tree only.
* `adapted/common/constants.py` and all stage-1 module sources and
  outputs were treated as immutable.  No existing source file was edited;
  stage 2 is pure composition.  Stage-1 immutability is verified by the
  28-file SHA-256 baseline and rehash (`all_identical=true`).
* GUDHI 3.13.0 was used only via `PYTHONPATH=tmp/gudhi_pkg`.  Tests are
  stdlib `unittest` only.
* Path hygiene: repo-relative paths in code, logs, provenance and docs;
  no absolute home paths or usernames written.  `tmp/LFS-hrex/`
  (including `apo/`) was read-only; fenced originals were untouched.
* `params_real.json` was written last under `adapted/out/real/` and
  records both output roots, all stages, constants, versions, git hash,
  inventory/rerun results and the 116-test suite result.
* Command transcripts are under `adapted/out/tests/stage2_console/`;
  test-owned outputs are under `adapted/out/tests/control/`.  Nothing
  was committed, nothing was deleted, and constants were not modified.