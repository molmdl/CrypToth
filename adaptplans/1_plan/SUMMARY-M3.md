# SUMMARY-M3 — `pyffscore/` (ID features → FF scores per hotspot)

*Execution summary for `adaptplans/1_plan/M3-PLAN.md`, 2026-12-17.
Binding context: `DECISIONS.md`, `PLAN-REPORT.md`, `EXPLORE-REPORT.md`
§§5/8.4, `CrypToth.ipynb` cell 29.  All paths are repo-relative
(DECISIONS path hygiene).  M2 was built concurrently; no M2 path was
touched.*

## 1. Outcome

M3 is complete and green.  `pyffscore` implements the fixture-first FF
stage: `|ID| >= 5` retention (boundary inclusive), expansion of retained
feature rows to residues, per-residue mean |ID|, hotspot join with
Count / Ave.Score / Cor.Score, and the multi-run Tot.Count outlier rule
with the final `ff_score_notebook_rule` average.  All handoff tables
(id_features, id_residues, hotspot_residues, ff_scores) go through the
M1 `adapted/common/io.py` validators/writers; the only M3-local CSV is
the final averaged table, because the frozen `ff_scores` schema has no
`ff_score_notebook_rule` field.  12 stdlib-`unittest` tests pass, both
CLI modes run end-to-end, and provenance JSON is written last with the
retention value, multi-run rule label and the required
"documented-approximation (Estimate-Average-Scores.R missing upstream)"
note.  No installs, deletions, commits, or edits to `adapted/common/*`.

## 2. Files created

### Source

```
adapted/pyffscore/__init__.py     # constants import/fallback, rule labels
adapted/pyffscore/join.py         # retention, residue expansion, per-residue |ID|
adapted/pyffscore/scores.py       # Count / Ave.Score / Cor.Score + ff_scores writer
adapted/pyffscore/multirun.py     # Tot.Count outlier rule + final average
adapted/pyffscore/run.py          # CLI: scoring and --ff-scores-csvs modes
```

### Tests

```
adapted/tests/test_pyff.py        # 12 tests (the only M3 test file)
```

### Generated artifacts (gitignored `adapted/out/`)

```
adapted/out/pyff/demo_score/      # fixture Task-1 CLI run
    ff_scores.csv  params_pyffscore.json  pyffscore.log
adapted/out/pyff/demo_multirun/   # fixture Task-2 CLI run
    ff_scores_averaged.csv  multirun_run_stats.csv
    params_pyffscore.json  pyffscore.log
adapted/out/pyff/tests/           # test-written fixtures/CSVs
```

`ID_RETENTION_MIN = 5.0` and `MULTIRUN_SD_DROP = 1.0` were verified on
import from `adapted.common.constants` (orchestrator-added); the local
fallback in `pyffscore/__init__.py` exists but was **not** triggered
(`LOCAL_CONSTANT_FALLBACK = False`).

## 3. Hand-computed fixture rationale

### 3.1 Task 1 — retention, double counting, zero-count hotspot

`id_features.csv` (all `case=lig1`):

| pair_id | id_score | id_residues rows | retained? |
|---|---|---|---|
| 1 | +6.0 | 10, 11, 12 | yes |
| 2 | −8.0 | 11, 13 | yes |
| 3 | +4.9 | 12, 20 | **no** (4.9 < 5) |
| 4 | −5.0 | 20, 21 | **yes** (boundary `|ID| == 5.0`) |

Retention: 3 of 4 rows kept, 1 dropped.  Expansion gives 7
(feature-row, residue) incidences.  Per-residue statistics:

| resid | retained rows containing it | per-residue mean \|ID\| |
|---|---|---|
| 10 | 1 (pair 1) | 6.0 |
| 11 | **2** (pairs 1, 2) | (6+8)/2 = **7.0** |
| 12 | 1 (pair 1; pair 3 dropped) | 6.0 |
| 13 | 1 (pair 2) | 8.0 |
| 20 | 1 (pair 4) | 5.0 |
| 21 | 1 (pair 4) | 5.0 |

Hotspots (`hotspot_residues.csv`):

| spot | patch residues | N_residues | counted residues | Count | Ave.Score | Cor.Score |
|---|---|---|---|---|---|---|
| 1 | 10,11,12,13 | 4 | all 4 | 1+2+1+1 = **5** | (6+7+6+8)/4 = **6.75** | 5×6.75/4 = **8.4375** |
| 2 | 20,21 | 2 | both | 1+1 = **2** | (5+5)/2 = **5.0** | 2×5/2 = **5.0** |
| 3 | 30,31 | 2 | none | **0** | **0.0** | **0.0** (explicit log line, no NaN) |

Residue 11 is the double-count check; spot 3 is the zero-count check;
pair 4 is the inclusive-boundary check.  Unknown-column CSVs are
rejected by the shared validators, so the joins are schema-safe.

### 3.2 Task 2 — 5 runs, one planted outlier

Per-run `ff_scores.csv` rows (Count / Cor.Score shown; Ave.Score is
irrelevant to the averaging rule):

| run | spot 1 Count / Cor | spot 2 Count / Cor | spot 3 Count / Cor | Tot.Count |
|---|---|---|---|---|
| r1 | 5 / 8.4375 | 2 / 5.0 | 0 / 0 | 7 |
| r2 | 5 / 9.0 | 2 / 6.0 | 0 / 0 | 7 |
| r3 | 5 / 7.0 | 2 / 4.0 | 0 / 0 | 7 |
| r4 | 5 / 8.0 | 2 / 5.5 | 0 / 0 | 7 |
| r5 | 20 / 2.0 | 10 / 1.0 | 0 / 0 | **30** |

Mean-of-means = (7+7+7+7+30)/5 = **11.6**.  Deviations = 4.6, 4.6, 4.6,
4.6, 18.4.  Sum of squared deviations = 4×21.16 + 338.56 = 423.20;
sample variance (ddof=1) = 105.80; **SD = 10.2859126965**.  Only r5
has |deviation| > 1.0×SD (18.4 > 10.2859), so r5 is excluded and the
final per-hotspot FF is the mean of r1–r4 Cor.Score:

| spot | retained-run Cor.Score values | `ff_score_notebook_rule` |
|---|---|---|
| 1 | 8.4375, 9.0, 7.0, 8.0 | 32.4375/4 = **8.109375** |
| 2 | 5.0, 6.0, 4.0, 5.5 | 20.5/4 = **5.125** |
| 3 | 0, 0, 0, 0 | **0.0** |

A separate 1-run fixture (no `run` column) is labelled `run1`, gets
SD = 0, no outlier, and passes its Cor.Score through unchanged
(`ff_score_notebook_rule == cor_score`).  A 3-run all-equal Tot.Count
fixture checks the strict `>` threshold (SD = 0, no drops).

## 4. Formulas as implemented (with sources)

* **Retention** — keep `abs(id_score) >= ID_RETENTION_MIN` (inclusive);
  source: EXPLORE-REPORT §5 + M3-PLAN Task 1.  `admitted` is not used as
  a filter (M3-PLAN specifies |ID| only; see open items).
* **Per-residue |ID|** — arithmetic mean of |ID| over retained feature
  rows touching the residue; source: EXPLORE-REPORT §5.
* **Count** — Σ over the hotspot's counted residues of the number of
  retained feature rows containing that residue; source: EXPLORE-REPORT
  §5 + M3-PLAN Task 1.
* **Ave.Score** — unweighted mean of per-residue mean |ID| over counted
  residues; source: M3-PLAN Task 1 / EXPLORE-REPORT §5 (see the R
  cross-check note below).
* **Cor.Score** — `Count × Ave.Score / N_residues(hotspot)`; source:
  EXPLORE-REPORT §5 + M3-PLAN Task 1.
* **Multi-run rule** — run statistic = Tot.Count = Σ Count within a run;
  mean-of-means and sample SD (ddof=1) over run Tot.Counts; drop runs
  with `|Tot.Count − mean| > MULTIRUN_SD_DROP × SD` (strict); final
  per-hotspot FF = mean of retained runs' Cor.Score; source:
  `CrypToth.ipynb` cells 28–29 + M3-PLAN Task 2.  Output column
  `ff_score_notebook_rule`, provenance note
  `documented-approximation (Estimate-Average-Scores.R missing upstream)`.

### D-6 / `PU-Change-Point.R` path

**No R→Python port was needed or exercised.**  The formulas above were
implemented clean-room from EXPLORE-REPORT §5 and M3-PLAN; the notebook
cell-29 text fully pins the outlier rule.  The R file was opened
read-only as a semantic cross-check only (no code copied, so no
AGPL-3.0 derivative header is triggered).  One semantic difference was
found and is recorded for M4: the original R computes spot-level
Ave.Score as a **Count-weighted** mean of per-residue means
(`Σ Count_r × Ave_r / Tot.Count`), whereas M3-PLAN/EXPLORE-REPORT §5
specify the **unweighted** mean over counted residues.  The plan text
was implemented; switch only as an explicit M4 fidelity decision (and
update the hand-computed fixtures if so).

## 5. Verification

Test recipe (stdlib `unittest` only, pattern-restricted per the
concurrent-execution instruction):

```
python -m unittest discover -s adapted/tests -p 'test_pyff*.py' -v
```

**Result: 12 tests, all green** (constants; retention boundary; residue
means/double count; hand-computed Count/Ave/Cor; zero-count log line;
schema rejection; ff_scores round-trip with `run`; 5-run outlier
exclusion; grouping by run within one file; 1-run pass-through; strict
threshold/zero-SD; both CLI modes + provenance).

CLI smoke runs (fixture inputs):

```
python -m adapted.pyffscore.run \
    --id-features-csv adapted/out/pyff/tests/task1_inputs/id_features.csv \
    --id-residues-csv adapted/out/pyff/tests/task1_inputs/id_residues.csv \
    --hotspot-residues-csv adapted/out/pyff/tests/task1_inputs/hotspot_residues.csv \
    --run demo_t0 --out adapted/out/pyff/demo_score

python -m adapted.pyffscore.run \
    --ff-scores-csvs adapted/out/pyff/tests/multirun_inputs/ff_scores_r1.csv \
      adapted/out/pyff/tests/multirun_inputs/ff_scores_r2.csv \
      adapted/out/pyff/tests/multirun_inputs/ff_scores_r3.csv \
      adapted/out/pyff/tests/multirun_inputs/ff_scores_r4.csv \
      adapted/out/pyff/tests/multirun_inputs/ff_scores_r5.csv \
    --out adapted/out/pyff/demo_multirun
```

Outputs match the hand-computed tables above.  `params_pyffscore.json`
contains `constants.ID_RETENTION_MIN = 5.0`,
`constants.MULTIRUN_SD_DROP = 1.0`, `ff_rule.multirun_rule_label =
"ff_score_notebook_rule"`, the documented-approximation note, per-run
Tot.Count/deviation/retained flags, and retained/dropped run lists.

## 6. Deviations / open items for M4

1. **D-8 ID-scale verification is the main open gate.**  Retention uses
   the paper's `|ID| >= 5.0` on our LOWESS-smoothed ID scale; M4 must
   re-verify/calibrate on pilot data.  The CLI exposes
   `--id-retention-min` for that calibration; provenance records the
   value used.
2. **Real-data join is M4.**  M3 is fixture-only.  M4 supplies real
   `id_features.csv` + `id_residues.csv` (M2) and
   `hotspot_residues.csv` (M1), with one scoring run per probe/run label.
3. **`admitted` filter question.**  The schema carries `admitted`, but
   M3-PLAN specifies |ID| retention only, so it is not filtered.  The
   original FF consumed admitted Pickup-Variation-Data; M4 should decide
   whether to pre-filter `id_features` to `admitted=true` (no code change
   needed — pass a filtered CSV) or keep the plan semantics.
4. **Ave.Score semantics** (above): unweighted per plan; original R is
   Count-weighted.  Relevant only if exact oracle parity is pursued.
5. **Interpretation choices documented in code/provenance:** Tot.Count
   is Σ per-hotspot Count within a run (M3-PLAN wording); sample SD
   (ddof=1) over run Tot.Counts; strict `>` drop; single-run SD = 0 and
   pass-through; spots missing from a retained run are averaged over
   retained runs that contain them, and a spot present only in dropped
   runs is emitted as 0.0 with a warning (never NaN).
6. **M3-local averaged CSV.**  `ff_scores_averaged.csv` has columns
   `spot_id, ff_score_notebook_rule` and is written with stdlib `csv`
   because the frozen shared `ff_scores` schema cannot carry the rule
   column.  If M4 wants it schema-validated, the orchestrator must add
   the optional field to `adapted/common/io.py` (M3 did not edit it).
   `multirun_run_stats.csv` is a diagnostic sidecar.
7. **Multi-run grouping:** inputs may be one file per run or one file
   with a `run` column; files without `run` are treated as one run
   labelled `run<N>` by position (no data values are parsed from
   filenames, D-10).  Duplicate `(run, spot_id)` rows across inputs are
   rejected.

## 7. Compliance

* No installs, `sudo`, deletions by any mechanism, or modifications to
  `cosmdanalyzer/`, `DAIS/`, `source/`, `CrypToth.ipynb`,
  `Input and Setting Files/`, `tmp/`, `adapted/common/*`,
  `adapted/pyhotspot/*`, `adapted/pydais/*`, `adapted/weighting/`,
  `adapted/pilot/`, `.gitignore`, or other stage docs.
* No git commits; all changes remain in the working tree.
* Clean-room implementation from EXPLORE-REPORT §5 + M3-PLAN + notebook
  cell 29; no AGPL text copied; Koseki 2025
  (doi:10.1021/acs.jcim.4c02111) and the DAIS paper
  (doi:10.1016/j.csbj.2023.05.009) cited in every public module
  docstring.  D-8 deviation (LOWESS-smoothed ID scale affects the
  retention threshold) is carried in docstrings and provenance.