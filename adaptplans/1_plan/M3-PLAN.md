# M3-PLAN — `pyffscore/` (ID features → FF scores per hotspot)

*Module plan of `adaptplans/1_plan/`. Binding context: `DECISIONS.md` (D-5/6/8/10),
`PLAN-REPORT.md` §4. Method spec: `../0_explore/EXPLORE-REPORT.md` §5 (FF paragraph) + §8.4.*
*Wave 1–2 (fixture-first, parallel to M1/M2; integration only in M4). Depends on: M1 Task 1 (`common/io` schemas).*

## Objective

Pure-tabular stage: retain strong ID change-points (|ID| ≥ 5), per-residue mean |ID|,
join to hotspot patch residues, produce per-hotspot **Count / Ave.Score / Cor.Score**,
and the multi-run averaging with the >1-SD outlier rule. Develops entirely on synthetic
fixtures (hand-computed expected values); consumes real `id_features.csv` +
`id_residues.csv` + `hotspot_residues.csv` first in M4.

**Constants:**

```python
ID_RETENTION_MIN = 5.0   # paper value; SCALE TO RE-VERIFY on pilot (DECISIONS D-8)
MULTIRUN_SD_DROP = 1.0   # drop runs whose Tot.Count deviates > 1 SD from mean-of-means
```

## Tasks

### Task 1 — retention + residue aggregation + hotspot join
**Files:** `adapted/pyffscore/{__init__,join.py,scores.py}`, `adapted/tests/test_pyff.py`
**Action:** `join.py`: read `id_features.csv`; keep rows `abs(id_score) >= ID_RETENTION_MIN` (retention set — count + dropped-count logged); expand rows to residues via `id_residues.csv`; per-residue mean |ID| across retained features touching it. `scores.py`: join residue table to `hotspot_residues.csv`; per hotspot: **Count** = Σ over its counted residues of (number of retained feature rows containing that residue); **Ave.Score** = mean |ID| over counted residues; **Cor.Score** = Count × Ave.Score / N_residues(hotspot). All via pandas; write `ff_scores.csv` (§4 schema + `run` column) via common/io. No file-sourced magic numbers anywhere (D-10).
**Verify:** pytest: fixture tables with hand-computed Count/Ave/Cor for 3 hotspots; boundary: residue in two features counts twice; hotspot with zero counted residues → zeros + log line (not NaN).
**Done:** fixture tests green; joins declared schema-safe (validators reject unknown columns).

### Task 2 — multi-run averaging (notebook rule, documented approximation)
**Files:** `adapted/pyffscore/multirun.py`, extend `adapted/tests/test_pyff.py`
**Action:** Per probe: group `ff_scores.csv` by run. Run statistic = Tot.Count (Σ Count per run). Mean-of-means; **drop runs whose Tot.Count deviates > `MULTIRUN_SD_DROP` SD** from the mean-of-means; final FF score per hotspot = average of retained runs' Cor.Score. **Provenance rule:** the exact final formula is defined only in the missing `Estimate-Average-Scores.R`; implement per CrypToth.ipynb cell 29 text (HANDOFF/HANDOFF §M3) and label the output column `ff_score_notebook_rule` + a provenance note "documented-approximation". If ambiguity remains at execution, consult `CrypToth.ipynb` cell 29 + `source/FF-score_calculator/PU-Change-Point.R` under the D-6 R-port exception (record it).
**Verify:** pytest: 5-run fixture, one outlier run → excluded; averages recomputed by hand; 1-run input → passes through unchanged (no averaging errors).
**Done:** `pyffscore/run.py` CLI: `--ff-scores-csvs a.csv b.csv ...` → averaged table; fixtures green.

## Verification (module-level)

1. `python -m pytest adapted/tests/test_pyff.py` green.
2. Every numeric constant referenced from `constants.py`; provenance JSON includes retention value + multi-run rule label.

## Output

`adaptplans/1_plan/SUMMARY-M3.md`. No commit until requested.
