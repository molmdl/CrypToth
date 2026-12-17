# M5-PLAN — WHAM weight-aware extension (post-pilot, labeled methodological contribution)

*Module plan of `adaptplans/1_plan/`. Binding context: `DECISIONS.md` (D-5: uniform
mirror first; this module = the deferred labeled extension), `EXPLORE-REPORT.md` §6
(weight-entry options 2–3; option 1 — grids — is inherent to mode A from day one).*
*Wave 4. GATE: starts ONLY after M4 Task 5 sign-off. Optional by design.*

## Objective

Extend the weight-aware principle beyond the grid (grids are ALREADY WHAM-weighted — see
M1 Task 6): bring per-frame weights into (a) DAIS frame subsampling and (b) the FF
counting, as a clearly-labeled methodological variant — **never replacing** the
uniform-mirror numbers; both variants are output side-by-side with divergence stats.

## Tasks

### Task 1 — weight-aware frame subsampling
**Files:** `adapted/weighting/{__init__.py,subsample.py}`, `adapted/tests/test_weighting.py`
**Action:** Stratified deterministic subsampling of merged HREX stream frames to ≤ `N_ARM_FRAMES` with WHAM weights respected: partition frames into N equal-weight strata (cumulative weight quantiles) and draw the frame closest to each stratum's weight-centroid (seeded; identical inputs → identical picks). Report + store effective sample size (ESS = (Σw)²/Σw²) per arm in provenance. Constant `SUBSAMPLE_MODE = {'uniform', 'weighted'}` plumbed through `pydais/run.py`.
**Verify:** pytest: degenerate uniform weights (1/N) → uniform picks identical to M2's; peaked synthetic weights → high-weight strata picked more densely and picks outside top-weights still present; determinism rerun hash.
**Done:** `run.py --subsample weighted` produces a valid arm npz annotated with ESS.

### Task 2 — weighted FF counting variant
**Files:** `adapted/weighting/weighted_ff.py`, extends `adapted/pyffscore/run.py`
**Action:** Weighted variant of the residue-level statistics: every retained (feature, residue) hit carries the frame-weight context of its arm (mean weight of frames whose feature-set includes that residue) used as a multiplicative weight in Count/Ave aggregation — the formula delta documented in the module docstring and provenance as OUR contribution (deviation from Koseki 2025 Eq(2), cited). Output column set `ff_score_weighted` alongside `ff_score_notebook_rule`; never overwrite uniform outputs.
**Verify:** pytest: uniform weights → weighted numbers equal uniform numbers bit-for-bit on fixtures; nonuniform fixture hand-computed.
**Done:** both variants flow through multirun averaging unchanged (rule identical, column-parameterized).

### Task 3 — divergence report (pilot lig1 + lig8)
**Files:** `adapted/weighting/report.py`
**Action:** Run both variants on the pilot systems; emit `uniform_vs_weighted.md`: FF score deltas per hotspot, rank-shift table, ESS summary, and an explicit statement of which one is the methodological extension (also `provenance.variant` labels). Decision on any standard deviation Settings → user checkpoint (weak gate: glance + ack).
**Verify:** report exists side-by-side with both CSVs share unchanged technique.
**Done:** uniform-vs-weighted comparison reproducibly generated for the pilot proteins; written up in SUMMARY-M5 with the "when to trust which" recommendation.

## Verification (module-level)

1. `python -m pytest adapted/tests/` green in total.
2. Uniform invariance property documented + tested (the key safety of the extension).

## Output

`adaptplans/1_plan/SUMMARY-M5.md`. No commit until requested.
