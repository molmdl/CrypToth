# M4-PLAN — Pilot integration + validation (BRD4 lig1, lig8 robustness, oracle review)

*Module plan of `adaptplans/1_plan/`. Binding context: `DECISIONS.md` (D-1/2/4/8/13),
`DATA-INVENTORY.md` §4 checklist. Needs: M1 + M2 + M3 complete.*
*Wave 3. THIS PLAN CONTAINS USER CHECKPOINTS (pauses execution).*

## Objective

Prove the adapted pipeline end-to-end on the user's real data — occupancy grid →
hotspots → ID machinery → FF table — and close the fidelity loop against the 2AM9 oracle.
Decide the D-8 calibration constants empirically and record them. No water controls, no
t1 repeats yet (D-2): the DAIS arm here is a **machinery/pseudo-null validation**, and the
plan says so everywhere (never presented as method-level case-vs-control validation).

## Tasks

### Task 1 — derive the mode-A occupancy threshold on lig1 (D-8)
**Files:** `adapted/pilot/{__init__.py,run_pilot.py}` (sweep part), backfill `adaptplans/1_plan/DECISIONS.md` D-8
**Action:** Using M1's threshold-sweep helper on `tmp/LFS-hrex/lig1/` weighted grid: scan candidate thresholds (log grid, e.g. 0.0001 → 0.01) → cluster counts table; pick the value whose raw cluster count falls in the ≈20–30 band (author criterion, EXPLORE §4); one bracketing sensitivity value each side. Write the choice into `constants.OCC_THRESHOLD_LFS`, provenance JSON (`chosen threshold, cluster counts, sweep table`), and backfill the D-8 entry in DECISIONS (edit-in-place, dated).
**Verify:** lig1 hotspot-stage run at chosen threshold yields 20–30 raw probeset clusters (pre-merge) — the criterion itself; before/after counts recorded.
**Done:** threshold locked + documented; `run.py --trj-wrapper mode A` no longer refuses.

### Task 2 — end-to-end lig1 pilot run
**Files:** uses existing modules; outputs under `adapted/out/pilot/lig1/`
**Action:** `run_pilot.py` chain: (mode A hotspots lig1) → `pyhotspot` outputs; (pydais) two disjoint uniform 500-frame subsets `t0a`, `t0b` from lig1 (Task 1 M2 conventions) + `--pair t0a t0b` pseudo-null; (pyffscore) join with lig1 hotspot residues using the pseudo-null ID table (clearly labeled `run=machinery_null`, never as probe-vs-water results) → `ff_scores.csv`; orchestration provenance written last, single `params_pilot.json`.
**Verify:** all §4 artifacts present for lig1; pseudo-null ID summary: |ID| distribution ≈ centered near 0 (heavy-tail acceptable — record quantiles); ff table has zero-row hotspots logged, none silently dropped.
**Done:** one-command reproducible pilot run; report `pilot_lig1.md` (auto-generated summary: hotspots table + ID null quantiles + FF table + runtimes).

### Task 3 — lig8 robustness pass
**Files:** outputs under `adapted/out/pilot/lig8/`
**Action:** same chain at the SAME derived threshold; mascot checks: 50,008-frame asserts pass; timings scaled ~1.67× recorded; inflated-spot / empty-grid cases surfaced. NOT a biological comparison across probes — a robustness/length case (D-12).
**Verify:** lig8 completes; per-frame memory OK; grids plausible (nonempty voxels), cluster counts recorded.
**Done:** the pipeline is provably count-agnostic (no hardcoded 30,008 anywhere in outputs).

### Task 4 — CHECKPOINT: user reviews the mode-B oracle comparison + hotspots (blocking)
**<task type="checkpoint:human-verify">** What was built: `pyhotspot` sample-validate outputs (`adapted/out/hotspot/sample/`) + `comparison_report.md` (M1 Task 5) + lig1/lig8 APOL PDBs. How to verify: (1) open `adapted/pilot/compare_oracle.py`-generated report: how many of the oracle's 13 spots matched, at what voxel Jaccard, patch overlap, probe-membership agreement — with the D-4 3.5 Å deviation in the header; (2) PyMOL: load our sample APOL `_out.pdb` vs oracle `tmp/cosmd_out/multi/A0X/A0X_out.pdb` — spot positions should coincide within tolerance; (3) eyeball lig1 APOL PDBs vs the BRD4 structure — hotspots should sit in sensible pockets. Resume-signal: "approved" or issues (e.g., "spot 7 unmatched — diagnose radius/threshold").

### Task 5 — CHECKPOINT: pilot sign-off + extension decisions (blocking)
**<task type="checkpoint:decision">** Decide: (a) accept pilot → extend same pipeline to all 10 completed probes (ligMQO + water/t1 gates remain tracked); (b) adjust calibration constants (D-8: threshold, ID retention after seeing real ID scale) then rerun; (c) proceed toward M5 weighting variant. DECISIONS log updated with user answers; execution continues e.g. `i will sym link` for t1/water when they exist.

## Verification (module-level)

1. `adapted/out/pilot/lig1/` + `lig8/` complete; reproducing the chain gives identical provenance inputs.
2. Both checkpoints passed in-session (user-approved signal) recorded in SUMMARY.
3. D-8 constants backfilled + dated in DECISIONS.md.

## Output

`adaptplans/1_plan/SUMMARY-M4.md` (pilot results summary + user-decision record). No commit until requested.
