# SUMMARY-M4 — Pilot integration (Tasks 1–3) + user-checkpoint brief

*Execution summary for `adaptplans/1_plan/M4-PLAN.md` Tasks 1–3, 2026-12-17.
Binding context: `DECISIONS.md` (D-2/D-4/D-8/D-12), `DATA-INVENTORY.md`,
`PLAN-REPORT.md` §§4/6, `SUMMARY-M1.md`, `SUMMARY-M2.md`, `SUMMARY-M3.md`.
All paths are repo-relative (DECISIONS path hygiene).*

**Status: Tasks 1–3 complete and green. Tasks 4–5 are USER CHECKPOINTS and
were deliberately NOT attempted.** No biological or method-validation claim is
made anywhere: every ID/FF product is a `machinery_null` pseudo-null output
(D-2). No installs, no deletions, no commits, no module-source edits.

---

## 1. Outcome

* **D-8 threshold locked:** `OCC_THRESHOLD_LFS = 5.080166852e-05` on the lig1
  WHAM-weighted fraction grid. A 48-point log sweep (1e-5…2e-4) showed the
  author's ≈20–30 raw-cluster band **does not exist** on this normalization
  (maximum 10). The longest max-count plateau (4.617e-5…5.590e-5, 10 raw /
  10 post-merge at 4 points) was selected at its geometric midpoint; the
  deviation is documented. The value is passed per run via `--occ-threshold`;
  **`constants.py` set = POST-CHECKPOINT** (shared file untouched).
* **lig1 pilot:** 10 raw clusters → 10 hotspots (1,777 voxels; 173 patch
  residue rows) at the locked threshold; APOL PDB/PML + spots written. M2
  pseudo-null artifacts were validated and reused (no PH recomputation), and
  two FF joins were produced: primary `admitted=true` pre-filter and
  unfiltered sidecar, both `run=machinery_null`.
* **lig8 robustness:** full 50,008-frame grid + hotspot stage completed with
  explicit `n_frames == len(weights) == 50008` and `|sum-1| < 1e-6` asserts;
  10 hotspots at the same threshold; runtime 57.4 s vs lig1 34.3 s
  (**1.671×**, expected ~1.67), max RSS 415,904 KiB (0.397 GiB). Optional
  500-frame pydais lig8 arm completed in 20.4 s.
* **Tests:** 90 stdlib-`unittest` tests green (84 pre-existing + 6 new
  `test_pilot.py`).

---

## 2. Task 1 — D-8 occupancy threshold

### Sweep and choice

* Input (reused M1 artifacts): `adapted/out/hotspot/lig1/grids/lig1_OCC.dx`
  and `adapted/out/hotspot/lig1/exposure/lig1_exposure.npz` (pooled positions
  reconstructed exactly from the saved 100 exposure frames; no SASA
  recomputation).
* 48 log-spaced thresholds 1e-5…2e-4; per point: voxels above, admissible
  voxels, raw per-probe DBSCAN clusters, and post-merge hotspots
  (`merge_clusters` union-find). With one probe, raw == post-merge at every
  point (disjoint single-probe clusters).
* Artifacts: `adapted/out/pilot/lig1/threshold_sweep_refined.csv`,
  `threshold_sweep_refined.json`, `threshold_choice.json`,
  `params_threshold_sweep.json` (last).
* Count curve: 1–5 clusters below ~3e-5 (percolation), rises to the maximum
  **10** on 4.617e-5…5.590e-5, then 8–9 around 6–10e-5, 6 on
  1.20e-4…1.76e-4, 4 at 2e-4. **No 20–30 band exists** (max 10).
* Selection rule (documented deviation): longest plateau at the count maximum
  (knee of the percolation break-up), geometric midpoint.
* Locked value: **5.08016685165201e-05** → 10 raw / 10 post-merge.
  Bracketing sweep points: 4.3319e-5 (8/8) and 5.9577e-5 (8/8).

### Exact D-8 backfill written (append-only; original D-8 text unchanged)

```text
**D-8 backfill (M4 Task 1, 2026-12-17):** mode-A occupancy threshold
`OCC_THRESHOLD_LFS = 5.080166852e-05` on the lig1 WHAM-weighted fraction
grid.  Refined 48-point log sweep (1e-5...2e-4; raw per-probe and post-merge
counts): the author's ≈20–30 raw-cluster band does **not** exist on this
normalization (maximum 10 raw clusters).  Selected the knee/max-count
plateau: 4.617e-5...5.590e-5 gives 10 raw / 10 post-merge clusters at each
of 4 points; the locked value is its geometric midpoint.  Bracketing sweep
points: 4.332e-5 (8 raw / 8 post-merge) and 5.958e-5 (8 / 8).  Deviation
from the author's 20–30 criterion is documented in
`adapted/out/pilot/lig1/threshold_sweep_refined.csv` (+ `.json`,
`threshold_choice.json`).  The value is applied per run via
`--occ-threshold`; **constants.py set = POST-CHECKPOINT**.  The |ID| >= 5
retention scale is NOT finalized here: M2 pseudo-null admitted |ID| median
2.13 / max 6.24 (unfiltered median 2.24 / max 10.96); retention/admission
remains a Task-5 user-checkpoint decision (no matcher change).
```

---

## 3. Task 2 — lig1 end-to-end pilot

### 3.1 Mode-A hotspots (locked threshold)

Output root: `adapted/out/pilot/lig1/hotspot/`.

* `hotspots.csv`, `hotspot_residues.csv`, `hotspot_voxels.npz`,
  `spot_probe.csv/.toml`; APOL `lig1/lig1_out.pdb` (1,777 STP markers),
  `lig1/lig1.pml`, `lig1/spots/spot1..10.pdb`; `grids/lig1_OCC.dx`,
  `exposure/lig1_exposure.npz`, `params_pyhotspot.json` (last).
* Grid: 67³, spacing 0.988829 Å, occupancy sum 1.000000000000004,
  weighted instances 320.0, weighted outside-atom fraction 0.0302.
* Runtime **34.33 s** (grid loop 15.21 s), max RSS **327,328 KiB
  (0.312 GiB)**. The regenerated lig1 DX is byte-identical to M1's
  (`SHA-256 72889bf4…43c2`), an independent reproducibility check.

| spot | voxels | patch residues | centroid (x,y,z) |
|---|---:|---:|---|
| 1 | 269 | 17 | 30.13, 19.61, 27.14 |
| 2 | 344 | 19 | 34.88, 25.68, 14.39 |
| 3 | 122 | 21 | 29.15, 41.84, 43.40 |
| 4 | 15 | 9 | 33.42, 35.47, 54.12 |
| 5 | 20 | 9 | 33.62, 43.11, 20.72 |
| 6 | 247 | 31 | 39.18, 30.64, 42.01 |
| 7 | 450 | 28 | 49.37, 24.27, 31.60 |
| 8 | 161 | 16 | 42.05, 36.83, 23.11 |
| 9 | 13 | 11 | 44.80, 40.16, 45.87 |
| 10 | 136 | 12 | 48.52, 39.76, 35.73 |

### 3.2 pydais reuse (no recomputation)

Validated and reused `adapted/out/dais/lig1_t0a`, `lig1_t0b`, and the pair
`lig1_null` (required files present, schemas re-read, pseudo-null label and
case/control verified, SHA-256 of `id_features.csv`/`id_residues.csv`
recorded in `params_pilot.json`). Pair summary: 84 case anchors, 35 matched,
49 novel/unmatched, 35 scored, 32 admitted. M2's short-track caveat is carried
forward (median track length 1; sparsity is a checkpoint calibration topic,
not a matcher change).

### 3.3 pyffscore joins — primary admitted pre-filter + unfiltered sidecar

* Pre-filtered copies: `adapted/out/pilot/lig1/dais_admitted/`
  (`id_features.csv` 35→32 rows; `id_residues.csv` 309→113 rows restricted to
  the same `(case,pair_id)` keys; `admitted_filter_report.json`).
* Primary: `ff_admitted/ff_scores.csv`; sidecar: `ff_unfiltered/ff_scores.csv`;
  root copies `ff_scores.csv` (primary) and `ff_scores_unfiltered.csv`;
  `ff_admitted_vs_unfiltered.csv`; per-variant `params_pyffscore.json` + logs.
  Both use `|ID| >= 5` and `run=machinery_null`.

| spot | Count A | Count U | ΔCount | Ave A | Ave U | Cor A | Cor U | ΔCor |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 0 | 1 | −1 | 0 | 10.9593 | 0 | 0.644665 | −0.644665 |
| 2 | 0 | 1 | −1 | 0 | 5.21721 | 0 | 0.274590 | −0.274590 |
| 3 | 0 | 2 | −2 | 0 | 8.72312 | 0 | 0.830774 | −0.830774 |
| 4 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| 5 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| 6 | 3 | 5 | −2 | 6.24391 | 7.68283 | 0.604249 | 1.23917 | −0.634917 |
| 7 | 1 | 4 | −3 | 6.24391 | 9.78046 | 0.222997 | 1.39721 | **−1.17421** |
| 8 | 1 | 3 | −2 | 6.24391 | 5.55944 | 0.390244 | 1.04240 | −0.652151 |
| 9 | 0 | 1 | −1 | 0 | 8.72312 | 0 | 0.793011 | −0.793011 |
| 10 | 2 | 3 | −1 | 6.24391 | 7.07032 | 1.04065 | 1.76758 | −0.726927 |

*A = admitted pre-filter, U = unfiltered.* Max |ΔCount| = 3; max |ΔCor.Score|
= 1.17421 (spot 7). Zero-count hotspots are explicitly emitted as
Count=Ave=Cor=0 (never dropped). Ave.Score remains the **unweighted**
per-residue mean per plan text; the original R's Count-weighted mean is
surfaced for the checkpoint, not silently changed.

### 3.4 |ID| quantiles (pseudo-null; NumPy linear)

| subset | n | min | 25% | 50% | 75% | 90% | 95% | 99% | max |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| admitted | 32 | 0.218104 | 1.26292 | 2.12947 | 3.86324 | 4.37781 | 4.68003 | 5.81604 | 6.24391 |
| unfiltered | 35 | 0.218104 | 1.34654 | 2.23718 | 4.18012 | 5.07579 | 6.98767 | 10.199 | 10.9593 |

### 3.5 Report / provenance

`adapted/out/pilot/lig1/pilot_lig1.md` (auto-generated: threshold, hotspot
table, |ID| quantiles, FF tables + explicit admitted-vs-unfiltered delta,
runtimes, M2 reuse, caveats) and `params_pilot.json` (written last:
threshold, flags, all paths, runtimes, hashes, per-spot deltas).

---

## 4. Task 3 — lig8 robustness pass

Output root: `adapted/out/pilot/lig8/`.

* **Asserts:** `n_frames == len(weights) == 50008`; raw weight sum = 1.0,
  `|sum-1| = 0.0 < 1e-6`; normalized sum 1.0. Counts are data-derived; the
  50,008 value is an explicit `--expect-lig8-frames` mascot, not a module
  constant.
* **Grid/hotspots:** 67³, spacing 0.988470 Å, occupancy sum
  1.0000000000000013, weighted instances 480.0, outside-atom fraction
  0.04245, 948/1,016 exposed heavy atoms. Same threshold 5.080166852e-05 →
  **10 raw / 10 post-merge hotspots** (1,361 voxels; 485 patch residue rows).
* **Runtime/RSS:** 57.38 s vs lig1 34.33 s → **1.671×** (frame ratio
  50,008/30,008 = 1.6665; expected ~1.67); max RSS **415,904 KiB
  (0.397 GiB)** vs lig1 327,328 KiB. Grid loop 28.4 s.
* **Optional bonus:** one 500-frame pydais arm at
  `adapted/out/dais/lig8_t0a` (500 of 50,008 frames; 121 Cα; 84 anchor
  series; 41,974 PH features; 32 workers; arm wall 19.7 s, subprocess wall
  20.4 s; max worker RSS 128,340 KiB). Provenance/fingerprint written by M2.
* No cross-probe biological comparison. Report: `pilot_lig8.md`;
  provenance: `params_pilot_lig8.json` (last).

---

## 5. Verification (M4-PLAN module-level, Tasks 1–3 scope)

1. **Artifacts complete + reproducible.** `adapted/out/pilot/lig1/` and
   `adapted/out/pilot/lig8/` contain the full chains (grid, exposure,
   hotspots CSV/NPZ/residues, APOL/PML/spots, FF variants, reports,
   provenance). `python -u -m adapted.pilot.run_pilot --all` reproduces the
   chain in one command (sweep → lig1 → lig8 + optional arm); the lig1 grid
   is byte-identical to M1's, and FF tables are deterministic.
2. **Checkpoints:** NOT RUN — Tasks 4/5 are blocking user checkpoints. The
   checkpoint brief below is assembled for the user; no approval is claimed.
3. **D-8:** backfilled and dated in `DECISIONS.md` (append-only, exact text
   in §2). `constants.py` intentionally unchanged pending the checkpoint.
4. **Tests:** `PYTHONPATH=tmp/gudhi_pkg python -m unittest discover -s
   adapted/tests -p 'test_*.py'` → **90 tests, OK** (log
   `adapted/out/pilot/test_suite_m4.log`). New `adapted/tests/test_pilot.py`
   (6 tests) covers threshold selection, the admitted filter, |ID|
   quantiles, and the FF delta.
5. **Oracle evidence (for the checkpoint):** fresh
   `adapted/out/pilot/oracle_review/comparison_report.md` (M1's
   `adapted/out/hotspot/sample/comparison_report.md` unchanged):
   **13/13 spots, voxel Jaccard 1.000, patch Jaccard mean 0.376, probe
   membership exact 13/13**; oracle 261 STP markers / 224 unique voxels, ours
   224 voxels.

---

## 6. Checkpoint brief (Tasks 4–5 — user decisions required)

### 6.1 PyMOL eyeball paths

| What | Ours | Oracle / note |
|---|---|---|
| Sample A00 | `adapted/out/hotspot/sample/A00/A00_out.pdb` (+ `A00.pml`, `spots/spot1..13.pdb`) | `tmp/cosmd_out/multi/A00/A00_out.pdb` |
| Sample A01 | `adapted/out/hotspot/sample/A01/A01_out.pdb` (+ `A01.pml`, `spots/spot1..13.pdb`) | `tmp/cosmd_out/multi/A01/A01_out.pdb` |
| lig1 | `adapted/out/pilot/lig1/hotspot/lig1/lig1_out.pdb` (+ `lig1.pml`, `lig1/spots/spot1..10.pdb`) | BRD4 structure; 10 hotspots |
| lig8 | `adapted/out/pilot/lig8/hotspot/lig8/lig8_out.pdb` (+ `lig8.pml`, `lig8/spots/spot1..10.pdb`) | robustness case; 10 hotspots |

Comparison report: `adapted/out/pilot/oracle_review/comparison_report.md`
(headline: 13/13, voxel Jaccard 1.000, patch Jaccard ~0.376 expected-subset
from the D-4 3.5 Å vs 5.0 Å deviation). The lig1 APOL PDB has 1,777 STP
markers; lig8 has 1,361.

### 6.2 Pilot results to review

* lig1: 10 hotspots (sizes 13–450 voxels; 173 patch residues); 10 FF rows.
  Admitted-only join: non-zero FF only at spots 6, 7, 8, 10 (Counts 3/1/1/2;
  Cor 0.604/0.223/0.390/1.041). Unfiltered join: non-zero at spots 1, 2, 3,
  6, 7, 8, 9, 10 (Counts 1/1/2/5/4/3/1/3). Max |ΔCount| = 3, max |ΔCor| =
  1.174 (spot 7).
* |ID| scale: admitted median 2.13 / max 6.24; unfiltered median 2.24 / max
  10.96. `|ID| >= 5` retains only a tail (and the admitted gate removes the
  largest-|ID| features), so FF sparsity is a calibration topic — **not** a
  reason to loosen the 0.75 matcher.
* lig8: 10 hotspots at the same threshold; 1.671× runtime, 0.397 GiB RSS;
  frame/weight asserts pass; optional arm healthy.

### 6.3 Decisions requested (M4 Tasks 4/5)

1. **Accept pilot and extend to all 10 completed probes?** (ligMQO remains
   pending; water/t1 gates stay tracked.)
2. **Threshold:** is `5.080166852e-05` acceptable despite missing the
   author's 20–30 band (max 10 on lig1)? If yes, set
   `constants.OCC_THRESHOLD_LFS = 5.080166852e-05` (one line, post-checkpoint).
3. **Admitted pre-filter:** keep `admitted=true` as the default FF input
   (method-mirror of the original Pickup-Variation-Data), or use the
   unfiltered join? Current primary = admitted; sidecar = unfiltered.
4. **Ave.Score weighting:** keep the plan's unweighted per-residue mean, or
   switch to the original R's Count-weighted mean? (Affects fixtures/tests;
   must be an explicit fidelity decision.)
5. **M5:** proceed to the WHAM-weighting variant (weight-aware subsampling /
   weighted FF), or first address the ID-sparsity/short-track representation?

### 6.4 Open gates (unchanged)

* t1 repeats → t0-vs-t1 null test (deferred, D-2).
* Water-only control arm → true case-vs-control ID validation (postponed).
* ligMQO completion → extend probe set.
* Optional methodological change: richer PH feature-location representation
  (short tracks) would require an explicit decision; the 0.75 matcher was
  **not** loosened.

---

## 7. Files created / modified

### Created (source/tests)

```
adapted/pilot/run_pilot.py
adapted/tests/test_pilot.py
```

### Created (generated artifacts, gitignored `adapted/out/`)

```
adapted/out/pilot/lig1/threshold_sweep_refined.csv
adapted/out/pilot/lig1/threshold_sweep_refined.json
adapted/out/pilot/lig1/threshold_choice.json
adapted/out/pilot/lig1/params_threshold_sweep.json
adapted/out/pilot/lig1/pilot_sweep.log
adapted/out/pilot/lig1/hotspot/**            # grid, exposure, hotspots, APOL/PML/spots, params
adapted/out/pilot/lig1/dais_admitted/**     # admitted-filtered copies + report
adapted/out/pilot/lig1/ff_admitted/**
adapted/out/pilot/lig1/ff_unfiltered/**
adapted/out/pilot/lig1/ff_scores.csv
adapted/out/pilot/lig1/ff_scores_unfiltered.csv
adapted/out/pilot/lig1/ff_admitted_vs_unfiltered.csv
adapted/out/pilot/lig1/pilot_lig1.md
adapted/out/pilot/lig1/params_pilot.json
adapted/out/pilot/lig8/hotspot/**           # full 50,008-frame grid, hotspots, APOL/PML/spots
adapted/out/pilot/lig8/pilot_lig8.md
adapted/out/pilot/lig8/params_pilot_lig8.json
adapted/out/pilot/lig8/dais_arm_console.log
adapted/out/pilot/oracle_review/comparison_report.md
adapted/out/pilot/oracle_review/comparison_console.log
adapted/out/pilot/tests/**                  # test_pilot.py artifacts
adapted/out/dais/lig8_t0a/**                # optional 500-frame arm
adapted/out/pilot/test_suite_m4.log
adapted/out/pilot/console/pilot_sweep_console.log
adapted/out/pilot/console/pilot_lig1_console.log
adapted/out/pilot/console/pilot_lig8_console.log
adapted/out/pilot/console/pilot_all_console.log
```

### Modified

```
adaptplans/1_plan/DECISIONS.md    # D-8 append-only backfill (exact text in §2)
adaptplans/1_plan/SUMMARY-M4.md    # this file
```

`adapted/pilot/compare_oracle.py` was reused unchanged (no bugfix needed).

---

## 8. Workarounds / bugs / compliance

* **No module bugs found.** No workaround was needed in module sources;
  `adapted/common`, `adapted/pyhotspot`, `adapted/pydais`, `adapted/pyffscore`
  were import-only. The only orchestration-level data workaround is the
  intended one: filtered copies of `id_features`/`id_residues` under
  `adapted/out/pilot/lig1/dais_admitted/` for the admitted pre-filter (the
  M3 join correctly ignores `admitted` by design).
* **No installs, no deletions, no commits.** `tmp/LFS-hrex/` symlinks and
  `tmp/` were read-only; fenced originals untouched; GUDHI used only via
  `PYTHONPATH=tmp/gudhi_pkg`.
* One test expectation was corrected during development (plateau report uses
  the first plateau point); final suite is 90/90 green.
* Open methodological caveats remain exactly as M2/M3 flagged: short tracks
  (median length 1), 35/84 cross-subset pairs, pseudo-null-only ID scale, and
  the unweighted-vs-count-weighted Ave.Score discrepancy. None was silently
  changed.