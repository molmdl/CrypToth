# SUMMARY-FULLSET — all 10 completed BRD4 probes

*Execution summary for the M4-checkpoint-approved fullset extension
(DECISIONS D-14 (i)), 2026-12-18.  Binding context: `DECISIONS.md`
(D-1/D-2/D-8/D-12/D-14), `SUMMARY-M4.md`, `SUMMARY-M1.md`,
`SUMMARY-M2.md`, `SUMMARY-M3.md`, `PLAN-REPORT.md` §§4/6.  All paths are
repo-relative (DECISIONS path hygiene).*

**Status: complete.**  Eight missing probes were built, the approved M4
lig1/lig8 artifacts were reused in place, and the 10-probe cross-probe
merge produced the first real BRD4 multi-probe hotspot tables.  The full
90-test stdlib-`unittest` suite is green with
`PYTHONPATH=tmp/gudhi_pkg`.  No installs, deletions, module-source edits,
or commits.

---

## 1. Outcome

The fullset driver `adapted/pilot/run_fullset.py` orchestrated the existing
modules without editing them.  It built mode-A WHAM-weighted grids +
per-probe hotspots for lig2, lig3, lig4, lig5, lig6, lig7, lig9 and lig10
at the locked `OCC_THRESHOLD_LFS = 5.080166852e-05`, reused the M4
lig1/lig8 grids/hotspots, verified all ten per-probe cluster sets against
their saved hotspot voxel sets, and composed the cross-probe merge through
`adapted.pyhotspot.hotspot_stage.merge_clusters` at
`MERGE_OVERLAP_FRACTION = 0.20`.  Result: **95 raw per-probe clusters ->
52 merged BRD4 hotspots**, of which **17 have >=2 probe members** (35
single-probe, 7 two-probe, 6 three-probe, 3 four-probe, 1 eight-probe).
The merged handoff set is `adapted/out/pilot/fullset/hotspots.csv`,
`hotspot_residues.csv`, `hotspot_voxels.npz`, `spot_probe.csv`, and
`spot_probe.toml`.  Merged APOL/PML is `fullset_out.pdb` + `fullset.pml`
(52 STP spot ids).

For each new probe, two disjoint deterministic 500-frame arms (t0a offset
0, t0b offset `n_frames//(2*500) = 30`) were run through PH/tracking,
paired as pseudo-null, admitted-filtered, and joined to **that probe's own
pre-merge hotspot residue table** with primary admitted and sidecar
unfiltered FF joins.  Every ID/FF table is `run=machinery_null` (D-2):
there is no water-only control and no t1 repeat, so no biological or
method-validation claim is made.  The hotspot grids, merge and patch
tables are real analysis outputs.  lig8 has only the approved M4 t0a arm,
so its pair/FF is explicitly N/A (no lig8 t0b was created).

---

## 2. Grid build summary

All grids are 67 x 67 x 67.  Every row passed
`n_frames == len(weights)` and `|sum(weights)-1| < 1e-6` (D-12; lig8 =
50,008, all others 30,008).  Runtimes are the mode-A `params_pyhotspot.json`
values; RSS is max RSS in KiB.  lig1/lig8 are M4 reuse, not rebuilds.

| lig | source | frames | seconds | grid loop s | max RSS KiB | grid SHA-256 (first 12) |
|---|---|---:|---:|---:|---:|---|
| lig1 | M4 reuse | 30,008 | 34.334 | 15.207 | 327,328 | `72889bf48324` |
| lig2 | fullset | 30,008 | 41.912 | 18.483 | 312,944 | `b13a2cfd902b` |
| lig3 | fullset | 30,008 | 49.824 | 20.077 | 400,888 | `09b59c8b2c1e` |
| lig4 | fullset | 30,008 | 37.979 | 16.331 | 400,888 | `c50be1e0018b` |
| lig5 | fullset | 30,008 | 38.620 | 18.221 | 400,888 | `0aaad2caa296` |
| lig6 | fullset | 30,008 | 42.760 | 19.751 | 400,888 | `a3e07008bcc7` |
| lig7 | fullset | 30,008 | 40.178 | 18.361 | 400,888 | `32ebb0213d09` |
| lig8 | M4 reuse | 50,008 | 57.380 | 28.400 | 415,904 | `e206e0c89a8c` |
| lig9 | fullset | 30,008 | 43.087 | 20.572 | 400,888 | `fea4b69f1807` |
| lig10 | fullset | 30,008 | 40.596 | 19.243 | 400,888 | `fe4ae9f134cf` |

Per-probe delta/origin vary slightly with the trajectory-average box
(delta 0.988341548–0.988999269 A; origin 0.494170774–0.494499635 A).  The
merge follows the module's index-space semantics on the shared 67³ shape;
no resampling or module hack was applied.  Full values are in
`adapted/out/pilot/fullset/per_probe_summary.json` and
`params_fullset.json`.

---

## 3. Raw clusters and merged hotspot membership

### Per-probe raw clusters (locked threshold)

| lig | raw clusters | per-probe hotspots |
|---|---:|---:|
| lig1 | 10 | 10 |
| lig2 | 9 | 9 |
| lig3 | 7 | 7 |
| lig4 | 10 | 10 |
| lig5 | 14 | 14 |
| lig6 | 8 | 8 |
| lig7 | 13 | 13 |
| lig8 | 10 | 10 |
| lig9 | 8 | 8 |
| lig10 | 6 | 6 |
| **total** | **95** | — |

### Merged membership breakdown

| probes per merged spot | number of spots |
|---:|---:|
| 1 | 35 |
| 2 | 7 |
| 3 | 6 |
| 4 | 3 |
| 8 | 1 |

**17 of 52 merged spots have >=2 probes.**

| spot | n_voxels | n_probes | probe membership | patch residues (union) |
|---:|---:|---:|---|---:|
| 2 | 525 | 4 | lig1;lig4;lig5;lig6 | 118 |
| 4 | 4,125 | 8 | lig10;lig2;lig3;lig4;lig5;lig7;lig8;lig9 | 121 |
| 8 | 1,370 | 3 | lig4;lig6;lig7 | 121 |
| 10 | 205 | 2 | lig7;lig8 | 61 |
| 12 | 250 | 2 | lig2;lig3 | 87 |
| 13 | 936 | 4 | lig1;lig2;lig4;lig8 | 121 |
| 15 | 481 | 3 | lig2;lig5;lig8 | 114 |
| 19 | 390 | 2 | lig6;lig8 | 104 |
| 23 | 233 | 2 | lig5;lig6 | 102 |
| 24 | 1,116 | 3 | lig1;lig10;lig9 | 116 |
| 25 | 302 | 2 | lig1;lig2 | 108 |
| 32 | 595 | 4 | lig2;lig3;lig5;lig9 | 116 |
| 33 | 1,410 | 3 | lig10;lig2;lig3 | 120 |
| 35 | 691 | 3 | lig7;lig8;lig9 | 121 |
| 37 | 622 | 3 | lig2;lig4;lig8 | 121 |
| 45 | 508 | 2 | lig4;lig5 | 116 |
| 50 | 249 | 2 | lig1;lig7 | 100 |

The complete merged table (all 52 spots) is
`adapted/out/pilot/fullset/hotspots.csv`; membership is also in
`spot_probe.csv/.toml` and `merged_membership.csv`.

---

## 4. Machinery-null FF join coverage

FF joins are per-probe against that probe's own pre-merge hotspot residues
(M4 convention), never a biological ranking and not a merged-table join.
A = primary admitted pre-filter; U = unfiltered sidecar.  Retention is
`|ID| >= 5`; zero-count hotspots are emitted with Count=Ave=Cor=0.

| lig | source | hotspots | scored | admitted | retained U/A | nonzero FF U/A | total Count U/A | max \|ID\| U/A |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| lig1 | M4 reuse | 10 | 35 | 32 | 4/1 | 8/4 | 20/7 | 10.96 / 6.244 |
| lig2 | fullset | 9 | 34 | 25 | 7/0 | 4/0 | 26/0 | 9.469 / 4.811 |
| lig3 | fullset | 7 | 36 | 26 | 8/0 | 7/0 | 56/0 | 9.558 / 4.846 |
| lig4 | fullset | 10 | 43 | 31 | 9/0 | 9/0 | 57/0 | 25.75 / 4.951 |
| lig5 | fullset | 14 | 36 | 31 | 3/0 | 6/0 | 16/0 | 15.15 / 4.873 |
| lig6 | fullset | 8 | 33 | 24 | 5/0 | 5/0 | 13/0 | 9.816 / 4.589 |
| lig7 | fullset | 13 | 38 | 33 | 4/0 | 9/0 | 20/0 | 11.73 / 4.699 |
| lig8 | **N/A** | 10 | — | — | — | — | — | — |
| lig9 | fullset | 8 | 45 | 41 | 3/0 | 6/0 | 23/0 | 11.89 / 4.229 |
| lig10 | fullset | 6 | 26 | 21 | 6/1 | 4/2 | 27/5 | 10.40 / 10.40 |

Coverage: **9/10 probes** (lig1 M4 reuse + eight new fullset joins).
lig8 is N/A because only the optional M4 `lig8_t0a` arm exists; no t0b,
pair, or FF join was in scope.  Sparse/zero admitted-retained sets are a
pseudo-null/short-track property (M2), not a matcher change: the 0.75
matcher was not loosened.  Per-probe FF files are under
`adapted/out/pilot/fullset/ligN/ff_admitted/` and `ff_unfiltered/`
(lig1 remains under `adapted/out/pilot/lig1/`).  Summary tables:
`ff_join_summary.csv/.json`.

---

## 5. CLI/composition gaps (reported, not hacked)

1. **Expected mode-A CLI boundary:** one probe per invocation; the eight
   new grid/hotspot stages were separate calls.
2. **Data-level merge composition:** the mode-A CLI cannot ingest ten
   grids.  The driver recomputed each probe's clusters from its stored
   grid + exposure at the locked threshold, verified them against the
   saved per-probe hotspot voxels, then passed all ten `Cluster` sets to
   the module's `merge_clusters` with one reference grid (the same
   composition pattern mode B uses).  No module source was edited.
3. **Merged viewer composition:** no merged-set CLI exists;
   `fullset_out.pdb`/`fullset.pml` were written through the low-level
   `write_probe_pdb`/`write_pml` writers.
4. **Shared-index caveat:** all shapes match (67³); small per-probe
   delta/origin differences are recorded, not resampled away.
5. No module bugs were found and no module source was modified.  The
   admitted pre-filter remains the M4-style orchestration-level CSV copy.

---

## 6. Verification

* **Rerun-safe / byte-identical grid:** an independent second invocation
  rebuilt lig2 over all 30,008 frames into
  `adapted/out/pilot/fullset/rerun_check/lig2/`.  Source and rerun
  `lig2_OCC.dx` SHA-256 are both
  `b13a2cfd902bf94aa505843d447472bb7132619dc64c76c2ff9f306b23f03a82`
  (identical = true; rerun 39.5 s).  Recorded in
  `adapted/out/pilot/fullset/rerun_check.json` and incorporated into the
  report/provenance by `--finalize`.
* **PML purity:** all 11 .pml files (lig1..lig10 + fullset) were checked
  and contain no `python` lines.  Representative checks:
  `adapted/out/hotspot/lig2/lig2/lig2.pml` and
  `adapted/out/pilot/fullset/fullset.pml`; see `viewer_checks.json`.
* **APOL/merge consistency:** `fullset_out.pdb` contains STP ids 1..52
  (20,822 markers, equal to the sum of merged spot voxel counts) and the
  merged NPZ/CSV/TOML tables validate through `adapted/common/io.py`
  (52 hotspot rows, 4,398 union patch-residue rows, 52 spot-probe rows).
* **Tests:** `PYTHONPATH=tmp/gudhi_pkg python -m unittest discover -s
  adapted/tests -p 'test_*.py'` -> **90 tests, OK** (log
  `adapted/out/pilot/fullset/test_suite_fullset.log`).  No optional new
  test file was needed.
* **Runtimes:** all-10 grid sum 426.669 s (includes M4 reuse); new DAIS
  arm sum 340.797 s; new FF scoring sum 0.495 s; merge/patch 19.26 s.
  The one-command `--all` run took 632.1 s end-to-end (including reuse
  checks and report).

---

## 7. Files created

### Source / docs

```
adapted/pilot/run_fullset.py
adaptplans/1_plan/SUMMARY-FULLSET.md
```

### Generated artifacts (gitignored `adapted/out/`)

```
adapted/out/hotspot/lig{2,3,4,5,6,7,9,10}/**
    # grids/ligN_OCC.dx, exposure/, hotspots.csv, hotspot_residues.csv,
    # hotspot_voxels.npz, spot_probe.csv/.toml, ligN/ligN_out.pdb,
    # ligN/ligN.pml, ligN/spots/, params_pyhotspot.json, sweeps, logs
adapted/out/dais/lig{2,3,4,5,6,7,9,10}_t0a/**
adapted/out/dais/lig{2,3,4,5,6,7,9,10}_t0b/**
adapted/out/pilot/fullset/
    hotspots.csv  hotspot_residues.csv  hotspot_voxels.npz
    spot_probe.csv  spot_probe.toml
    fullset_out.pdb  fullset.pml
    merged_membership.csv  merged_summary.json
    per_probe_raw_clusters.csv  per_probe_summary.json
    ff_join_summary.csv/.json  dais_arm_summary.csv/.json
    viewer_checks.json  rerun_check.json
    fullset_report.md  params_fullset.json  fullset.log
    rerun_check/lig2/**
    ligN/dais_pair/**             # N in 2..7,9,10 (pseudo-null)
    ligN/dais_admitted/**         # admitted-filtered CSV copies
    ligN/ff_admitted/**           # primary
    ligN/ff_unfiltered/**         # sidecar
    ligN/ff_scores.csv  ligN/ff_scores_unfiltered.csv
    ligN/ff_admitted_vs_unfiltered.csv  ligN/ff_join_paths.json
    test_suite_fullset.log  fullset_console.log
    verify_rerun_console.log  finalize_console.log
```

M4 lig1/lig8 hotspot outputs and lig1 FF outputs were read in place and
were **not** modified or rebuilt.  No `adapted/tests/` file was added.

---

## 8. Compliance / nothing committed

* No installs, no `sudo`, no deletions by any mechanism, no commits.
* `tmp/LFS-hrex/` and `tmp/` were read-only; fenced originals were
  untouched.  `adapted/common/`, `adapted/pyhotspot/`, `adapted/pydais/`,
  `adapted/pyffscore/` were import-only.
* GUDHI was used only via `PYTHONPATH=tmp/gudhi_pkg`.
* All new text uses repo-relative paths; no absolute home paths or
  usernames are written.
* Working tree holds the new driver and this summary (plus the
  pre-existing M4-checkpoint edits to `adapted/common/constants.py` and
  `adaptplans/1_plan/DECISIONS.md`, which this run did not touch).
  `adapted/out/` is gitignored.  **Nothing was committed.**