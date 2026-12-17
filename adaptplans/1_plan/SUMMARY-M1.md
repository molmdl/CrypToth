# SUMMARY-M1 — `common/` + `pyhotspot/` (mode B validation + mode A production)

*Execution summary for `adaptplans/1_plan/M1-PLAN.md`, 2026-12-17.
Binding context: `DECISIONS.md`, `DATA-INVENTORY.md`, `PLAN-REPORT.md`.
All paths are repo-relative (DECISIONS path hygiene).*

## 1. Outcome

M1 is complete and green.  The shared library (`adapted/common/`) and the
full hotspot stage (`adapted/pyhotspot/`) are implemented clean-room in
pure Python.  Mode B reproduces the original cosmdanalyzer oracle's 13
merged hotspots with **identical unique voxel sets (Jaccard 1.000 for all
13)** and exact probe membership (13/13); patch differences are the
expected consequence of the locked 3.5 A radii and the documented
exposure/patch approximations.  Mode A builds the WHAM-weighted lig1
occupancy grid end-to-end from `tmp/LFS-hrex/lig1/` in **34.5 s
(35.5 s wall, 0.310 GiB max RSS)**, with the 30,008-frame/weight asserts
passing and the threshold-sweep helper ready for M4.  `OCC_THRESHOLD_LFS`
remains `None`, so the mode-A hotspot stage refuses to run until M4
calibrates it (D-8).  No installs, no deletions, no commits.

## 2. Files created

### Source / library

```
adapted/__init__.py
adapted/common/__init__.py
adapted/common/constants.py
adapted/common/weights.py
adapted/common/grids.py
adapted/common/provenance.py
adapted/common/io.py
adapted/pyhotspot/__init__.py
adapted/pyhotspot/read_pmap.py
adapted/pyhotspot/exposure.py
adapted/pyhotspot/hotspot_stage.py
adapted/pyhotspot/patches.py
adapted/pyhotspot/apol.py
adapted/pyhotspot/build_grid.py
adapted/pyhotspot/run.py
adapted/pilot/__init__.py
adapted/pilot/compare_oracle.py
```

### Tests / fixtures

```
adapted/tests/test_io_contracts.py       (19 tests)
adapted/tests/test_read_pmap.py           (5 tests)
adapted/tests/test_hotspot_stage.py       (10 tests)
adapted/tests/test_build_grid.py          (6 tests)
adapted/tests/test_compare_oracle.py      (6 tests)
adapted/tests/fixtures/synthetic_hotspots.npz
```

### Generated artifacts (gitignored `adapted/out/`)

```
adapted/out/hotspot/sample/                       # mode-B run
    A00/{A00_out.pdb,A00.pml,spots/spot1..13.pdb}
    A01/{A01_out.pdb,A01.pml,spots/spot1..13.pdb}
    exposure/{A00,A01}_exposure.npz
    hotspots.csv  hotspot_residues.csv  hotspot_voxels.npz
    spot_probe.csv  spot_probe.toml  params_pyhotspot.json
    comparison_report.md  (+ comparison_console.log)
adapted/out/hotspot/lig1/                         # mode-A production
    grids/lig1_OCC.dx
    exposure/lig1_exposure.npz
    threshold_sweep.csv  threshold_sweep.json
    params_pyhotspot.json  pyhotspot_grid.log
adapted/out/hotspot/lig1_slice_{a,b}/            # determinism check
adapted/out/hotspot/lig8_slice/                  # lig8 spot-check
adapted/out/hotspot/lig1_hot_smoke/              # --occ-threshold path test
adapted/out/test_suite.log
```

`.gitignore` was append-only edited with `adapted/out/` (no existing line
touched).

## 3. Constants and deviations

### Constants (`adapted/common/constants.py`)

| Constant | Value | Provenance |
|---|---|---|
| `GRID_SPACING_A` | 1.0 | original 80³ grid, 1 A voxels |
| `VOXEL_ADMITTANCE_RADIUS_A` | 3.5 | D-4 paper value (original code 5.0) |
| `PATCH_RESIDUE_RADIUS_A` | 3.5 | D-4 paper value (original code 5.0) |
| `DBSCAN_EPS_A` | 3.0 | setting.toml / paper |
| `DBSCAN_MIN_SAMPLES` | 7 | setting.toml `min_pts=7` |
| `MERGE_OVERLAP_FRACTION` | 0.20 | `spot_marge_rate=0.2` |
| `OCC_THRESHOLD_SAMPLE` | 4.0e-4 | setting.toml / paper |
| `OCC_THRESHOLD_LFS` | **None** | D-8: M4 calibrates; stage refuses until then |
| `SAS_PROBE_RADIUS_A` | 1.4 | textbook / setting.toml |
| `SASA_N_POINTS` | 64 | M1-PLAN Task 3 |
| `EXPOSED_SASA_MIN_A2` | 1.0 | M1-PLAN Task 3 |
| `EXPOSURE_N_FRAMES` | 100 | mode-A exposure subset |
| `WEIGHT_SUM_TOL` | 1e-6 | DATA-INVENTORY §4 |
| `MEMORY_SAFETY_FRACTION` | 0.75 | user `sdf_receptors.py` |
| `DEFAULT_PBC` | True | user per-residue wrap convention |

### Deviation list (also in every public module docstring)

1. **D-4 radii**: 3.5 A admittance and patch radii (paper), not the
   original code's 5.0 A.
2. **Exposure approximation**: textbook Shrake–Rupley SASA (64 Fibonacci
   points/atom, heavy atoms only, max over pooled frames, SASA ≥ 1.0 A²)
   replaces the original analytic sphere-surface test over all protein
   atoms. Mode B pools all 42 sample frames; mode A pools 100 evenly
   spaced frames.
3. **Patch approximation**: patch = residues with an *exposed heavy atom*
   within 3.5 A of a hotspot voxel; the original used all atoms of every
   residue having an exposed atom at 5.0 A.
4. **Aggregation**: WHAM-weighted mean over the single merged HREX stream
   replaces the original `aggregation: max` over independent MSMD runs
   (D-12). The mode-A grid is the fraction of (weighted-frame,
   heavy-atom) instances per voxel (sum = 1).
5. **Voxel-position convention**: `gridData` cell lower corners (`edges`)
   are used as voxel positions to mirror the original exactly (a
   half-voxel offset from true cell centers). Mode-A DX files store the
   first voxel center as `origin`, so `edges` are the lower corners of
   the fractional-binning cells.
6. **Mode-B threshold normalization**: the raw maxPMAP grids hold
   per-snapshot probe-heavy-atom counts, so the comparison value is
   `OCC_THRESHOLD_SAMPLE × n_probe_heavy_atoms_total` (A00: 0.0004×195 =
   0.078; A01: 0.0004×390 = 0.156), exactly equivalent to the original's
   normalization.
7. **Rotated-fit handling**: upstream user alignment is authoritative
   (D-12); no second receptor alignment is applied. The user's
   per-residue probe-wrap path is inherited.
8. **Threshold placeholder**: `OCC_THRESHOLD_LFS = None`; the mode-A
   hotspot stage refuses to run until M4 supplies a value. The
   threshold-sweep helper is emitted instead.
9. **Deliberate omissions**: no composite score zoo (size/protrusion/
   convexity/etc.) and no O(N²) vp-tree hotspot search (EXPLORE §3.5/3.6).
10. **LOWESS** (statsmodels) replaces MARS `earth()` only in M2; it is not
    used anywhere in M1 (noted at pipeline level in the comparison
    report).

## 4. Verification

### Test recipe (stdlib unittest only; pytest is not installed)

```
python -m unittest discover -s adapted/tests -p 'test_*.py' -v
```

**Result: 46 tests, all green** (19 + 5 + 10 + 6 + 6).

Coverage includes: CSV/JSON schema round-trips and malformed-row
rejection; DX read/write and fractional binning; weight length/sum
asserts; mode-B readers on the real sample (80³ grids, 21 MODELs × 2
systems = 42 frames, A00/A01 resnames, GFE files not selected);
SASA/exposure; synthetic two-blob hotspot detection, patch residues,
order-independent cross-probe merge and monotone threshold sweep;
real-LFS probe identification and 30,008/50,008 frame-weight
consistency; small-slice occupancy sum/determinism; oracle parsers and
the 13-spot comparison integration check.

### End-to-end commands

```bash
# Mode B (sample) + comparison, one command each
python -u -m adapted.pyhotspot.run \
    --sample cosmdanalyzer/sample_input/multi --probes A00 A01 \
    --out adapted/out/hotspot/sample
python -u -m adapted.pilot.compare_oracle --run-mode-b \
    --ours adapted/out/hotspot/sample --oracle tmp/cosmd_out/multi \
    --sample cosmdanalyzer/sample_input/multi \
    --out adapted/out/hotspot/sample/comparison_report.md

# Mode A, lig1 full trajectory
python -u -m adapted.pyhotspot.run \
    --top tmp/LFS-hrex/lig1/v1.pdb --trj tmp/LFS-hrex/lig1/v1.xtc \
    --weights tmp/LFS-hrex/lig1/weights.xvg --probe-name lig1 \
    --out adapted/out/hotspot/lig1 --exposure-frames 100 \
    --sweep-candidates 12

# Mode A, lig8 robustness spot-check (full count asserted, 2,000-frame grid)
python -u -m adapted.pyhotspot.run \
    --top tmp/LFS-hrex/lig8/v1.pdb --trj tmp/LFS-hrex/lig8/v1.xtc \
    --weights tmp/LFS-hrex/lig8/weights.xvg --probe-name lig8 \
    --out adapted/out/hotspot/lig8_slice --stop 2000 \
    --exposure-frames 100 --sweep-candidates 12
```

`PYTHONPATH=tmp/gudhi_pkg python -c "import gudhi, gridData, MDAnalysis"`
also passes (GUDHI 3.13.0 import only; M1 does not use it).

## 5. Oracle comparison headline

Report: `adapted/out/hotspot/sample/comparison_report.md`.

- **13/13 oracle spots matched 1:1; unique-voxel Jaccard = 1.000 for
  every spot** (mean/range 1.000–1.000).  Our 224 unique voxels equal the
  oracle's 224 unique voxels.  The oracle's 261 STP markers contain
  duplicates because the original merge concatenates member clusters
  without deduplication; the report compares unique sets and reports both
  counts.
- Raw per-probe clusters: A00 = 5, A01 = 12 → merged = 13 (oracle 13).
- **Probe-membership agreement: exact 13/13.**
- **Patch Jaccard: mean 0.376; per-probe range 0.269–0.533** (A00 mean
  0.379, A01 mean 0.374).  Oracle-patch recall has the same values
  because our 3.5 A / exposed-heavy-atom patches are strict subsets of
  the oracle's 5.0 A patches — an expected, documented deviation, not a
  matching failure.

## 6. Mode-A lig1 headline

- Grid: `adapted/out/hotspot/lig1/grids/lig1_OCC.dx`, shape 67³, voxel
  edge 0.988829 A (average box 66.2515 A), occupancy sum
  1.0000000000000038, weighted (frame, heavy-atom) instances 320.0.
  Probe L8A: 20 copies × 16 heavy atoms = 320 heavy atoms/frame; protein
  heavy atoms 1,016.
- **Runtime: 34.47 s internal (35.5 s wall); grid accumulation loop
  15.23 s; max RSS 324,876 KiB ≈ 0.310 GiB.**  Full 30,008-frame
  pre-scan + accumulation + 100-frame exposure + 12-point sweep.
- Exposure: 927/1,016 heavy atoms exposed over 100 evenly spaced frames.
- Weighted outside-atom fraction: 0.0302 (per-frame-box fractional
  binning with edge clipping, inherited user-tool approximation).
- **Determinism**: two independent 2,000-frame slice runs produced
  identical DX SHA-256
  `aa3742aedc612e79adea05a81c0893d3160a2d5e702705ff8468b2e520f0c2aa`.
- **lig8 robustness spot-check**: loader asserted
  `n_frames == len(weights) == 50,008`; a 2,000-frame grid built with
  occupancy sum 1.0 (13.6 s).  The full 50,008-frame lig8 chain belongs
  to M4 and was intentionally not run here.
- **Threshold-sweep helper** (`threshold_sweep.csv/.json`) is ready.  On
  the current 12 log-spaced candidates lig1 gives: 1 cluster at
  5.4e-10…1.25e-5 (percolation), 8 at 4.41e-5, 6 at 1.55e-4, 0 at
  5.43e-4.  The D-8 target of ≈20–30 raw clusters was **not** observed on
  this coarse sweep; M4 should refine the threshold grid and/or revisit
  admittance/DBSCAN settings before locking `OCC_THRESHOLD_LFS`.
- The `--occ-threshold` path was smoke-tested on a 2,000-frame slice
  (8 hotspots, APOL/spots/CSVs written), so M4 can run the stage once a
  threshold is chosen.

## 7. Open caveats for M2 / M4

1. **M4 threshold calibration (D-8)**: use `threshold_sweep.csv` as a
   starting point but refine around the percolation break-up
   (~1e-5–5e-5 on the current normalization); the 20–30-cluster target
   was not reached by the coarse 12-point sweep.
2. **M4 PyMOL checkpoint**: voxel sets match the oracle exactly, but
   patches are intentionally smaller (3.5 A + exposed-heavy-atom
   approximation).  Eyeball `A00_out.pdb`/`A01_out.pdb` and spot PDBs
   before downstream FF scoring.
3. **Mode-A coordinate conventions**: voxel positions are cell lower
   corners (`edges`), not centers; fractional binning uses per-frame
   boxes with edge clipping (3.0% weighted outside-atom fraction on
   lig1).  Keep these conventions when joining hotspot voxels/residues
   to DAIS features; do not mix with a center-based grid.
4. **Full lig8 chain**: M4 should run all 50,008 frames; only the
   2,000-frame spot-check (with full-count assert) was done in M1.
5. **M2**: `adapted/common/constants.py` intentionally holds M1
   constants only; M2 adds its own (`FEAT_DIMS`, PH cutoffs, tracking
   thresholds, etc.).  GUDHI remains `PYTHONPATH=tmp/gudhi_pkg` only
   (D-7).  The `dais_features`, `id_features`, `id_residues` and
   `ff_scores` CSV schemas are already declared/tested in
   `adapted/common/io.py`.
6. **Validation gates unchanged (D-2)**: no water control and only t0
   repeats; M2 is plumbing-validated only.  ID-score validation and the
   t0-vs-t1 null test remain future gates.
7. **Provenance**: every run writes `params_pyhotspot.json` last
   (constants, input paths, versions, git hash, runtime/memory).  Logs
   live under each run's output dir.  Paths are repo-relative.

## 8. Compliance

- No installs, no `sudo`, no deletions by any mechanism (including
  `__pycache__` left in place), no modifications to `cosmdanalyzer/`,
  `DAIS/`, `source/`, `CrypToth.ipynb`, `Input and Setting Files/`, or
  `tmp/`.
- No git commits.  Working tree holds only `adapted/` additions,
  `adaptplans/1_plan/SUMMARY-M1.md`, and the append-only `.gitignore`
  line.  (`opencode.json` was already modified before M1 started and was
  not touched.)
- Clean-room implementation: no AGPL source text copied from
  `cosmdanalyzer/` or `DAIS/`; patterns ported only from the user's own
  `sdf_receptors.py`.  Koseki 2025 (JCIM 65:5567,
  doi:10.1021/acs.jcim.4c02111) and the DAIS paper (CSBJ 21:2950,
  doi:10.1016/j.csbj.2023.05.009) are cited in every public module
  docstring together with the deviation list above.
