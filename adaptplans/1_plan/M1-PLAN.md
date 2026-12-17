# M1-PLAN — `common/` + `pyhotspot/` (grid → hotspots → patches → APOL)

*Module plan of `adaptplans/1_plan/`. Binding context: `DECISIONS.md` (esp. D-3/4/5/7/8/11/12/13),
`DATA-INVENTORY.md`, `PLAN-REPORT.md` §2/§4/§6. Method source: `../0_explore/EXPLORE-REPORT.md` §2/§4.*
*Wave 1. Dependencies: none outside this plan. Produces `adapted/common/*` used by M2/M3/M4.*

## Objective

Build the shared library + the hotspot stage twice-validated: **mode B** consumes the
shipped 2AM9 sample exactly as the oracle did and is compared against
`tmp/cosmd_out/multi/` (fidelity gate for the whole stage); **mode A** builds
WHAM-weighted occupancy grids end-to-end from `tmp/LFS-hrex/lig1/` (production path).
Both modes share one hotspot stage: voxel threshold → exposed-atom admittance →
DBSCAN clusters → cross-probe merge (≥20% voxel overlap) → patch residues → APOL PDBs.

**Constants (create in `adapted/common/constants.py`, provenance comments mandatory):**

```python
GRID_SPACING_A          = 1.0    # original: 80^3 grid, 1 A voxels (EXPLORE §2 table)
VOXEL_ADMITTANCE_RADIUS_A = 3.5  # DECISIONS D-4 (paper 3.5 vs code 5.0; DEVIATION documented)
PATCH_RESIDUE_RADIUS_A  = 3.5    # DECISIONS D-4 (spot.py:307 5.0 vs paper 3.5)
DBSCAN_EPS_A            = 3.0    # paper/setting.toml; voxel coords in Angstrom
DBSCAN_MIN_SAMPLES      = 7      # setting.toml
MERGE_OVERLAP_FRACTION  = 0.20   # spot_marge_rate=0.2 (EXPLORE §2)
OCC_THRESHOLD_SAMPLE    = 4.0e-4 # 2AM9 sample grids: paper value applies (original normalization)
OCC_THRESHOLD_LFS       = None   # mode A: DERIVED on lig1 in M4 (DECISIONS D-8); placeholder = error
SAS_PROBE_RADIUS_A      = 1.4    # solvent probe radius for exposure (textbook S-R SASA)
EXPOSED_SASA_MIN_A2     = 1.0    # atom exposed if max-over-frames SASA >= this
EXPOSURE_N_FRAMES       = 100    # mode A per-residue-wrap pooled-exposure frame subset
FEAT_... # (M2 constants live in M2; only shared ones here)
```

## Tasks

### Task 1 — shared library + repos hygiene
**Files:** `adapted/__init__.py`, `adapted/common/{__init__,constants,weights,grids,provenance,io}.py`, `adapted/tests/test_io_contracts.py`, `.gitignore` (append-only)
**Action:** Implement per the user's `sdf_receptors.py` patterns (their own code — reuse by porting patterns, not verbatim unless trivial): `load_weights(filename, n_frames)` asserting `n_frames == n_lines` and `|sum−1.0| < 1e-6`; OpenDX reader/writer (`gridData` importable in py3; keep a thin wrapper so the IO dependency is one file); `provenance.py`: `write_params_json(path, params)` ALWAYS written last per run (all constants + input paths + library versions from `get_library_versions()` pattern + git hash); `io.py`: CSV table writers/validators declaring the PLAN-REPORT §4 schemas (`hotspots.csv`, `hotspot_residues.csv`, `dais_features.csv`, `id_features.csv`, `id_residues.csv`, `ff_scores.csv`). Add `.gitignore` lines: `adapted/out/` (append ONLY — never delete existing entries).
**Verify:** `python -m pytest adapted/tests/test_io_contracts.py` green (write row → read back → validator accepts; malformed row rejected) + in-session `PYTHONPATH=tmp/gudhi_pkg python -c "import gudhi; import gridData; import MDAnalysis"` from `py3`.
**Done:** contract tests pass; schemas exist in exactly one place; no install performed; only `.gitignore` appended.

### Task 2 — mode-B input readers
**Files:** `adapted/pyhotspot/{__init__,read_pmap}.py`, `adapted/tests/test_read_pmap.py`
**Action:** Read the shipped sample the way the oracle did (EXPLORE §4): per probe dir `cosmdanalyzer/sample_input/multi/A0{0,1}/output/`: load `maxPMAP_2am9_A0X_nVH.dx` (values = heavy-atom-normalized occupancy; **not** the GFE variants — parser picks `maxPMAP_*` only, mirroring `input.py` behavior); load `system0/` + `system1/` `2am9_A0X_position_check2.pdb` multi-MODEL frames via MDAnalysis (protein+probe; detect probe resname from first non-protein residue — cross-check heavy-atom counts per frame; frame counts become the exposure pool). Top-level CLI reads both probes and hands `{probe: (grid, frames)}` downstream.
**Verify:** pytest against the real sample: A00 grid shape 80³ (or actual — record actual), frame counts match on-disk MODEL counts, probe resname detection returns the sample's resname; negative test: GFE dx files are NOT picked.
**Done:** readers validated on the shipped sample; no dependency on cosmdanalyzer code (fence respected).

### Task 3 — exposure + hotspot stage (shared by both modes)
**Files:** `adapted/pyhotspot/{exposure.py,hotspot_stage.py,patches.py}`, `adapted/tests/test_hotspot_stage.py` (+ synthetic fixture npz under `adapted/tests/fixtures/`)
**Action:** (1) `exposure.py`: textbook Shrake–Rupley SASA in numpy (cKDTree neighbor lists; 64 test points/atom; probe radius `SAS_PROBE_RADIUS_A`); atom **exposed** if max-over-pooled-frames SASA ≥ `EXPOSED_SASA_MIN_A2` (documented approximation of the original's exposure test — EXPLORE §8.6). (2) `hotspot_stage.py`: keep voxels ≥ threshold; build exposed-atom pool from frames (mode B: all sample frames; mode A: `EXPOSURE_N_FRAMES` evenly spaced); voxel admissible if within `VOXEL_ADMITTANCE_RADIUS_A` of any exposed heavy atom (cKDTree query_ball_point); DBSCAN (`sklearn`, `eps=DBSCAN_EPS_A`, `min_samples=DBSCAN_MIN_SAMPLES`) on admissible-thresholded voxel coords. Produce per-probe clusters with exact voxel index lists. (3) `patches.py`: per (probe-)cluster: patch residues = residues with any exposed heavy atom within `PATCH_RESIDUE_RADIUS_A` of a cluster voxel (cKDTree; pooled frames). (4) Cross-probe merge: clusters across probes merge when voxel-overlap ≥ `MERGE_OVERLAP_FRACTION` (order-independent union-find over pairwise overlaps; exact voxel sets from npz); merged hotspot carries probe-membership tags (the `spot_probe.toml` analog). **Do NOT** port the original's O(N²) vp-tree approach (EXPLORE §3.6) or its composite score zoo (§3.5) — sizes/GFE descriptors are out of scope.
**Verify:** pytest synthetic fixture: two well-separated gaussian voxel blobs + one exposed-atom slab → exactly 2 hotspots, patch residues correct, merge combines the same blob duplicated across two "probes"; threshold sweep test shows monotone cluster counts.
**Done:** hotspot stage passes synthetic tests; both constant radii used from `constants.py`; every deviation documented in docstrings.

### Task 4 — outputs: APOL markers, spot PDBs, CSV tables
**Files:** `adapted/pyhotspot/{apol.py,run.py}`
**Action:** Write per-probe outputs mirroring oracle conventions (compare on-disk examples in `tmp/cosmd_out/multi/A00/`): `A0X_out.pdb`-style APOL pseudo-atoms (element STP, segment APOL) at hotspot voxel centroids over the last/reference frame; `spots/spotN.pdb` = patch residue atoms (the U-spots source); `.pml` PyMOL loader file; `hotspots.csv` + `hotspot_residues.csv` + `hotspot_voxels.npz` via common/io; params JSON last. CLI `run.py --sample ...` (mode B) / `--trj --top --weights ...` (mode A task 6).
**Verify:** run mode B on the sample: outputs generated under `adapted/out/hotspot/sample/`; `spot_probe.toml`-analog CSV matches merge results; spot PDB atom counts = patch residue atoms.
**Done:** all §4 schema files present for the sample run; viewer files load (PDB parse check via MDAnalysis re-read).

### Task 5 — mode-B oracle comparison report
**Files:** `adapted/pilot/compare_oracle.py`, `adapted/out/hotspot/sample/comparison_report.md` (generated)
**Action:** Compare our sample hotspots vs `tmp/cosmd_out/multi/`: per oracle spot (13 × 2 probe dirs, `spots/spotN.pdb` + `A0X_info.txt`), match to our spots by patch-residue overlap and voxel-centroid distance; report per-spot voxel Jaccard + patch-residue overlap matrix + probe-membership agreement (`spot_probe.toml` vs ours). **Known deviations to state in the report header: radii 3.5 Å (D-4), LOWESS n/a here but pipeline-level notes, exposure-criterion approximation.** No pass/fail hardcode — emit counts + a summary banner.
**Verify:** run the comparison; report exists and is readable; numbers present for all 13 spots.
**Done:** comparison report generated; user checkpoint happens in M4 (with PyMOL eyeball) — M1 completes when the report is generated and spots count is in a plausible range against oracle (rough parity documented).

### Task 6 — mode-A: WHAM-weighted grid builder on lig1
**Files:** `adapted/pyhotspot/{build_grid.py}`, extend `run.py`
**Action:** From `tmp/LFS-hrex/lig1/{v1.pdb,v1.xtc,weights.xvg}`: MDAnalysis Universe; **probe identification per the user's `sdf_receptors.py` selection conventions** (probe molecules = the ligand-type copies; protein = receptor selection; NO HETATM assumption — D-12); per-frame per-copy heavy atoms binned to 1 Å voxels (`bin_positions_to_voxel` pattern) with PBC per-residue wrap (their `DEFAULT_PBC=True` convention); per-frame WHAM weights applied at accumulation; **normalization = per heavy-atom** (the PMAP analog — fraction of (weighted-frame, heavy-atom) instances per voxel; document aggregation deviation: WHAM-weighted mean replaces original "max over runs", single merged stream per D-12); memory-guard before allocation (`check_grid_memory` pattern with `MEMORY_SAFETY_FRACTION`). Assert `n_frames == len(weights) == 30008` (lig1) and sum ≈ 1.0. Output `grids/lig1_OCC.dx` + provenance. **Threshold note:** `OCC_THRESHOLD_LFS` is None → hotspot stage refuses mode A until M4 derives it (D-8) — emit the threshold-sweep helper (cluster counts at k candidate thresholds) but do not lock one.
**Verify:** lig1 grid builds; voxel-weight sum vs expected totals within tolerance (weights-normalized); rerun determinism (same dx hash on a 2,000-frame slice); lig8 same command runs with `n_frames == 50008` asserted (robustness spot-check).
**Done:** production path works on real data with per-lig frame/weight asserts; grid + provenance written; threshold sweep helper ready for M4.

## Verification (module-level)

1. `python -m pytest adapted/tests/` green in `py3`.
2. Sample mode-B run + comparison report regenerated end-to-end in one command.
3. lig1 (30,008 frames) and lig8 (50,008 frames) mode-A checks pass; runtime recorded.
4. Nothing deleted anywhere; `git status` shows only adds/modifications under `adapted/`, `.gitignore`, tests.

## Output

On completion write `adaptplans/1_plan/SUMMARY-M1.md` (frontmatter: files created, constants deviation list, oracle-comparison outcome headline, runtime numbers, open caveats). No commit until the user requests it.
