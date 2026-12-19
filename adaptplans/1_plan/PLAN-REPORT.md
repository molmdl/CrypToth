# PLAN-REPORT — Stage 1: pure-Python CrypToth adaptation onto LFS-HREX (M1–M5)

*Planning stage `adaptplans/1_plan/`, 2026-12-17. This document is the master plan; the
executable module plans are `M1-PLAN.md` … `M5-PLAN.md` in this directory.*

Read with: `DECISIONS.md` (locked gates — binding), `DATA-INVENTORY.md` (verified data
facts), `../0_explore/HANDOFF.md` + `../0_explore/EXPLORE-REPORT.md` (method spec §§2,4,5,6).

---

## 1. Goal (outcome, not tasks)

A validated, pure-Python pipeline that takes the user's LFS-HREX trajectories + WHAM
weights (starting with BRD4 `tmp/LFS-hrex/`) and produces **ranked cryptic-site
hotspot candidates** — per-probe occupancy grids → hotspots (voxels + patch residues +
APOL PDBs) → WHAM-mirror DAIS structural-change machinery → ID/FF scores per hotspot —
with fidelity proven against the original repo's own oracle outputs and with per-stage
provenance JSON, all inside the `py3` conda env under AGENTS.md constraints.

**Must-be-true at stage-1 completion (goal-backward):**

| # | Truth | Verified by |
|---|---|---|
| T1 | `pyhotspot` (mode B) on the shipped 2AM9 sample reproduces the oracle's 13 hotspots structurally (voxel-set comparison report written; deviations documented) | M1 task + user checkpoint |
| T2 | `pyhotspot` (mode A) builds WHAM-weighted grids + hotspots on BRD4 lig1 from raw `v1.xtc`+`weights.xvg` (30,008-frame checks pass) | M1 tasks, MDAnalysis asserts |
| T3 | `pydais` computes per-frame Cα persistence (GUDHI via `PYTHONPATH`), tracks features, and emits valid ID-feature machinery output on a 500-frame lig1 case arm (deterministic; ~2 s/frame) | M2 tasks, rerun-hash check |
| T4 | `pyffscore` joins hotspot residues × ID features into Count/Ave/Cor FF scores on synthetic fixtures and on lig1 pilot data | M3 tasks, unit checks |
| T5 | One runnable entry point per stage; every run writes params/provenance JSON **last** + log under its output dir | all module tasks |
| T6 | No AGPL text copied into any file, except a file that explicitly exercises the D-6 R-port exception — which then carries an AGPL-3.0 header + attribution | code review at end of each module |
| T7 | No file is ever deleted; `tmp/LFS-hrex/` touched read-only | greppable rule + review |

## 2. Package layout (new top-level dir `adapted/` in this repo)

```
adapted/
    __init__.py
    common/
        __init__.py
        constants.py        # shared named constants (spacings, radii, feature dims…)
        weights.py          # load_weights pattern (from user's sdf_receptors.py, user's own code)
        grids.py            # OpenDX read/write (reuse user's write_dx_file pattern), grid math helpers
        provenance.py       # params-JSON-written-last, library-versions, log-under-outdir
        io.py               # CSV/JSON handoff writers/validators (schemas in §4)
    pyhotspot/             # M1
        build_grid.py       # mode A: xtc+pdb+weights -> WHAM-weighted heavy-atom occupancy dx
        read_pmap.py        # mode B: consume maxPMAP_*_nVH.dx + position_check2.pdb (2AM9 validation)
        hotspot_stage.py    # threshold, exposed-atom admittance (cKDTree), DBSCAN, cross-probe merge
        patches.py          # patch residues per hotspot (U-spots tables)
        apol.py             # APOL-STP marker PDBs + spot PDBs + PyMOL .pml
        run.py              # CLI: inputs -> grids, hotspots.csv, residues CSVs, APOL PDBs, provenance
    pydais/                # M2
        ca_frames.py        # trajectory -> per-frame Cα arrays (no per-frame PDB files)
        ph_gudhi.py         # Rips(20 A)->SimplexTree(dim 3)->persistence_pairs; multiprocessing
        track.py            # frame-1-anchored greedy overlap tracking (>0.75, dim-matched)
        pair.py             # case-vs-control pairing (and case-vs-case null pairing)
        idscore.py          # time series, polar transform, MAD, normalize, LOWESS (statsmodels), ID
        residues.py         # feature Cα sets -> residue numbers (change-point tables)
        run.py              # CLI per arm/analysis; deterministic outputs
    pyffscore/             # M3
        join.py             # |ID|>=5 retention, per-residue mean, hotspot join
        scores.py           # Count / Ave.Score / Cor.Score per hotspot
        multirun.py         # 5-run-style averaging w/ >1SD outlier drop (notebook rule)
        run.py
    pilot/                 # M4
        run_pilot.py        # orchestrate M1+M2+M3 on lig1 (and lig8 robustness pass)
        compare_oracle.py   # mode-B comparison report vs tmp/cosmd_out/multi
                            # (file CREATED during M1's mode-B validation task; M4 reuses it)
    weighting/             # M5 (post-pilot)
        subsample.py        # weight-aware frame subsampling (<=500/arm)
        weighted_ff.py      # weighted FF counting and averaging
    tests/                  # adapted/tests/: pytest fixtures + contract tests
```

- None of the fenced originals (`cosmdanalyzer/`, `DAIS/`, `source/`, notebook,
  `Input and Setting Files/`) is imported or modified. They stay reference-only.
- Every generated artifact goes under `adapted/out/<stage>/` (added to `.gitignore` in
  the first execution task — add-only line, no deletions).
- Python version target: the `py3` env (3.12). GUDHI import via `PYTHONPATH=tmp/gudhi_pkg`
  — **no installation** (DECISIONS D-7).

## 3. Module map, dependencies, waves

```
Wave 1:  M1 common+pyhotspot (mode B first, then mode A)
          M3 pyffscore core (develops on synthetic fixtures; no M1/M2 dependency)
Wave 2:  M2 pydais (imports common; runs on BRD4 Cα frames; no M1 dependency)
Wave 3:  M4 pilot integration (needs M1 mode A + M2 + M3)
Wave 4:  M5 weighted extension (after pilot; optional/deferred)
```

- M1 and M2 are algorithmically independent; M3 is pure tabular logic — developable in
  parallel with M1/M2 (waves only gate INTEGRATION points).
- File ownership is disjoint per module dir; `adapted/common/*` is created only by M1
  tasks (first wave) — M2/M3 import it afterward.
- The mode-B oracle comparison (M1 Wave-1 tail; checkpoint) is the fidelity gate for
  the whole pyhotspot stage; if it fails materially, diagnose before M4 builds on it.

## 4. Data-handoff contracts (CSV/JSON; no filename-encoded data — D-10)

| File (per run, under `adapted/out/<stage>/<run>/`) | Schema highlights |
|---|---|
| `grids/<probe>.dx` | OpenDX occupancy grid, 1 Å spacing; header notes normalization + weights |
| `hotspots.csv` | `spot_id, n_voxels, probe_types, patch_n_residues, centroid_x|y|z` |
| `hotspot_residues.csv` | `spot_id, resid, resname` (patch residues; the "U-spots" table) |
| `hotspot_voxels.npz` | per-spot voxel index arrays (exact sets for merge/comparison ops) |
| `dais_frames/<system>.npz` | per-frame Cα coordinates (the "cloud" arm) |
| `dais_features.csv` | `system, frame_t, feature_id, dim, birth, death, n_atoms` (atom sets in `feature_atoms.npz`) |
| `id_features.csv` | `case, control, pair_id, dim, id_score, y_case_1, y_ctrl_1, admitted` |
| `id_residues.csv` | `case, pair_id, resid` (change-point residue attribution) |
| `ff_scores.csv` | `spot_id, count, ave_score, cor_score` (+ `run` column when multi-run) |
| `params_<stage>.json` | **written last**: all constants + versions + input paths + git hash |

All writers/validators live in `adapted/common/io.py` with a small contract test each
(`tests/test_io_contracts.py`) — one place to change a schema, one place to validate.

## 5. Licensing / derivation policy per file (DECISIONS D-6)

- Default header (clean-room files): user's copyright; cites Koseki 2025
  (doi:10.1021/acs.jcim.4c02111) + DAIS (doi:10.1016/j.csbj.2023.05.009) + states
  "independent implementation from method description; not derived from AGPL sources".
- If (and only if) an implementer exercises the user's R-port exception for a specific
  file (permitted for DAIS R scripts / PU-Change-Point.R content), that file's header
  MUST instead carry: AGPL-3.0 + "derivative work of <source script>" + the D-6
  consequence note — and be listed in the module SUMMARY. Prefer the clean path first.
| Original-behavior fidelity notes (smoothing = LOWESS not MARS; gudhi `persistence_pairs`
  vertex sets vs Dionysus cycle locations; 3.5 Å radii; re-derived occupancy threshold) go into
  every affected module docstring and every provenance JSON.

## 6. Execution conventions (binding, all tasks)

- **Testing = stdlib `unittest` ONLY.** pytest is NOT installed in `py3` and installing is
  forbidden (AGENTS.md). Write tests as plain `unittest.TestCase` classes (no
  pytest-style fixtures/imports). Run: `python -m unittest discover -s adapted/tests
  -p 'test_*.py' -v`. Any `python -m pytest ...` mention in a module plan means this
  recipe. User-confirmed 2026-12-17: no pytest in this env.

- `py3` env; run scripts with `python -u ...` when logging to file (buffered-log lesson).
- Defaults as named constants in `adapted/common/constants.py`; nothing hardcodes frame
  counts, protein sizes, or residue ranges (D-12).
- Memory guard before grid/PH allocation (pattern: `check_grid_memory`, `MEMORY_SAFETY_FRACTION`).
- Logs + outputs under the run's output dir; overwrite-in-place; **never delete** anything.
- `tmp/LFS-hrex/` files are read-only symlinks: open modes only, never move/rename/delete.
- Citations in every public docstring; deviations named there too.

## 7. Open gates (tracked, not blocking for waves 1–3)

- t1 repeats → enable the t0-vs-t1 DAIS null test (currently deferred, D-2).
- Water-only control ensemble → enable true case-vs-control ID validation (postponed, D-2).
- ligMQO completion → extend the probe set.
- Calibration on pilot (D-8): occupancy threshold (target ≈20–30 raw clusters on lig1);
  |ID| ≥ 5 retention scale check. Empirically decided in M4, recorded in provenance.
- Feature dims default: H1+H2 (`FEAT_DIMS = (1, 2)`) mirroring the paper — it stays a
  named constant; noted here because it was not a kickoff gate (report §6 checklist item).

## 8. What this stage does NOT plan

- Any MD/simulation work, any GROMACS/AmberTools usage (analysis-only; a gmx one-off,
  if ever needed, would be an explicit human-gate task — none is currently foreseen).
- The water-control MD production (user's domain; spec note preserved in DECISIONS D-2).
- Formal GUDHI env inclusion (deferred, D-7). Distribution licensing (open item, D-6).
- Score-zoo replicas (chapter-2 protrusion/convexity/etc.): NOT needed for the
  cryptic-site ranking (EXPLORE-REPORT §3.5) — skipped deliberately.

## 9. Module plans (execution order)

| Plan | Scope | Wave |
|---|---|---|
| `M1-PLAN.md` | `common/` + `pyhotspot/` (mode B oracle validation + mode A production) + contract tests | 1 |
| `M3-PLAN.md` | `pyffscore/` on fixtures (parallel to M1/M2) | 1–2 |
| `M2-PLAN.md` | `pydais/` (Cα frames, GUDHI PH, tracking, matching, ID machinery) | 2 |
| `M4-PLAN.md` | pilot integration on lig1 (+lig8 robustness), oracle-comparison report, checkpoints | 3 |
| `M5-PLAN.md` | WHAM-weight-aware extension (post-pilot, labeled methodological contribution) | 4 |

## 10. Stage 2 (apo control) — pointer

Stage-2 planning lives in `adaptplans/2_apo_control/`: executable plan `2-PLAN.md`
(apo control arms + REAL weighted-primary case-vs-control for ALL 10 probes, uniform-mirror
sidecar, apo-vs-apo machinery null, FF joins to the 52 merged fullset spots), plus
`FLOWCHARTS.md`, `REPORT-FULL.md`, `REPORT-BRIEF.md` (number skeletons to be filled in
stage 2). The §7 open gate "water-only control ensemble" is discharged by the user-provided
apo cMD control (DECISIONS D-15; D-2 un-postponed); the t1-repeat null gate stays
deferred. `ID_RETENTION_MIN`/`ADMIT_GATE` are unchanged by stage 2 (contingency protocol:
report + flag, never silently retune).
