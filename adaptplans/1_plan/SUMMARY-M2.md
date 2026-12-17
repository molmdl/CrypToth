# SUMMARY-M2 — `pydais/` (Cα frames → GUDHI PH → tracking → ID machinery)

*Execution summary for `adaptplans/1_plan/M2-PLAN.md`, 2026-12-17.
Binding context: `DECISIONS.md` (D-2/D-3/D-5/D-6/D-7/D-12), `DATA-INVENTORY.md`,
`PLAN-REPORT.md`, `EXPLORE-REPORT.md` §5/§8, `PRELIM-TEST.md` §5.
All paths are repo-relative (DECISIONS path hygiene).*

## 1. Outcome

M2 is complete and green.  The `adapted/pydais/` package runs the full
DAIS structural-change machinery on real BRD4 lig1 data: MDAnalysis Cα
extraction (121 Cα, 30,008-frame merged t0 stream, rotated-fit coordinates
used as-is), per-frame GUDHI Vietoris–Rips persistence via
`PYTHONPATH=tmp/gudhi_pkg` (never installed), frame-1-anchored greedy
tracking, case/control pairing, polar transform with the `arctan2` fix,
case-referenced normalization, the 5-MAD outlier rule, statsmodels LOWESS
smoothing, signed ID scores with admission gate, and residue attribution
through the M1 `common/io` schemas.  All 26 M2 tests pass.  The 100-frame
smoke and both disjoint 500-frame arms (`lig1_t0a`, `lig1_t0b`) completed,
and the paired pseudo-null report is in `adapted/out/dais/lig1_null/`.
Reruns of the 100-frame smoke, both 500-frame arms, and the pair produced
byte-identical scientific outputs.  This is **plumbing/machinery
validation only** (D-2): no water control and no t1 repeat exist, so no
ID-score method-validation claim is made.

## 2. Files created

### Source

```
adapted/pydais/__init__.py
adapted/pydais/ca_frames.py
adapted/pydais/ph_gudhi.py
adapted/pydais/track.py
adapted/pydais/pair.py
adapted/pydais/idscore.py
adapted/pydais/residues.py
adapted/pydais/run.py
```

### Tests

```
adapted/tests/test_ca_frames.py      (4 tests)
adapted/tests/test_ph_gudhi.py       (3 tests)
adapted/tests/test_track.py          (5 tests)
adapted/tests/test_idscore.py        (10 tests)
adapted/tests/test_residues.py       (4 tests)
```

### Generated artifacts (gitignored `adapted/out/`)

```
adapted/out/dais/lig1_smoke100/      # 100-frame full-speed smoke + rerun
adapted/out/dais/lig1_t0a/           # 500 frames, phase offset 0
adapted/out/dais/lig1_t0b/           # 500 frames, phase offset 30
adapted/out/dais/lig1_null/          # pair + pseudo-null report
adapted/out/dais/tests/              # test-owned fixtures/outputs
```

Per arm: `dais_frames/<system>.npz`, `dais_features.csv`,
`feature_atoms.npz`, `dais_series.npz`, `run_fingerprint.json`,
`params_pydais.json` (written last), `pydais.log`.

Per pair: `dais_pairs.csv`, `id_features.csv`, `id_residues.csv`,
`id_series.npz`, `id_top20_positive.csv`, `id_top20_negative.csv`,
`pair_report.json`, `pseudo_null_report.md`, `run_fingerprint.json`,
`params_pydais.json` (last), `pydais_pair.log`.

No `adapted/common/*` file was edited.  The M2 constants were already
present in `adapted/common/constants.py`; all values were checked against
M2-PLAN (`FEAT_DIMS=(1,2)`, `RIPS_MAX_EDGE_LENGTH_A=20.0`,
`SIMPLEX_TREE_MAX_DIM=3`, `OVERLAP_ACCEPT=0.75`, `N_ARM_FRAMES=500`,
`ID_GRID_POINTS=100`, `MAD_SCALE=0.67449`, `MAD_K_OUT=5.0`,
`LOWESS_FRAC=0.2`, `ADMIT_GATE=0.05`, `ID_RETENTION_MIN=5.0`,
`MULTIRUN_SD_DROP=1.0`).

## 3. Implementation notes and deviations

1. **Cα extraction (Task 1).**  Selection is `protein and name CA`
   (121 residues on lig1; count is topology-derived, never assumed).
   Coordinates are used exactly as stored: the user's rotated-fit,
   merged 8-replica t0 stream, no demux, no re-alignment, no weights
   (D-5/D-12).  A Cα with missing/non-positive `resid` raises; there is
   no Pickup_Atoms-style auto-creation.  Uniform even sampling uses
   `floor(i*n/count)` with a phase offset; the two 500-frame subsets use
   offsets 0 and `30008//(2*500)=30` and are asserted disjoint.
2. **Persistence (Task 2).**  `RipsComplex(max_edge_length=20)` →
   `SimplexTree(max_dimension=3)` → `persistence()` →
   `persistence_pairs()`.  Feature locations are the union of birth- and
   death-simplex vertices — a documented deviation from Dionysus
   representative-cycle locations (EXPLORE §5/§8), not bit-identical but
   serving the same matching role.  Essential/H0 pairs are dropped;
   `death > birth` required.  `import_gudhi()` raises an actionable
   `PYTHONPATH=tmp/gudhi_pkg` message (never pip).  The memory guard
   scales the measured 1.2 GiB/250-Cα cost cubically and caps workers by
   `MEMORY_SAFETY_FRACTION` of available RAM, CPU count, and frame count.
3. **Tracking (Task 3).**  Frame-1-anchored, dim-matched, strict
   `> 0.75` overlap, greedy descending overlap with one-to-one assignment
   per frame (deterministic tie-breaks).  First unmatched frame stops the
   series permanently (NA after); no second-best/revival.  The =0.75
   boundary is explicitly tested as rejected.
4. **Pairing (Task 4a).**  Same strict overlap rule between frame-1
   anchor sets, one-to-one greedy.  Unmatched case anchors are retained
   as novel features with `control_anchor_id = None`; they are written to
   `dais_pairs.csv` and are not fabricated into ID scores.
5. **ID score (Task 4b).**
   - `r=√(b²+d²)`, `θ=arctan2(d−b, b)`; the two-argument arctangent is
     defined at `b=0` and explicitly avoids the original's singularity
     (EXPLORE §3.3).
   - `r0` = CASE-arm first matched value for **both** arms:
     `y_case=r_case/r0`, `y_ctrl=r_ctrl/r0` (M2-PLAN; makes the admission
     gate meaningful).  `z=θ−θ0` uses each arm's own first θ and is
     diagnostics-only.
   - 5-MAD rule on normalized y and z; outliers dropped from the fit and
     recorded.  See §4 for the R-consult/licensing path.
   - LOWESS (`statsmodels`, `frac=0.2`, `it=0`) replaces `earth()`/MARS
     (D-3).  `it=0` is the interpretation of the plan's `it=NULL` (no
     robust reweighting).  The implementation fits LOWESS at observed
     abscissae and then interpolates onto the common grid; this avoids a
     statsmodels 0.14 `xvals` defect that returns NaNs when grid points
     coincide with observed x values.
   - **Common-grid deviation:** the 100-point grid spans the overlapping
     observed range `1 .. min(n_case, n_ctrl)` (capped by arm length),
     not 07P's fixed 1..500 prediction range.  GUDHI vertex-set tracks
     are often short (see §7); extrapolating a 1–10-frame track across
     500 frames manufactured |ID| values in the thousands.  The observed
     grid keeps the pseudo-null sane (median |ID| ≈ 2.24) and never
     invents post-stop NA values.  This choice should be kept consistent
     in M4.
   - `ID = Σ_grid (y_case − y_ctrl)` is signed.  `admitted` and the CSV
     `y_case_1`/`y_ctrl_1` use the first **smoothed** grid values (07P
     uses `fitted.y[i,1]`), with strict `|Δ| < 0.05`.
   - `id_features.csv` contains scored (matched) pairs; novel/unmatched
     pairs remain in `dais_pairs.csv`.  Top-±20 signed tables are written
     through `common/io`.
6. **Residues (Task 5).**  Only participating Cα indices are mapped
   through the CASE-arm frame-1 `resids` vector; no sequence/proximity
   expansion.  Default `mode="union"` maps the union of the case and
   control frame-1 participating sets (both are the pair's participating
   sets, and the handoff uses CASE numbering); `case` and `intersection`
   modes are available for sensitivity analyses.  Unmatched novel case
   features map their case set.  `id_residues.csv` contains all 84 case
   pairs (309 rows); M3's join to the 35 scored `id_features` rows
   naturally ignores unscored novel pairs.
7. **Uniform mirror (D-5).**  No WHAM weights are used anywhere in M2;
   weight-aware subsampling/counting is M5.

## 4. R-consult path (D-6)

**Taken: YES, scoped to the polar/outlier semantics.**  The D-6
R-consult exception was exercised for `adapted/pydais/idscore.py`:

- `DAIS/source/R-script_parallel computing/07-pickup-point_vs_case.R`,
  `my_outlier` (source lines ~19–27): median, MAD × 0.67449, strict
  ±5·MAD bounds, outside values set to NA.  These semantics are ported
  and the file carries an **AGPL-3.0 derivative-work header** naming the
  source script and the D-6 consequence.
- `05-Convert-Polar.R` was consulted for the polar/normalization context;
  the implementation follows M2-PLAN instead (`arctan2`, case-referenced
  r0), not a literal port.  `04P-PU-Coord.R` and
  `06-polar-analyses_vs_case.R` were inspected to confirm the tracked
  series/grid context.  `02P-Position-Detector.R`,
  `03-Case-Contl_Common.R`, and `08-change-point.R` were inspected while
  checking matcher/residue context; **no code was ported from them** —
  `track.py`, `pair.py`, and `residues.py` are clean-room from
  EXPLORE-REPORT §5 + M2-PLAN and retain clean-room headers.
- `idscore.py` is the only AGPL-3.0-derivative file.  No AGPL source text
  was copied into any other file.  Koseki 2025
  (doi:10.1021/acs.jcim.4c02111) and the DAIS paper
  (doi:10.1016/j.csbj.2023.05.009) are cited in every public module
  docstring with the deviation notes above.

## 5. Verification

### Test recipe (stdlib `unittest`, pattern-restricted per concurrent-M3 rule)

```
PYTHONPATH=tmp/gudhi_pkg python -m unittest discover -s adapted/tests \
    -p 'test_ca_frames.py' -v     # 4 OK
PYTHONPATH=tmp/gudhi_pkg python -m unittest discover -s adapted/tests \
    -p 'test_ph_gudhi.py' -v      # 3 OK
PYTHONPATH=tmp/gudhi_pkg python -m unittest discover -s adapted/tests \
    -p 'test_track.py' -v         # 5 OK
PYTHONPATH=tmp/gudhi_pkg python -m unittest discover -s adapted/tests \
    -p 'test_idscore.py' -v       # 10 OK
PYTHONPATH=tmp/gudhi_pkg python -m unittest discover -s adapted/tests \
    -p 'test_residues.py' -v      # 4 OK
```

**Total: 26 tests, all green.**  Coverage includes the 50-frame Cα slice
(shape `(50,121,3)`, resids, byte-identical NPZ rerun, data-derived
30,008/50,008 handling and disjoint phase offsets); synthetic circle
(one finite H1, no H2 at the test scale) and a real 25-frame lig1 PH
slice (feature/atom-set consistency, ≥dim+2 vertices); tracking movement,
truncation, strict 0.75 boundary, one-to-one collision resolution and
series NPZ round-trip; identical-arm ID=0, +20% growing-radius sign and
>5 scale, case-r0 gate, MAD injection/drop, no-extrapolation grid and
byte-identical CSV/NPZ outputs; residue mapping modes, no expansion and
out-of-range rejection.

### Real-data commands

```
PYTHONPATH=tmp/gudhi_pkg python -u -m adapted.pydais.run \
    --system lig1_smoke100 --top tmp/LFS-hrex/lig1/v1.pdb \
    --trj tmp/LFS-hrex/lig1/v1.xtc --n-frames 100 --frame-offset 0

PYTHONPATH=tmp/gudhi_pkg python -u -m adapted.pydais.run \
    --system lig1_t0a --top tmp/LFS-hrex/lig1/v1.pdb \
    --trj tmp/LFS-hrex/lig1/v1.xtc --n-frames 500 --frame-offset 0
PYTHONPATH=tmp/gudhi_pkg python -u -m adapted.pydais.run \
    --system lig1_t0b --top tmp/LFS-hrex/lig1/v1.pdb \
    --trj tmp/LFS-hrex/lig1/v1.xtc --n-frames 500 --frame-offset 30
PYTHONPATH=tmp/gudhi_pkg python -u -m adapted.pydais.run \
    --pair lig1_t0a lig1_t0b --pair-out adapted/out/dais/lig1_null \
    --pseudo-null
```

## 6. Timings, memory, determinism

BRD4 lig1 has **121 Cα** (not the 250-Cα smoke-test size), so the absolute
per-frame cost is lower than the PRELIM-TEST §5 reference.  Final
provenance values (rerun of each arm/pair):

| Run | Frames | PH workers | PH wall | Total wall | PH s/frame (wall) | Mean CPU s/frame | Max child RSS |
|---|---:|---:|---:|---:|---:|---:|---:|
| `lig1_smoke100` | 100 | 32 | 3.10 s | 3.68 s | 0.031 | 0.842 | 122,360 KiB (119.5 MiB) |
| `lig1_t0a` | 500 | 32 | 13.35 s | 14.51 s | 0.027 | 0.832 | 130,656 KiB (127.6 MiB) |
| `lig1_t0b` | 500 | 32 | 12.94 s | 14.09 s | 0.026 | 0.804 | 131,012 KiB (127.9 MiB) |
| pair/null | — | — | — | 0.62 s | — | — | — |

Memory guard for these runs: 0.136 GiB estimated per worker,
`MEMORY_SAFETY_FRACTION=0.75`, ~231 GiB available, memory cap 100/500
(workers were CPU-capped at 32).  The measured per-worker peaks are
consistent with the estimate; 32 workers at the largest observed peak
correspond to roughly 4.0 GiB aggregate.  For proteins much larger than
250 Cα, the cubic guard reduces workers and the constant must be
re-checked before a full run.

**Determinism evidence.**  Every run writes `run_fingerprint.json`, a
SHA-256 manifest of the scientific CSV/NPZ products plus static metadata
(frame indices, constants, versions, counts).  It deliberately excludes
`params_pydais.json`, whose timings and UTC timestamp are expected to
change.  Rerunning the 100-frame smoke, both 500-frame arms, and the pair
produced **byte-identical fingerprints** (diff clean).  The 100-frame
smoke product hashes after rerun were:

```
c6cdf54733aa7172914ebb67ed99d228f0cbaaead273407fdb50aad1261355ee  dais_frames/lig1_smoke100.npz
9d61f60a476aeec614e81300053d45de3e2180c06ca8efa798a6eb0990741c8e  dais_features.csv
6fd027f131f7ad1f0dc1e5075976e7bf23d39f13c07673b7611aab9e082e2add  feature_atoms.npz
e2abfaa0f07793d6b84a309e3dd673318cd0d53302bdba022e67145b6c10594c  dais_series.npz
```

The two 500-frame index sets are disjoint (0 shared indices):
A starts `[0, 60, 120, 180, 240]`; B starts `[30, 90, 150, 210, 270]`;
A ends at 29,947, B at 29,977 (0-based source indices).

## 7. Pseudo-null headline (MACHINERY CHECK — not method validation)

`lig1_t0a` vs `lig1_t0b`: 84 case anchors, **35 matched pairs**, 49
novel/unmatched; 35 scored; **32 admitted**.  Signed IDs span
−10.96…+6.24; |ID| quantiles (NumPy linear):

| subset | min | 25% | 50% | 75% | 90% | 95% | 99% | max |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| all matched | 0.218 | 1.347 | 2.237 | 4.180 | 5.076 | 6.988 | 10.199 | 10.959 |
| admitted | 0.218 | 1.263 | 2.129 | 3.863 | 4.378 | 4.680 | 5.816 | 6.244 |

Signed ID quantiles (all matched): min −10.959, 25% −2.684, median
+1.065, 75% +2.129, 90% +3.892, 95% +4.736, 99% +5.895, max +6.244.

This is a **pseudo-null machinery check** on two disjoint subsets of the
same t0 arm (D-2), not ID-score validation.  It demonstrates finite,
sane-shaped outputs and determinism only.

## 8. Notes for M4

1. **Short tracks are the main methodological caveat.**  Birth/death
   vertex sets contain only ~3–7 Cα, so the strict 0.75 matcher often
   finds no continuation: on `lig1_t0a`, 49/84 anchor series stop at
   frame 1, median length is 1, max 9 (t0b: 56/87 at length 1, max 14).
   Only 35/84 case anchors pair across the two subsets.  This is a
   property of the documented GUDHI location proxy, not a tracking bug.
   If M4 finds the retained ID set too sparse, a richer location
   representation (e.g. cocycle/cycle-like sets) is a **methodological
   change** requiring an explicit decision; do not silently loosen the
   0.75 rule.
2. **Keep the observed-range grid.**  Reverting to a fixed 1..500 grid
   with these short tracks reintroduces extrapolation artifacts (the
   pre-deviation pseudo-null median |ID| was ~260, max ~2841).  The
   common observed grid is part of the M2 plumbing contract.
3. **D-8 scale check.**  On the pseudo-null, admitted median |ID| is
   2.13 and max 6.24, so the published |ID| ≥ 5 retention threshold is
   the same order but will retain only a small tail.  Calibrate/document
   this on the pilot; do not interpret pseudo-null retention as method
   validation.
4. **M3 join.**  `id_features.csv` (35 scored rows) joins
   `id_residues.csv` (309 rows over all 84 case pairs) on
   `(case, pair_id)`; novel pairs have no score row.  `dais_pairs.csv`
   carries the full matched/novel map.  Residue mode is `union` by
   default; `case`/`intersection` are available if M4 needs a
   sensitivity check.
5. **Validation gates unchanged (D-2).**  No water control and no t1
   repeat; true case-vs-control ID validation and the t0-vs-t1 null test
   remain future gates.  The pseudo-null report must not be cited as
   method validation.
6. **Licensing.**  `idscore.py` is AGPL-3.0 derivative (D-6 exception);
   any distribution must carry AGPL-3.0 + attribution for that file and
   combined works.
7. **Next data scale.**  lig8 has 50,008 frames; all counts are
   data-derived, and the memory guard re-evaluates Cα count/available
   RAM.  Full-length lig8 PH should be budgeted with the measured
   ~0.8 CPU s/frame at 121 Cα (and re-measured at its own size).

## 9. Compliance

- No installs, no `sudo`, no deletions by any mechanism (including
  `__pycache__` left in place), no modifications to `tmp/`,
  `tmp/LFS-hrex/`, `cosmdanalyzer/`, `DAIS/`, `source/`,
  `CrypToth.ipynb`, `Input and Setting Files/`, `adapted/common/*`,
  `adapted/pyhotspot/*`, `adapted/pyffscore/*`, `adapted/weighting/`, or
  `adapted/pilot/*`.
- No git commits.  All changes are in the working tree.
- GUDHI 3.13.0 was used only via `PYTHONPATH=tmp/gudhi_pkg` (D-7).
- Tests were run with pattern-restricted discovery so the concurrently
  executing M3 test file could not interfere.