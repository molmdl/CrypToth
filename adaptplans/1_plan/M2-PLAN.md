# M2-PLAN — `pydais/` (Cα frames → GUDHI persistence → tracking → ID machinery)

*Module plan of `adaptplans/1_plan/`. Binding context: `DECISIONS.md` (D-2/3/5/6/7/12/13),
`PLAN-REPORT.md` §2/§4/§6. Method spec: `../0_explore/EXPLORE-REPORT.md` §5 (precise DAIS core),
`../0_explore/PRELIM-TEST.md` §5 (GUDHI smoke test evidence).*
*Wave 2. Depends on: M1 Task 1 (`adapted/common/*`). Independent of M1 Tasks 2–6.*

## Objective

The structural-change analysis arm, clean-room from the DAIS method description: per-frame
Cα persistent homology (GUDHI, `PYTHONPATH=tmp/gudhi_pkg` — never installed, D-7) →
frame-1-anchored feature tracking → case-arm series machinery (polar transform, MAD,
normalization, **LOWESS** smoothing per D-3) → ID-score computation with admission gate →
residue attribution. True case-vs-control ID validation is gated (D-2); this module is
**plumbing-validated**: end-to-end on real lig1 Cα frames, deterministic, correct schemas,
with a documented pseudo-null (two disjoint 500-frame subsets of the same arm) run in M4.

**Constants (added to `adapted/common/constants.py`, keep M2 ones here if M1's file not yet created):**

```python
FEAT_DIMS               = (1, 2) # H1+H2, mirrors paper (report §6 checklist); sensitivity knob
RIPS_MAX_EDGE_LENGTH_A  = 20.0   # EXPLORE §5 (smoke-tested at 250 Ca: ~2 s/frame, 1.2 GB)
SIMPLEX_TREE_MAX_DIM    = 3      # persistence_pairs needs births in dims <=2 (HANDOFF M2 skeleton)
OVERLAP_ACCEPT          = 0.75   # |A∩B| / max(|A|,|B|), dim-matched, greedy best
N_ARM_FRAMES            = 500    # pilot uniform subsample/arm (D-5; weighting variant = M5)
ID_GRID_POINTS          = 100    # EXPLORE §5
MAD_SCALE               = 0.67449; MAD_K_OUT = 5.0   # 5-MAD outlier rule (05/07P)
LOWESS_FRAC             = 0.2    # DEFAULTS: documented substitute for earth()/MARS (D-3)
ADMIT_GATE              = 0.05   # |y_case(1) − y_ctrl(1)| < 0.05
ID_RETENTION_MIN        = 5.0    # used by M3; verify scale on pilot (D-8)
```

## Tasks

### Task 1 — Cα frame extraction (no per-frame PDB files)
**Files:** `adapted/pydais/{__init__,ca_frames}.py`, `adapted/tests/test_ca_frames.py`
**Action:** `Universe(v1.pdb, v1.xtc)`; Cα selection by name (MDAnalysis; the trajectory is rotated-fit upstream — use coordinates as-is per D-12, document that in the docstring); uniformly subsample `N_ARM_FRAMES` frames **data-derived** (lig1 t0 stream: 30,008 → 500 evenly spaced; NEVER assume count); write `dais_frames/<system>.npz` (coords float32 per frame + resids vector). Also write a `resid` col from the topology — residue numbering is what U-spots/CC tables must carry (raise if a Cα atom lacks resid — no auto-anything; the original's Pickup_Atoms auto-create footgun is a known bug, EXPLORE §3.3).
**Verify:** pytest on a 50-frame slice: shapes (50, N_ca, 3), resids match topology, deterministic subsample indices (same seed/input → same indices).
**Done:** one npz per arm; frame/weight independence noted (weights not used at all in D-5 pilot mode; M5 submodule owns them).

### Task 2 — per-frame persistence with locations + multiprocessing
**Files:** `adapted/pydais/ph_gudhi.py`, `adapted/tests/test_ph_gudhi.py`
**Action:** Per frame: `gudhi.RipsComplex(points=..., max_edge_length=RIPS_MAX_EDGE_LENGTH_A` → `create_simplex_tree(max_dimension=SIMPLEX_TREE_MAX_DIM)` → `st.persistence()` → `st.persistence_pairs()`; keep pairs in `FEAT_DIMS` with death > birth (essential/dim-0 dropped unless FEAT_DIMS includes 0); participating-atom set = **vertices of birth ∪ death simplices** (documented DEVIATION vs Dionysus cycle locations — EXPLORE §5/§8: not bit-identical but same matching role; robust at the generous 0.75 threshold). Multiprocessing over frames with **memory-guarded worker cap** (measured ≈ 1.2 GB peak/frame at 250 Cα — cap workers = fraction of available RAM; re-check constant before >400-Cα proteins). `import gudhi` must come from a small wrapper raising a clear message if `PYTHONPATH=tmp/gudhi_pkg` is missing (point to D-7; never pip-install).
**Verify:** pytest on a synthetic circle (30 points): exactly one dominant dim-1 feature, no dim-2; on a 25-frame lig1 slice: features CSV + `feature_atoms.npz` (frame_t, feature_id, dim, birth, death, atom-index sets) consistent — each pair's atom set has ≥ dim+2 distinct vertices.
**Done:** mp runs over 100 lig1 frames in py3 without install; timing/peak-RSS recorded in provenance.

### Task 3 — within-system feature tracking
**Files:** `adapted/pydais/{track.py}`, `adapted/tests/test_track.py`
**Action:** Track forward from frame-1 anchors: for each anchor feature k (frame 1), for each t>1, choose the frame-t feature (same dim) maximizing `|A∩B|/max(|A|,|B|)`; accept if > `OVERLAP_ACCEPT`; anchor's series continues with (birth_t, death_t); **unmatched in any frame → the series STOP there (NA after)** — do not invent matches, no second-best continuation. Greedy order: by descending overlap, one-to-one per frame (original matcher semantics; report §5).
**Verify:** pytest synthetic: two-frame sets where the obvious match moves → tracked; a vanishing feature → series truncates with NA; overlap boundary cases (>0.7500 accepts; =0.75 rejects).
**Done:** per-system `dais_features.csv` + series table usable by Task 4.

### Task 4 — pairing, polar transform, MAD, LOWESS smoothing, ID score, admission
**Files:** `adapted/pydais/{pair.py,idscore.py}`, `adapted/tests/test_idscore.py`
**Action:** (1) `pair.py`: greedy anchor-set pairing between two systems (case vs control — same `OVERLAP_ACCEPT`, dim-matched); unmatched case features retained with NA control (novel features). (2) `idscore.py` per matched pair: series r_t=√(b²+d²), θ_t = arctan2(d−b, b) (**avoids the original's b=0 singularity bug**, EXPLORE §3.3 — note in docstring); MAD outlier rule `MAD_SCALE`/`MAD_K_OUT` (drop outliers, record indices); normalization **y_t = r_t / r₀ with r₀ = CASE-arm first value, and y_ctrl likewise referenced to the case r₀** (this makes the admission gate meaningful); z_t = θ_t − θ₀ stored for diagnostics only; resample to `ID_GRID_POINTS` via LOWESS (`statsmodels`, `frac=LOWESS_FRAC`, it=NULL — D-3 substitute; run LOWESS on both y series, subtract, `ID = Σ grid (y_case − y_ctrl)` SIGNED); admission `|y_case(1) − y_ctrl(1)| < ADMIT_GATE`. **IMPORTANT — disambiguation rule:** if the exact r₀ referencing or MAD/gating semantics of DAIS 05/07P cannot be pinned from EXPLORE-REPORT §5 alone, consult `DAIS/` R scripts directly (ALLOWED under D-6 exception for R components) and port faithfully, switching the file to an AGPL-3.0-derivative header + noting each ported line-range; record which path was taken in provenance.
**Verify:** pytest deterministic fixtures: (a) two identical arms (same frames vs themselves) → every ID == 0 (within 1e-9), admitted=True; (b) arm whose circle radius grows +20% vs constant arm → ID with expected sign and |ID| > 5-scale plausibility; (c) MAD outlier injected → dropped, recorded. Rerun-hash determinism test (fixed subsample → identical CSV bytes).
**Done:** `id_features.csv` (all §4 columns incl. `y_case_1`, `y_ctrl_1`, `admitted`) + top-±20 summary tables (signed ranking) written via common/io.

### Task 5 — residue attribution
**Files:** `adapted/pydais/residues.py`, `adapted/tests/test_residues.py`
**Action:** Map each (case, control) pair's participating Cα atom-index sets → resids using the frame-1 `resids` vector of Task 1 → `id_residues.csv` (`case, pair_id, resid`) using CASE-arm numbering (topology numbering is authoritative; consistent-numbering dependency noted from D-12).
   **Verify:** pytest: index→resid mapping correctness against fixture npz; no auto-expansion of atom sets (only participating indices).
   **Done:** change-point analog tables flow into M3 unchanged.

### Task 6 — arm runbook + determinism pass on real data
**Files:** `adapted/pydais/run.py`
**Action:** CLI: `python -m adapted.pydais.run --system lig1_t0a --trj tmp/LFS-hrex/lig1/v1.xtc --top .../v1.pdb` → runs Tasks 1–5 for one arm; plus `--pair A B` mode consuming two arms. Run: (a) 100-frame full-speed smoke (record s/frame vs PRELIM §5 expectations), (b) two disjoint 500-frame lig1 subsets (`lig1_t0a`, `lig1_t0b`) end-to-end + paired → pseudo-null report (ID distribution summary; label it MACHINERY CHECK, not method validation — D-2 note).
**Verify:** both runs complete; provenance JSON (versions, thresholds, timings, frame indices) written last; rerun of (a) → identical outputs.
**Done:** deterministic pipeline on real BRD4 data, no control required; null-report summary in `adapted/out/dais/lig1_null/`.

## Verification (module-level)

1. `python -m pytest adapted/tests/` green (M1 + M2 tests).
2. All D-3/D-6 fidelity deviations restated in module docstrings + provenance.
3. Timings recorded; memory cap respected (worker count documented in provenance).
4. No R execution anywhere; any D-6 R-consult documented in SUMMARY.

## Output

`adaptplans/1_plan/SUMMARY-M2.md` (files, deviations exercised, R-consult path taken or not, timings, determinism evidences). No commit until requested.
