# REPORT-FULL — Stage 2: REAL case-vs-control comparison on the apo control (weighted primary, all 10 probes)

*`adaptplans/2_apo_control/`, planned 2026-12-19. Method report of the adapted CrypToth
pipeline stage 2. The bracketed `FILL:` prompt spans (results sections only) are replaced
with measured values by the stage-2 executor (T6 of `2-PLAN.md`); fixed prose is not
reworded.*

Method references: Koseki et al. 2025 (J. Chem. Inf. Model. 65:5567,
doi:10.1021/acs.jcim.4c02111) — hereafter "the CrypToth paper" — and the DAIS paper
(Comput. Struct. Biotechnol. J. 21:2950, doi:10.1016/j.csbj.2023.05.09). Every section of
this report inherits the deviation register in §4; the pipeline flowcharts (original vs.
adapted) are in `FLOWCHARTS.md`; the decision record is `adaptplans/1_plan/DECISIONS.md`
(D-15 and the D-2 un-postpone note).

---

## 1. Purpose and scope

Stage 1 delivered the pure-Python CrypToth adaptation (`adapted/`) with plumbing-validated
machinery (M1–M5): WHAM-weighted occupancy grids, 10-probe hotspots merged into **52 BRD4
hotspots**, DAIS ID machinery (GUDHI persistence, tracking, pairing, ID scores), FF scoring,
and a WHAM weight-aware extension (M5) — all labeled `machinery_null` because no control
arm existed. Stage 2 adds the missing control and produces the **first REAL
case-vs-control comparison**:

- a uniform, unweighted **apo control arm** from the user-provided apo cMD ensemble;
- **weighted-primary** case arms (WHAM-stratified 500-frame picks, M5 machinery) for all
  10 completed probes, paired against the apo control;
- an all-probes **uniform-mirror sidecar** (published-method semantics) for validation
  traceability;
- an **apo-vs-apo machinery null** on the control ensemble;
- FF joins of the real ID results to the **52 merged fullset hotspots**
  (per-(probe, merged-site) table + ranking), with per-lig pre-merge joins as sidecars.

Out of scope, unchanged from stage 1: any simulation/MD production, demuxing (D-15 §3),
multi-run t1/t2/t3 averaging (awaits the user's repeats), and any constant retuning.

## 2. Method (adapted)

### 2.1 Roles (original -> adapted; details in `FLOWCHARTS.md` §3)

| CrypToth role | Original | This stage |
|---|---|---|
| Case ensemble per probe | MSMD co-solvent windows, 500 Cα frames | merged 8-replica HREX t0 stream (no demux), WHAM-stratified 500-frame pick (`ligN_w0a`, phase 0) |
| Control ensemble | 5 × 5 ns water runs per probe (500 frames) | apo cMD ensemble: uniform even 500-frame pick (`apo_ctrl`) |
| Case-vs-control comparison | unweighted, run-per-run | **weighted primary** `pair(ligN_w0a, apo_ctrl)`; uniform-mirror sidecar `pair(ligN_t0a, apo_ctrl)` |
| U-spots join table | per-probe manual residue tables | the 52 merged fullset spots (`adapted/out/pilot/fullset/hotspot_residues.csv`); per-lig pre-merge sidecars |
| Validation cases | (implicit) | machinery nulls only: stage-1 t0a-vs-t0b and M5 w0a-vs-w0b pseudo-nulls, plus the new apo-vs-apo null |

### 2.2 Control-arm semantics (settled wording — reproduce verbatim)

The apo control is **8 independently equilibrated 1 µs runs from the same initial
structure, 100 ps output stride, concatenated; protein-only; no reweighting.** The control
arm `apo_ctrl` is a uniform even-spaced 500-frame Cα pick across the concatenated
80,008-frame stream. Two further pairwise-disjoint 500-frame arms (`apo_null_a`,
`apo_null_b`) are reserved for the machinery null; none overlaps `apo_ctrl`.
The construct is IDENTICAL to the HREX case arms (121 Cα, resid 1–121, identical Cα
resname sequence to `lig1`), asserted before any pairing.

**Asymmetry statement (by design, D-15 §1):** the case arm is WHAM-weight-stratified while
the control arm is uniform, because each arm represents **its own system's ensemble** — the
case system's ensemble importance is WHAM-weighted (HREX + reweighting), the control
system's ensemble is plain cMD with no reweighting to apply. This is the methodological
contribution of the adaptation (weighting entry-points 2–3, EXPLORE-REPORT §6), replacing
the published method's two unweighted arms; the D-5 uniform-first history is preserved as
the labeled sidecar.

### 2.3 ID machinery (inherited from stage 1, constants unchanged)

Per-frame GUDHI Vietoris–Rips persistence (max edge 20 Å, H1+H2, `persistence_pairs`
vertex-set locations), frame-1-anchored greedy tracking (set-overlap > 0.75), cross-arm
pairing (same matcher), polar transform `r=sqrt(b²+d²)`, `θ=arctan2(d−b, b)` (fixes the
original's b=0 singularity), case-referenced normalization `y=r/r0` with the
`|y_case(1)−y_ctrl(1)| < 0.05` admission gate, 5-MAD outlier rule, LOWESS smoothing
(statsmodels `frac=0.2`, `it=0`, on a 100-point common observed-range grid), signed
`ID = Σ_grid (y_case − y_ctrl)`. Residue attribution maps participating Cα (union mode) to
`resid` via the case arm's frame-1 vector.

### 2.4 Retention and FF scoring

`|ID| ≥ 5.0` retention (`ID_RETENTION_MIN`, paper value) applied after the admitted
pre-filter (the M4-semantics CSV copy). FF per (probe, merged-site): Count = retained
feature incidences over the site's patch residues, Ave.Score = mean |ID| over counted
residues, Cor.Score = Count × Ave / N_residues (unweighted — paper text; the original R's
count-weighted discrepancy stays documented, not adopted). Zero-count spots are emitted
with Count=Ave=Cor=0 and logged, never dropped.

### 2.5 Contingency protocol (D-15 §4 — binding)

M5 pseudo-null evidence: weighted arms' max admitted |ID| = 3.71 < the 5.0 retention.
If a real retained-admitted set is empty, the executor reports the per-probe |ID| quantile
tables (admitted + unfiltered), flags `calibration_needed_D8`, and **does not touch any
constant** — `ID_RETENTION_MIN`/`ADMIT_GATE` change only via a future user decision. The
unfiltered join is the labeled informative sidecar (stage-1 M5 precedent), not the primary
method mirror.

## 3. Data facts (apo control; verified on disk 2026-12-19)

- Files: `tmp/LFS-hrex/apo/apo1us_0_pbc_0.pdb`, `tmp/LFS-hrex/apo/apo1us_merged_fit.xtc`
  (user-designated location, D-11; read-only symlinks).
- Protein-only: 0 HETATM lines (solvent stripped); 121 Cα; resid 1–121; Cα resname sequence
  identical to the `lig1` HREX arm — case/control joins are clean (asserted at runtime and
  recorded in `adapted/out/control/apo_construct_check.json`).
- 80,008 frames = 8 runs × 10,001 frames of 1 µs at 100.0 ps output stride (dt read from
  the XTC headers; segment boundaries verified — time resets to 0 at each 10,001st frame),
  **concatenated in run order**, from 8 separately-equilibrated systems started from the
  SAME initial pre-equilibration structure (run-start Cα RMSDs 1.5–2.1 Å). Total 8 µs.
- No weights exist (plain cMD) and none are needed; the uniform pick is exact.

## 4. Deviations register (from the published method/original code)

| # | Deviation | Owner | Where visible |
|---|---|---|---|
| 1 | 3.5 Å admittance + patch radii (paper text) vs original code's 5.0 Å | D-4 | every module docstring; this report §2.4 |
| 2 | Exposure = Shrake–Rupley SASA approximation (64 pts) vs sphere-surface test | M1 | docstrings; provenance |
| 3 | WHAM-weighted-mean grid aggregation vs max-over-independent-runs; single merged HREX stream | D-12 | M1; grid provenance |
| 4 | **No demux** — merged 8-replica stream, content-based tracking | D-12, D-15 §3 | §2.1; `FLOWCHARTS.md` §2 |
| 5 | LOWESS (statsmodels) replaces MARS `earth()` smoothing | D-3 | §2.3 |
| 6 | Common observed-range ID grid vs fixed 1..500 prediction range (short tracks) | M2 | §2.3 |
| 7 | `arctan2(d−b, b)` vs `atan((d−b)/b)` singularity fix | M2 | §2.3 |
| 8 | GUDHI `persistence_pairs` vertex sets vs Dionysus representative cycles | M2 (D-6/D-7) | §2.3 |
| 9 | **Weighted-primary case-vs-control (WHAM-stratified case arm vs uniform apo control)** — the methodological contribution; uniform mirror preserved as sidecar | D-5 -> D-15 §1 | §2.1/§2.2 |
| 10 | Control = 8 × 1 µs independently equilibrated apo cMD runs (concatenated) vs original 5 × 5 ns water runs from MSMD seeds | D-2 un-postpone, D-15 §6 | §2.2/§3 |
| 11 | FF joins to the 52 merged cross-probe spots (paper-faithful U-spots) vs per-probe manual tables; per-lig pre-merge joins kept as sidecars | D-15 §7 | §2.1/§2.4 |
| 12 | Occupancy threshold re-derived (`OCC_THRESHOLD_LFS`); \|ID\| ≥ 5.0 scale under calibration watch with the contingency protocol | D-8 backfill, D-14, D-15 §4 | §2.5/§7 |
| 13 | ID/FF not bit-comparable to the original R pipeline (persistence backend + smoothing + R-port policy) | D-6 | §8 |
| 14 | Multi-run (>1 SD) averaging not yet exercised — awaits user t1/t2/t3 repeats | D-2 note, D-15 §3 | §8 |

## 5. Constants (all in `adapted/common/constants.py`; unchanged by stage 2)

| Constant | Value | Status |
|---|---|---|
| `OCC_THRESHOLD_LFS` | 5.080166852e-05 | locked (D-8 backfill, D-14) — stage 1, unchanged |
| `FEAT_DIMS` | (1, 2) | unchanged |
| `RIPS_MAX_EDGE_LENGTH_A` / `SIMPLEX_TREE_MAX_DIM` | 20.0 / 3 | unchanged |
| `OVERLAP_ACCEPT` | 0.75 (strict >) | unchanged |
| `N_ARM_FRAMES` | 500 | unchanged (all arms incl. apo) |
| `ID_GRID_POINTS` / `LOWESS_FRAC` | 100 / 0.2 | unchanged |
| `MAD_SCALE` / `MAD_K_OUT` | 0.67449 / 5.0 | unchanged |
| `ADMIT_GATE` | 0.05 | unchanged — constant retuning forbidden in stage 2 |
| `ID_RETENTION_MIN` | 5.0 | unchanged — contingency protocol only |
| `MULTIRUN_SD_DROP` | 1.0 | not exercised this stage |

Stage-2 arm layout (recorded decision, `2-PLAN.md` T1): `apo_ctrl` offset 0;
`apo_null_a` quarter-stride offset (40 at 80,008 frames); `apo_null_b` half-stride offset
(80); offsets data-derived, the three sets pairwise-disjoint; two disjoint 500-subsets
(not 250+250) to mirror every stage-1 arm convention and to null-validate the same
500-vs-500 geometry the real pairs use.

## 6. Sanity ladder (what is validated by what)

| Rung | Check | Status |
|---|---|---|
| 1 | `pyhotspot` mode B reproduces the shipped 2AM9 oracle's 13 hotspots (voxel Jaccard 1.000; probe membership 13/13) | stage 1, PASSED (M1) |
| 2 | M2 machinery pseudo-null (lig1 t0a vs t0b): finite, deterministic; admitted median \|ID\| 2.13, max 6.24 | stage 1, PASSED as machinery check |
| 3 | Fullset per-probe pseudo-nulls (9 probes) + M5 weighted pseudo-nulls (lig1, lig8): retained-admitted often 0; weighted max admitted \|ID\| 3.71 | stage 1, PASSED as machinery check; §7 calibration watch |
| 4 | Apo-vs-apo null on control data (new): finite, deterministic \|ID\| distribution, expected SMALL not zero (original: two arms of one ensemble; ideal \|ID\|→0) | stage 2 — n_scored 38, n_admitted 30; all median/max 1.5861/7.10999; admitted median/max 1.24518/4.86731; finite, sane-shaped, deterministic machinery output (expected SMALL, not exactly zero) |
| 5 | Real weighted-primary pairs, 10 probes, vs apo control — the first REAL comparison | stage 2 — 10/10 real weighted-primary pairs; retained admitted/unfiltered: lig1: 1/5, lig2: 1/4, lig3: 1/7, lig4: 2/5, lig5: 0/7, lig6: 1/8, lig7: 0/9, lig8: 0/3, lig9: 0/6, lig10: 1/3; 4/10 calibration-flagged; demux trigger not fired |
| 6 | Determinism: lig3_w0a rebuild fingerprint match; full suite 104 + new tests | stage 2 — rerun identical=true; stage-1 inventory all_identical=true (28 files); suite 116 tests, OK |

## 7. Results

### 7.1 Apo-vs-apo machinery null

n_case_anchors 89, n_matched 38, n_scored 38, n_admitted 30, n_skipped 51; retained admitted 0 / unfiltered 7.  Quantiles all q0/q25/q50/q75/q90/q95/q99/q100 = 0.0405031/0.720765/1.5861/4.01992/5.4927/6.43709/6.99821/7.10999; admitted = 0.0405031/0.437381/1.24518/2.04046/3.10604/4.08696/4.65967/4.86731.  Machinery sanity on control data: finite and deterministic, expected SMALL not zero; the ideal |ID|=0 limit is not the pass bar (D-15 section 2).

### 7.2 Real weighted-primary pairs — per-probe ID summary

Per probe (n_scored, n_admitted, retained admitted, retained unfiltered, admitted |ID| median/max, flag): lig1: 37, 32, 1, 5, med 2.49574, max 5.05144, ok; lig2: 34, 30, 1, 4, med 1.96233, max 5.56705, ok; lig3: 34, 28, 1, 7, med 2.68392, max 5.41592, ok; lig4: 33, 28, 2, 5, med 2.21297, max 7.11922, ok; lig5: 41, 33, 0, 7, med 1.66872, max 4.80356, calibration_needed_D8; lig6: 30, 23, 1, 8, med 2.06591, max 5.3517, ok; lig7: 31, 20, 0, 9, med 1.66671, max 4.44741, calibration_needed_D8; lig8: 32, 26, 0, 3, med 1.21951, max 4.80017, calibration_needed_D8; lig9: 30, 23, 0, 6, med 1.68408, max 4.52873, calibration_needed_D8; lig10: 28, 24, 1, 3, med 1.76284, max 5.70261, ok.  Admitted median/max by probe: lig1 med 2.49574/max 5.05144, lig2 med 1.96233/max 5.56705, lig3 med 2.68392/max 5.41592, lig4 med 2.21297/max 7.11922, lig5 med 1.66872/max 4.80356, lig6 med 2.06591/max 5.3517, lig7 med 1.66671/max 4.44741, lig8 med 1.21951/max 4.80017, lig9 med 1.68408/max 4.52873, lig10 med 1.76284/max 5.70261.  Contingency outcome: 4/10 probes have empty real retained-admitted sets and are flagged calibration_needed_D8; demux revisit trigger not fired.

### 7.3 Uniform-mirror sidecar pairs — per-probe summary

Per probe (n_scored, n_admitted, retained admitted, retained unfiltered, admitted |ID| median/max, flag): lig1: 33, 29, 0, 2, med 1.32508, max 4.95052, calibration_needed_D8; lig2: 36, 27, 0, 6, med 1.4782, max 4.8773, calibration_needed_D8; lig3: 36, 29, 1, 7, med 1.35731, max 12.4055, ok; lig4: 28, 24, 0, 3, med 1.8726, max 4.91379, calibration_needed_D8; lig5: 29, 21, 0, 5, med 2.00064, max 4.40515, calibration_needed_D8; lig6: 37, 32, 0, 4, med 1.35456, max 3.7923, calibration_needed_D8; lig7: 36, 30, 0, 4, med 1.48783, max 4.02018, calibration_needed_D8; lig8: 32, 27, 0, 4, med 1.81108, max 4.78781, calibration_needed_D8; lig9: 34, 25, 0, 5, med 1.52995, max 4.15725, calibration_needed_D8; lig10: 36, 29, 0, 5, med 1.96125, max 4.12568, calibration_needed_D8.  Admitted median/max by probe: lig1 med 1.32508/max 4.95052, lig2 med 1.4782/max 4.8773, lig3 med 1.35731/max 12.4055, lig4 med 1.8726/max 4.91379, lig5 med 2.00064/max 4.40515, lig6 med 1.35456/max 3.7923, lig7 med 1.48783/max 4.02018, lig8 med 1.81108/max 4.78781, lig9 med 1.52995/max 4.15725, lig10 med 1.96125/max 4.12568.  Agreement/divergence with weighted primary: calibration flags differ by probe; the uniform mirror is validation traceability, not the headline result.

### 7.4 Calibration / contingency status

Probes flagged calibration_needed_D8 (real weighted primary): lig5, lig7, lig8, lig9; uniform-sidecar flagged probes: lig1, lig2, lig4, lig5, lig6, lig7, lig8, lig9, lig10.  ID_RETENTION_MIN = 5.0 and ADMIT_GATE = 0.05 were NOT modified (constants.py untouched).  All-probes-empty condition: not fired; the D-15 section 3 demux revisit trigger is flagged for a future user decision and was NOT acted on.  The unfiltered join is the labeled informative sidecar (D-15 section 4).

### 7.5 FF results — per-(probe, merged-site) against the 52 fullset spots

Primary real_weighted_admitted merged joins: lig1=50 (Count 120), lig2=43 (Count 102), lig3=38 (Count 99), lig4=50 (Count 222), lig5=0 (Count 0), lig6=43 (Count 102), lig7=0 (Count 0), lig8=0 (Count 0), lig9=0 (Count 0), lig10=50 (Count 120).  Unfiltered informative sidecar: lig1=52 (Count 612), lig2=51 (Count 491), lig3=49 (Count 783), lig4=50 (Count 551), lig5=51 (Count 983), lig6=52 (Count 1094), lig7=52 (Count 1258), lig8=50 (Count 464), lig9=48 (Count 643), lig10=50 (Count 405).  Top-10 admitted ranking: lig4 rank 1 spot 51 Cor.Score 0.566598 (Count 2, n_voxels 58, probes lig5); lig4 rank 2 spot 36 Cor.Score 0.557185 (Count 3, n_voxels 7, probes lig5); lig4 rank 3 spot 29 Cor.Score 0.514134 (Count 2, n_voxels 7, probes lig9); lig10 rank 1 spot 29 Cor.Score 0.495879 (Count 2, n_voxels 7, probes lig9); lig4 rank 4 spot 42 Cor.Score 0.485751 (Count 3, n_voxels 64, probes lig5); lig1 rank 1 spot 29 Cor.Score 0.439255 (Count 2, n_voxels 7, probes lig9); lig4 rank 5 spot 5 Cor.Score 0.420379 (Count 6, n_voxels 599, probes lig9); lig4 rank 6 spot 14 Cor.Score 0.415907 (Count 6, n_voxels 248, probes lig10); lig4 rank 7 spot 44 Cor.Score 0.387082 (Count 6, n_voxels 161, probes lig1); lig4 rank 8 spot 23 Cor.Score 0.383287 (Count 6, n_voxels 233, probes lig5;lig6).  Unfiltered top-3: lig7 spot 1 (Cor.Score 3.1961), lig7 spot 28 (Cor.Score 2.84359), lig7 spot 48 (Cor.Score 2.65943).  Zero-count spots are emitted and logged in ff_join_summary.json, never dropped.

### 7.6 Verification record

rerun_check.json: identical=true (per-file {'dais_features': True, 'dais_frames': True, 'dais_series': True, 'feature_atoms': True}); stage1_inventory_check.json: all_identical=true (28 files); full unittest suite: 116 tests, OK (104 pre-existing + new); logs adapted/out/real/test_suite_stage2.log and adapted/out/real/rerun_check.json

## 8. Interpretation limits

1. ID/FF numbers are internally consistent but **not bit-comparable** to a literal DAIS/R
   run (GUDHI vertex-set locations, LOWESS vs MARS, observed-range grid, arctan2 fix,
   clean-room implementation — §4). Ranking within our pipeline is the meaningful readout.
2. Short GUDHI tracks (median length 1 on stage-1 arms) are a property of the location
   proxy, not a bug; if they make the retained sets too sparse to score hotspots, that is a
   **methodological change requiring a user decision** (D-15 §3/§4), not a silent matcher
   loosening.
3. The comparison is REAL (case system vs control system) but single-run on the case side
   (t0 merged HREX stream): per-probe t1/t2/t3 repeats (user, pending) are required for the
   published multi-run averaging; the 8-run apo backbone supplies the control-side run
   structure when those land. No demux: demuxed HREX streams are λ-walks, not clean runs.
4. The weighted-primary is our methodological contribution with the uniform sidecar as the
   published-method mirror; both are reported side-by-side and neither is presented as
   validation of the other.
5. Calibration: `ID_RETENTION_MIN = 5.0` sits near the top of the observed admitted
   distributions (M2 median 2.13 / max 6.24; M5 weighted max 3.71); retained sets may be
   small or empty by scale, not necessarily by biology — flagged per probe (§7.4), decided
   only by a future user decision.

## 9. Compliance

- No installs, no `sudo`, no deletions by any mechanism, no git commits, during stage 2.
- Stage-1 outputs immutable: every reused artifact hashed before and after
  (`stage1_inventory.json` / `stage1_inventory_check.json`).
- GUDHI 3.13.0 used only via `PYTHONPATH=tmp/gudhi_pkg` (D-7). Tests: stdlib `unittest`.
- Clean-room policy (D-6): no AGPL source copied; `adapted/pydais/idscore.py` remains the
  only AGPL-3.0-derivative file (stage 1, unchanged).
- Path hygiene: repo-relative paths throughout; staged data read-only
  (`tmp/LFS-hrex/`, symlinks never moved/renamed/modified).
- Labels: `real_weighted_primary` / `uniform_mirror_sidecar` /
  `apo_vs_apo_machinery_null` on every output; stage-1 `machinery_null*` labels untouched.

[executor note: after T6, delete nothing; this file keeps exactly this structure with
markers replaced.]
