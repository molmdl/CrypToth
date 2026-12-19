# FLOWCHARTS — Original CrypToth vs. adapted stage-2 pipeline (apo control + weighted primary)

*`adaptplans/2_apo_control/`, planned 2026-12-19. Stage-1 flowchart and parameter sources:
`adaptplans/0_explore/EXPLORE-REPORT.md` §2 (original component/data-flow map, redrawn
below), §5 (DAIS core), §6 (role mapping). Stage-1 execution facts:
`adaptplans/1_plan/SUMMARY-M1.md`, `SUMMARY-M2.md`, `SUMMARY-M5.md`, `SUMMARY-FULLSET.md`.
Method references: Koseki et al. 2025 (JCIM 65:5567, doi:10.1021/acs.jcim.4c02111) and
the DAIS paper (Comput. Struct. Biotechnol. J. 21:2950, doi:10.1016/j.csbj.2023.05.09).
Deviation register: `REPORT-FULL.md` §4 (`DECISIONS.md` D-2/D-3/D-4/D-5/D-8/D-12/D-14/D-15).*

Marker convention: every number that stage 2 must measure before it can be stated is
marked with a bracketed TBD tag (the flowchart counterpart of the report `FILL` markers);
the executor replaces exactly those spans (T6 of `2-PLAN.md`) and touches nothing else in
this file. 

---

## 1. The ORIGINAL CrypToth pipeline (redrawn from EXPLORE-REPORT §2)

```
                    ┌───────────────────────────────────────────────────────────────┐
  simulation side   │ exprorer_msmd (external, MIT; Go + YAML + GROMACS)              │
                    │  • MSMD: 20 runs x 40 ns per probe molecule (6 probes)          │
                    │  • WAT runs: 5 x 5 ns per probe, seeded from MSMD @ 20 ns       │
                    │  • protein_hotspot -> PMAP occupancy grids via cpptraj masks    │
                    └──────────────┬───────────────────────────────┬─────────────────┘
                (per probe)        │                               │
     maxPMAP_<prot>_<probe>_nVH.dx │  *_position_check2.pdb         │ (WAT) *_woWAT_10ps.pdb
     (80x80x80 A^3, 1 A voxels,     │  = CASE frames                │ = CONTROL frames
     occupancy normalized per      │  (protein + probe atoms,      │ (protein-only,
     probe heavy atom & snapshot;  │   multi-MODEL PDB)            │  500 frames =
     aggregation: max over runs)   │                               │   5 ns @ 10 ps)
                                   ▼                               ▼
                    ┌─────────────────────────────────────────────────────────────────┐
  hotspot side      │ cosmdanalyzer (in-repo Python; rdkit + GridData)                 │
                    │  threshold: occupancy/Nheavy >= 0.0004                          │
                    │  voxel admissibility: within 5.0 A of any solvent-exposed       │
                    │   protein atom (all frames pooled)                               │
                    │  DBSCAN eps = 3.0 A, min_points = 7  ->  per-probe clusters     │
                    │  cross-probe MERGE at >= 20 % voxel overlap                     │
                    │   -> hotspot list + probe tags (spot_probe.toml)                │
                    │  PATCH: residues with an exposed atom within 5.0 A of a          │
                    │   hotspot voxel (union over frames)                              │
                    │  outputs: <PID>_out.pdb (APOL STP markers), spots/ dir ->       │
                    │   hand-distilled "U-spots" residue tables (Res.name/PDB.Number) │
                    └──────────────┬────────────────────────────────────────────────┘
                                   │  + CASE/WAT protein trajectory PDBs (DAIS layout)
                                   ▼
                    ┌─────────────────────────────────────────────────────────────────┐
  ranking side      │ DAIS (in-repo R + TDA package; AGPL-3; bash orchestration)       │
  ("Case vs        │  prep: center + strip to C-alpha trace per frame (cpptraj;      │
   Control")        │   separate-pdb2.exe splits the 500 frames)                       │
                    │  01(P) ripsDiag per frame: Vietoris-Rips, maxdim=2,             │
                    │   maxscale 20 A, library="Dionysus", location=TRUE               │
                    │   -> persistence diagrams + feature->C-alpha index sets         │
                    │  02: track features across frames within a system               │
                    │   (set-overlap matcher > 0.75)                                  │
                    │  03: Case (probe) vs Control (WAT, per run) matching            │
                    │  04: matched-pair (birth, death) time series                     │
                    │  05: polar transform r=sqrt(b^2+d^2), theta=atan((d-b)/b)        │
                    │  07P: MAD outliers; y=r/r0, z=theta-theta0; earth() (MARS)     │
                    │   smoothing on a 100-point grid; X = y_case - y_ctrl;           │
                    │   ID = rowSum(X); admission |y_case(1)-y_ctrl(1)| < 0.05         │
                    │  08(P): feature C-alpha sets -> residue numbers                  │
                    │   -> {Case}-Change-point.csv                                     │
                    └──────────────┬────────────────────────────────────────────────┘
                                   ▼
                    ┌─────────────────────────────────────────────────────────────────┐
  FF score          │ source/FF-score_calculator/PU-Change-Point.R (+ missing          │
                    │  Estimate-Average-Scores.R wrapper)                              │
                    │  keep |ID| >= 5 change points; per-residue mean |ID|;            │
                    │  join to U-spots residue tables; per hotspot:                    │
                    │   Count, Ave.Score (mean |ID|), Cor.Score = Count*Ave/N_residues │
                    │  x 5 runs per probe -> drop runs > 1 SD from mean-of-means       │
                    │  -> average FF per hotspot -> RANK hotspots by FF score          │
                    └────────────────────────────────────────────────────────────────┘
```

---

## 2. The ADAPTED stage-2 pipeline (apo control + weighted primary)

Solid lines = weighted-primary path (the methodological contribution, D-15 §1).
`(sidecar)` = labeled validation sidecar. `(machinery null)` = machinery-validation-only
paths (never presented as method validation).

```
 CASE data: tmp/LFS-hrex/<ligN>/  (10 probes; v1.pdb + v1.xtc + weights.xvg;
                                   merged 8-replica HREX t0 stream, NO demux,
                                   rotated-fit upstream; WHAM weights sum to 1.0;
                                   30,008 frames nominal, 50,008 lig8)
   │
   ├─[grid path — stage 1, unchanged]──────────────────────────────────────────────┐
   │  pyhotspot mode A: WHAM-weighted heavy-atom occupancy grid (1 A voxels,         │
   │    OCC_THRESHOLD_LFS = 5.080166852e-05, 3.5 A admittance, DBSCAN 3.0/7)         │
   │    -> per-probe hotspots (95 raw clusters over 10 probes)                       │
   │    -> cross-probe merge >= 20 % overlap (fullset)                              │
   │    -> 52 MERGED BRD4 hotspots = the paper-faithful "U-spots"                    │
   │       (hotspots.csv / hotspot_residues.csv / hotspot_voxels.npz / spot_probe)   │
   │                                                            (D-14/D-15 §7)     │
   │                                                                                │
   ├─[case arm — WEIGHTED PRIMARY]                                                   │
   │  ligN case arm = WHAM-stratified 500-frame pick:                                 │
   │    adapted.weighting.subsample.pick_weighted_frames(weights, 500, phase=0)       │
   │    -> ligN_w0a   (lig1/lig8: reused from stage-1 M5; other 8 built in stage 2)   │
   │    -> pydais: extract C-alpha frames (121 Ca) -> GUDHI Vietoris-Rips PH (20 A,   │
   │       dims H1+H2, persistence_pairs vertex locations) -> track (>0.75)            │
   │       -> case features/series                                  [real_weighted]   │
   │                                                                                │
   │  (sidecar) uniform case arm ligN_t0a (stage-1 M2/M4 uniform even 500):           │
   │            -> pydais -> uniform case features/series          [uniform_mirror]   │
   │                                                                                │
   └─[CONTROL arm — APO cMD]                                                          │
      CONTROL data: tmp/LFS-hrex/apo/ (apo1us_0_pbc_0.pdb + apo1us_merged_fit.xtc;     │
        8 independently equilibrated 1 us runs from the same initial structure,       │
        100 ps output stride, concatenated in run order; protein-only, 0 HETATM;        │
        80,008 frames total; plain cMD — NO weights, no rewording of ensemble)         │
        -> uniform even 500-frame pick (offset 0) = apo_ctrl                            │
        -> pydais (same PH/track) -> control features/series                           │
        (machinery null) apo_null_a (offset 40) / apo_null_b (offset 80) — pairwise-    │
        disjoint 500-subsets, disjoint from apo_ctrl; pair(apo_null_a, apo_null_b)      │
        validates the machinery on control data            [apo_vs_apo_machinery_null]  │
                                                                                      │
   PAIRING (cross-arm greedy set-overlap matching, dim-matched, > 0.75):               │
     PRIMARY  pair(ligN_w0a, apo_ctrl) -> REAL ID tables (id_features.csv /            │
              id_residues.csv; signed ID, LOWESS smoothing, 0.05 admission gate)        │
              comparison = "real_weighted_primary"                                     │
              (asymmetry by design: each arm represents its own system's ensemble —    │
               weighted-stratified case vs uniform cMD control; D-15 §1)               │
     (sidecar) pair(ligN_t0a, apo_ctrl) -> uniform-mirror ID tables, same machinery     │
              comparison = "uniform_mirror_sidecar"                                    │
     (stage-1 machinery nulls, both labeled machinery_null*: ligN t0a-vs-t0b            │
              pseudo-nulls; M5 ligN w0a-vs-w0b weighted pseudo-nulls)                   │
                                                                                      │
   RETENTION + FF (constants unchanged: |ID| >= 5.0; contingency protocol D-15 §4):
     admitted pre-filter (y_case(1) gate) -> admitted ID copies                        │
     -> pyffscore join vs THE 52 MERGED FULLSET SPOTS                                   │
        per-(probe, merged-site) Count / Ave.Score / Cor.Score -> ff_scores            │
        -> RANKED TABLE = the stage-2 deliverable                                       │
     (sidecars) unfiltered join (same picks, no admitted pre-filter);                  │
                per-lig pre-merge joins (own 10/9/7/10/14/8/13/10/8/6 spots)            │
     real weighted-primary summary: retained-admitted counts per probe                  │
        = lig1: 1/5, lig2: 1/4, lig3: 1/7, lig4: 2/5, lig5: 0/7, lig6: 1/8, lig7: 0/9, lig8: 0/3, lig9: 0/6, lig10: 1/3  (calibration flags per probe = 4/10 real probes; lig5, lig7, lig8, lig9; demux trigger not fired)         │
     apo-null machinery sanity: |ID| quantiles = scored 38, admitted 30; all median/max 1.5861/7.10999; admitted median/max 1.24518/4.86731                      │
     real weighted-primary |ID| quantiles per probe = lig1 med 2.49574/max 5.05144, lig2 med 1.96233/max 5.56705, lig3 med 2.68392/max 5.41592, lig4 med 2.21297/max 7.11922, lig5 med 1.66872/max 4.80356, lig6 med 2.06591/max 5.3517, lig7 med 1.66671/max 4.44741, lig8 med 1.21951/max 4.80017, lig9 med 1.68408/max 4.52873, lig10 med 1.76284/max 5.70261                │
     uniform sidecar |ID| quantiles per probe = lig1 med 1.32508/max 4.95052, lig2 med 1.4782/max 4.8773, lig3 med 1.35731/max 12.4055, lig4 med 1.8726/max 4.91379, lig5 med 2.00064/max 4.40515, lig6 med 1.35456/max 3.7923, lig7 med 1.48783/max 4.02018, lig8 med 1.81108/max 4.78781, lig9 med 1.52995/max 4.15725, lig10 med 1.96125/max 4.12568                      │
     nonzero-FF merged spots per probe (primary) = admitted: lig1=50, lig2=43, lig3=38, lig4=50, lig5=0, lig6=43, lig7=0, lig8=0, lig9=0, lig10=50; unfiltered: lig1=52, lig2=51, lig3=49, lig4=50, lig5=51, lig6=52, lig7=52, lig8=50, lig9=48, lig10=50                   │
     top-ranked merged spots (primary) = admitted: lig4 spot 51 (Cor.Score 0.566598, rank 1), lig4 spot 36 (Cor.Score 0.557185, rank 2), lig4 spot 29 (Cor.Score 0.514134, rank 3); unfiltered: lig7 spot 1 (Cor.Score 3.1961), lig7 spot 28 (Cor.Score 2.84359), lig7 spot 48 (Cor.Score 2.65943)                             │

 DEMUX: none (D-15 §3). Content-based tracking + weight-capable arms make demux
 unnecessary; demuxed HREX streams are lambda-walks, not clean runs; the 8-run apo
 backbone provides the multi-run structure when the user's t1/t2/t3 repeats land.
 Revisit trigger: if retained-feature sparsity is too low to score hotspots, the
 reports flag a future user decision — constants are never silently retuned.
```

---

## 3. Stage-by-stage mapping table (original -> adapted) with deviation annotations

| # | Stage / concept | Original (paper / code) | Adapted (stage 1 -> stage 2) | Deviation annotation (owner) |
|---|---|---|---|---|
| 1 | Probes | 6 fixed solvents @ 0.25 M (A00, A01, A20, A37, B71, E20) | 10 custom LFS-HREX probe molecules (lig1–lig10; `ligMQO` pending) | user sampling — design, not defect (D-1) |
| 2 | Case sampling | MSMD 20–25 ns windows; 5 runs × 500 Cα frames | merged 8-replica HREX t0 stream, no demux; 500-frame arms | **No demux** (D-12, D-15 §3) |
| 3 | Control sampling | 5 × 5 ns water runs seeded from MSMD@20 ns (500 frames) | **apo control**: 8 independently equilibrated 1 µs runs from the same initial structure, 100 ps stride, concatenated (80,008 frames); uniform even 500-frame `apo_ctrl`; protein-only; no reweighting | **REAL control replaces the postponed water arm (D-2 un-postponed, D-15)**; different length/origin than the original WAT runs — documented, not hidden |
| 4 | Case-arm frame selection | fixed 500-frame windows (unweighted) | weighted-primary: WHAM equal-cumulative-weight stratified 500 picks (`pick_weighted_frames`); uniform 500 kept as labeled sidecar | **methodological contribution (D-5 -> D-15 §1)**; cite as deviation from the published unweighted method |
| 5 | Occupancy grid | cpptraj PMAP, unweighted, heavy-atom norm, max over runs | `pyhotspot` mode A: WHAM-weighted mean over the merged stream (already stage 1) | weighting entry-point 1 (EXPLORE §6); aggregation=max -> weighted mean (D-12) |
| 6 | Occupancy threshold | 0.0004 (setting.toml) | `OCC_THRESHOLD_LFS = 5.080166852e-05` (locked, D-8 backfill/D-14) | re-derived; author's 20–30-cluster band doesn't exist on this normalization |
| 7 | Voxel admittance radius | code 5.0 Å (calcmain) | 3.5 Å (`VOXEL_ADMITTANCE_RADIUS_A`) | paper-text value chosen (D-4) |
| 8 | Patch residue radius | code 5.0 Å (spot.py) vs paper 3.5 Å | 3.5 Å (`PATCH_RESIDUE_RADIUS_A`) | paper-text value chosen (D-4); original discrepancy documented |
| 9 | Clustering / merge | DBSCAN ε 3.0, min 7; merge ≥ 20 % overlap | identical constants; order-independent merge | none (clean-room reimpl.) |
| 10 | Hotspot count | 13 (2AM9 sample; 6–21 per protein in paper) | 95 raw -> **52 merged** spots (17 multi-probe) | thresholds re-derived on WHAM normalization (D-8) |
| 11 | FF join table (U-spots) | per-probe manual residue tables | **stage 2 primary: the 52 merged fullset spots** (`hotspot_residues.csv`); per-lig pre-merge tables kept as sidecars | paper-faithful cross-probe semantics (D-15 §7); stage-1 M4 per-lig joins preserved as sidecars |
| 12 | PH backend / locations | R-TDA ripsDiag, Dionysus representative cycles | GUDHI 3.13.0 Rips -> SimplexTree `persistence_pairs()` vertex sets | location proxy differs; not bit-compatible (D-7; EXPLORE §5) |
| 13 | Feature dims | H1 + H2 | `FEAT_DIMS = (1, 2)` | none |
| 14 | Tracking / pairing | >0.75 set-overlap greedy, dim-matched | identical semantics; strict >0.75; frame-1-anchored; short-track caveat documented | M2 track caveat: median series length 1 (not a matcher bug) |
| 15 | Smoothing | `earth()` (MARS) on 100-pt grid | LOWESS (statsmodels, frac=0.2, it=0) | **D-3 substitute**; ID not bit-identical |
| 16 | ID grid | fixed 1..500 prediction range | common observed-range 100-pt grid | stage-1 M2 deviation — avoids extrapolation artifacts on short tracks |
| 17 | Admission gate | \|y_case(1)−y_ctrl(1)\| < 0.05 | `ADMIT_GATE = 0.05` unchanged | none |
| 18 | \|ID\| retention | ≥ 5.0 (paper) | `ID_RETENTION_MIN = 5.0` unchanged; contingency protocol if retained sets empty (M5 pseudo-null max admitted \|ID\| = 3.71) | **D-8 calibration watch; constants change only by future user decision (D-15 §4)** |
| 19 | Residue attribution | Pickup_Atoms row-index -> resno (auto-create footgun) | case-arm Cα indices -> `resids` (validated; modes union/case/intersection, default union) | no auto-creation; change-point tables per pair |
| 20 | FF aggregation | Count / Ave / Cor = Count×Ave/Nres; unweighted | identical formula, unweighted (paper text); original R count-weighted discrepancy NOT adopted | D-14 (iv) |
| 21 | Multi-run averaging | 5 runs; drop >1 SD from mean-of-means | not exercised yet — awaits user t1/t2/t3 repeats; 8-run apo backbone supplies the control-side run structure | future gate (D-2 note; D-15 §3) |
| 22 | Null / validation cases | (implicit: case-vs-control each run) | machinery nulls: ligN t0a-vs-t0b (stage 1), w0a-vs-w0b (M5), **apo_null_a-vs-apo_null_b (stage 2, new)**; t0-vs-t1 repeat null still deferred | machinery-only labels; never method validation (D-2, D-15) |
| 23 | Handoffs | ID scores encoded in PDF filenames | CSV/JSON schemas via `adapted/common/io.py`; provenance JSON written last | D-10 (anti-pattern fixed) |
| 24 | Data flow control | bash + R glue; filename discovery | one orchestrator (`adapted/pilot/run_real.py`), stage subcommands, run/comparison labels everywhere | D-2-style labeling rules extended to `real_*` labels |

### Numbers to be measured in stage 2 (mark list)

| Quantity | Source artifact (after stage-2 execution) | Value |
|---|---|---|
| Apo-vs-apo null: n_scored / n_admitted / \|ID\| quantiles (all + admitted) | `adapted/out/control/apo_null/pair_report.json`, `apo_null_report.md` | scored 38, admitted 30; all median/max 1.5861/7.10999; admitted median/max 1.24518/4.86731 |
| Real weighted-primary retained-admitted / retained-unfiltered count per probe | `adapted/out/real/id_quantiles.csv` | lig1: 1/5, lig2: 1/4, lig3: 1/7, lig4: 2/5, lig5: 0/7, lig6: 1/8, lig7: 0/9, lig8: 0/3, lig9: 0/6, lig10: 1/3 |
| Probes flagged `calibration_needed_D8` | `adapted/out/real/real_summary.json` | 4/10 (lig5, lig7, lig8, lig9) |
| Uniform-sidecar retained counts per probe | `adapted/out/real/id_quantiles.csv` | lig1: 0/2, lig2: 0/6, lig3: 1/7, lig4: 0/3, lig5: 0/5, lig6: 0/4, lig7: 0/4, lig8: 0/4, lig9: 0/5, lig10: 0/5 |
| Nonzero-FF merged spots per probe (primary admitted / unfiltered) | `adapted/out/real/ff_merged/ff_join_summary.csv` | admitted lig1=50, lig2=43, lig3=38, lig4=50, lig5=0, lig6=43, lig7=0, lig8=0, lig9=0, lig10=50; unfiltered lig1=52, lig2=51, lig3=49, lig4=50, lig5=51, lig6=52, lig7=52, lig8=50, lig9=48, lig10=50 |
| Top-ranked merged spots (primary), per filter | `adapted/out/real/ff_merged/ff_ranked.csv` | admitted lig4 spot 51=0.566598, lig4 spot 36=0.557185, lig4 spot 29=0.514134; unfiltered lig7 spot 1=3.1961, lig7 spot 28=2.84359, lig7 spot 48=2.65943 |
| Determinism (lig3_w0a rerun fingerprint match) | `adapted/out/real/rerun_check.json` | identical=true (per-file {'dais_features': True, 'dais_frames': True, 'dais_series': True, 'feature_atoms': True}) |
| Test suite total (104 pre-existing + new) | `adapted/out/real/test_suite_stage2.log` | 116 tests, OK |

---

## 4. Reading order for reviewers

1. This file, §2 (the adapted flow) — the control arm enters ONLY at the pairing stage's
   second input; the grid/hotspot path is untouched stage 1.
2. `REPORT-FULL.md` — method, deviations register, constants, sanity ladder, results.
3. `REPORT-BRIEF.md` — one-page headline + gates.
4. `2-PLAN.md` — the executable task list that produced the numbers.
