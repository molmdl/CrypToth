# SUMMARY — Module M5 (WHAM weight-aware extension)

*Executed 2026-12-18.  Label everywhere: `machinery_null_weighted`
(no water controls exist — variant comparison, NOT method validation).*

## Outcome

M5 is implemented as a **pure-composition extension** under
`adapted/weighting/`: equal-cumulative-WHAM-weight stratified frame picks
(plus a disjoint complement-phase arm), acceptance-weighted FF counting,
and a side-by-side divergence report for lig1 and lig8.  The uniform
published-method mirror is never overwritten.

**`adapted/pydais/run.py` was NOT edited.**  The orchestrator imports and
composes `ca_frames`, `ph_gudhi`, `track`, `pair`, `idscore` and
`residues` directly; no M2/M3 source file was modified, and no hook was
needed.

## Files

Source (new):

- `adapted/weighting/__init__.py`
- `adapted/weighting/subsample.py` — `pick_weighted_frames`,
  `complement_phase_picks`, `ess`, `SUBSAMPLE_MODE = "uniform"` (default;
  `{"uniform","weighted"}` plumbed), M5-PLAN mapping in the docstring.
- `adapted/weighting/weighted_ff.py` — `ffScoresWeighted`, hit-weight
  normalization, weighted CSV writer, schema-valid multirun adapter.
- `adapted/weighting/run.py` — picks → arms → pair → admitted filter →
  weighted FF for lig1/lig8; writes per-arm/per-pair/per-lig artifacts.
- `adapted/weighting/report.py` — `uniform_vs_weighted.md`.
- `adapted/tests/test_weighting.py` — 14 stdlib-unittest tests.

Outputs (new, under `adapted/out/weighting/`):

- `<lig>_w0a/`, `<lig>_w0b/` — `dais_frames/<lig>_w0?.npz`,
  `dais_features.csv`, `feature_atoms.npz`, `dais_series.npz`,
  `params_pydais.json`, `pydais.log`.
- `<lig>_w0_pair/` — `dais_pairs.csv`, `id_features.csv`,
  `id_residues.csv`, `id_series.npz`, top-20 tables, `pair_report.json`,
  `dais_admitted/` (M4-semantics admitted copies +
  `admitted_filter_report.json`), `params_pydais.json`.
- `<lig>/` — `picks.json`, `ff_scores_weighted.csv` (same `ff_scores`
  columns + `ff_score_weighted`, `run=machinery_null_weighted`),
  `ff_scores_uniform.csv` (same-picks uniform baseline),
  `ff_scores_weighted_unfiltered.csv` +
  `ff_scores_uniform_unfiltered.csv` (M4-style sidecar),
  `ff_scores_weighted*_for_multirun.csv` (schema-valid adapters), 
  `params_weighting_ff.json`, `weighted_ff.log`.
- `uniform_vs_weighted.md`, `logs/` (console + test logs).

## Verification

- `python -m unittest discover -s adapted/tests -p 'test_weighting*.py' -v`
  → **14 tests OK** (uniform spacing, peaked concentration + uniqueness,
  determinism, tie-breaking, complement-phase disjointness, ESS,
  bit-identical uniform FF invariance incl. unequal hit multiplicities,
  hand-computed nonuniform FF, hit-weight case/control fallback).
- Full gate `PYTHONPATH=tmp/gudhi_pkg python -m unittest discover -s
  adapted/tests -p 'test_*.py'` → **104 tests OK** (90 pre-existing + 14).
- Weighted multirun adapter consumed by the unchanged
  `adapted.pyffscore.run --ff-scores-csvs ...` (smoke check in
  `/tmp/opencode/m5_multirun_check`): schema-valid, rule unchanged.

## ESS (full stream vs picked subset)

| ligand | full stream | w0a (500) | w0b (500) |
|---|---|---|---|
| lig1 (30,008 frames) | 8050.50 | 363.01 | 351.22 |
| lig8 (50,008 frames) | 10621.72 | 378.99 | 383.77 |

Weight-mass checks: `n_frames == len(weights)` and `|sum(weights)-1| <
1e-6` asserted through `load_weights` (lig1 30,008; lig8 50,008).
`picks_a ∩ picks_b = ∅` asserted for both ligands.

## Divergence headline

1. **Admitted-primary FF collapses to zero** for both ligands: weighted
   arms have 28/36 scored pairs (lig1/lig8), 20/32 admitted, but **0**
   retained admitted hits at `|ID| >= 5` (lig1 uniform M2/M4: 35 scored,
   32 admitted, 3 retained; max admitted |ID| 6.244 vs weighted 3.712;
   lig8 has no uniform t0b/FF baseline).  All weighted-arm high-|ID|
   features fail the M2 first-grid-value admission gate.
2. **Unfiltered sidecar (informative formula comparison), lig1:** weighted
   FF moves 8/10 hotspots vs the M4 unfiltered mirror — spot 4
   0 → **7.220** (rank +8), spot 3 0.831 → **3.262** (+2.431, rank +3),
   spot 10 1.768 → **0.821** (−0.947, rank −7), spot 7 1.397 → **1.035**
   (rank −5).
3. **Unfiltered sidecar, lig8** (same-picks uniform baseline; no M4
   uniform t0b exists): 8/10 hotspots move — spot 6 1.004 → **0.824**
   (−0.179), spot 9 0.507 → **0.318** (−0.189), spot 10 0.567 → **0.356**
   (−0.212); rank shifts at spots 7 (+2), 9 (−1), 10 (−1).
4. Same-picks uniform baselines confirm the weighted formula reduces to
   the M3 numbers when hit weights are equal (bit-identical in tests);
   real-data differences therefore come from the WHAM acceptance weights,
   not from a formula/implementation artifact.

## Deviations / notes

- **Unfiltered sidecar added.**  Because the M4-primary admitted retained
  set is empty on the weighted arms, an M4-style unfiltered sidecar is
  written (`ff_scores_*_unfiltered.csv`) so the extension is exercised on
  real retained hits.  The primary `ff_scores_weighted.csv` still follows
  the M4 admitted pre-filter exactly and is the labeled primary output.
- **Ave_w definition.**  To make uniform invariance exact for arbitrary
  hit multiplicities, each residue contributes to Ave_w with its *mean*
  hit weight `W_r/m_r` (Count_w still uses total acceptance mass `W_r`).
  With equal hit weights this is exactly the M3 unweighted residue mean;
  a literal hit-sum-weighted average would silently become
  multiplicity-weighted and would not equal pyffscore.
- **Hit-weight source.**  `w_h` is the mean WHAM weight of the case-arm
  frames whose tracked participating Cα set contains the residue;
  control-only anchor residues fall back to the control arm (lig1: 302
  case / 2 control over the full handoff; 0 mean-weight fallbacks).
- **lig8 uniform baseline.**  M4's lig8 robustness pass produced only
  `lig8_t0a`; no uniform t0b ID/FF exists.  The report marks those
  columns `n/a` and uses the same-picks uniform table for lig8 deltas.
- **Rank display.**  With an all-zero admitted weighted table all weighted
  ranks tie at 1; those rank shifts are reported for completeness and are
  not biologically interpretable (the report flags the empty retained
  set).
- **RE-SWEEP advisory (restated in report):** the hotspot occupancy
  threshold lives on the WHAM-weighted GRID and is unaffected by M5
  (frame picks / FF counting only).  Re-derive it only if a future variant
  changes grid accumulation/normalization.

## When to trust which

Use the **uniform** numbers as the published-method mirror and the only
comparable-to-M4 baseline.  Use the **weighted** numbers as a sensitivity
analysis of WHAM acceptance: here it shows that the high-weight frames
carry different (mostly lower-admission) structural-change features and
that FF mass redistributes across hotspots (notably lig1 spot 4).  Do not
interpret weighted FF as validation — there is no water control and no
t1 repeat.

## Compliance

No git commits, no file deletions, no installs.  `adapted/pydais/run.py`,
`adapted/common/constants.py`, `cosmdanalyzer/`, `DAIS/`, `source/`,
`tmp/` and `CrypToth.ipynb` were not modified.  All writes are new files
or overwrite-in-place under `adapted/weighting/`, `adapted/tests/`,
`adapted/out/weighting/` and this summary.