# REPORT-BRIEF — Stage 2: apo control, real case-vs-control, weighted primary (one page)

*`adaptplans/2_apo_control/`, planned 2026-12-19. The bracketed `FILL:` prompt spans are
replaced by the stage-2 executor (T6 of `2-PLAN.md`); fixed prose is not reworded. Full
method, deviations, and results: `REPORT-FULL.md`; flowcharts: `FLOWCHARTS.md`; decisions:
`adaptplans/1_plan/DECISIONS.md` (D-15).*

Method references: Koseki et al. 2025 (JCIM 65:5567, doi:10.1021/acs.jcim.4c02111);
DAIS paper (Comput. Struct. Biotechnol. J. 21:2950, doi:10.1016/j.csbj.2023.05.09).
Deviations from both are registered in `REPORT-FULL.md` §4.

## What stage 2 did (one paragraph)

Added the missing control: an **apo cMD control arm** (uniform even 500 of 80,008 frames
— 8 independently equilibrated 1 µs runs from the same initial structure, 100 ps stride,
concatenated; protein-only; no reweighting) and paired it against **WHAM-weight-stratified
case arms** (`ligN_w0a`, 500 frames) for **all 10 completed probes** — the **weighted-primary
REAL case-vs-control comparison** — with an all-probes uniform-mirror sidecar
(`ligN_t0a` vs `apo_ctrl`), an apo-vs-apo machinery null, and FF joins to the **52 merged
fullset hotspots** (per-(probe, merged-site) table + ranking; per-lig pre-merge joins as
sidecars). Constants unchanged; no demux; stage-1 outputs immutable.

## Headline results

| Gate | Result |
|---|---|
| Apo control arm built; construct identical to case arms (121 Cα, resid 1–121; 80,008 frames = 8 × 10,001 @ 100.0 ps) | matches_inventory=true; n_ca 121/121; resid 1-121; C-alpha resname sequence identical=true; 80008 frames = 8 x 10,001 @ 100.0 ps; HETATM 0 |
| Apo-vs-apo machinery null: finite, small \|ID\| (machinery sanity; NOT expected exactly 0) | n_scored 38; n_admitted 30; admitted \|ID\| median 1.24518, max 4.86731 |
| Real weighted-primary pairs completed, 10/10 probes, labeled `real_weighted_primary` | 10/10 probes paired and schema-validated; every pair labeled real_weighted_primary with pseudo_null=false, machinery_validation=false; lig1/lig8 = stage-1 M5 reuse, lig2-lig7/lig9/lig10 = stage-2 builds |
| Retained-admitted sets (\|ID\| ≥ 5, admitted) per probe / calibration flags | admitted/unfiltered per probe lig1: 1/5, lig2: 1/4, lig3: 1/7, lig4: 2/5, lig5: 0/7, lig6: 1/8, lig7: 0/9, lig8: 0/3, lig9: 0/6, lig10: 1/3; 4 of 10 probes flagged calibration_needed_D8 |
| D-15 §3 demux-revisit trigger (only if ALL probes have empty retained sets) | not fired (at least one real retained-admitted set is non-empty) |
| FF deliverable: per-(probe, merged-site) table complete (10 × 52 spots, zero-count spots kept) | 520/520 primary merged rows (10 x 52, zero-count kept); nonzero-FF admitted spots per probe: lig1=50 (Count 120), lig2=43 (Count 102), lig3=38 (Count 99), lig4=50 (Count 222), lig5=0 (Count 0), lig6=43 (Count 102), lig7=0 (Count 0), lig8=0 (Count 0), lig9=0 (Count 0), lig10=50 (Count 120); unfiltered: lig1=52 (Count 612), lig2=51 (Count 491), lig3=49 (Count 783), lig4=50 (Count 551), lig5=51 (Count 983), lig6=52 (Count 1094), lig7=52 (Count 1258), lig8=50 (Count 464), lig9=48 (Count 643), lig10=50 (Count 405) |
| Top merged spots (primary ranking) | admitted: lig4 spot 51 (Cor.Score 0.566598, rank 1), lig4 spot 36 (Cor.Score 0.557185, rank 2), lig4 spot 29 (Cor.Score 0.514134, rank 3); unfiltered: lig7 spot 1 (Cor.Score 3.1961), lig7 spot 28 (Cor.Score 2.84359), lig7 spot 48 (Cor.Score 2.65943) |
| Determinism + suite | lig3_w0a rerun identical=true (per-file {'dais_features': True, 'dais_frames': True, 'dais_series': True, 'feature_atoms': True}); suite 116 tests, OK (104 pre-existing + new) |

## Reading the two variants

- **Weighted primary** (`real_weighted_*`): the methodological contribution — the case
  arm represents the WHAM-reweighted case ensemble; the control arm represents the apo
  cMD ensemble (unweighted; no reweighting exists to apply). Present these numbers as
  the adapted method's results.
- **Uniform-mirror sidecar** (`real_uniform_*`, comparison `uniform_mirror_sidecar`):
  the published-method semantics retained for validation traceability (D-5 history).
  Not the headline. Machinery nulls (stage-1 `machinery_null*`, apo null) are never
  presented as method validation.

## Limits in one breath

Single case run per probe (t0; multi-run averaging awaits user t1/t2/t3); no demux
(deliberate); `ID_RETENTION_MIN = 5.0` near the observed admitted maximum (calibration
watch D-8/D-15 §4 — constants change only by future user decision); ID/FF not
bit-comparable to the original R pipeline (deviation register, `REPORT-FULL.md` §4).
