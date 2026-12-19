# 2-PLAN — Stage 2: apo control + REAL case-vs-control comparison (weighted primary), all 10 probes

*Executable plan of `adaptplans/2_apo_control/`, planned 2026-12-19. Stage-1 outputs are
IMMUTABLE for this stage: nothing under `adapted/out/dais/`, `adapted/out/weighting/`,
`adapted/out/pilot/`, `adapted/out/hotspot/` (and `adapted/out/pyff/` if present) may be
created, overwritten, moved, or deleted. All stage-2 artifacts go under
`adapted/out/control/` and `adapted/out/real/` (both already covered by the
`adapted/out/` gitignore line; no `.gitignore` edit).*

**Binding context (read in this order before touching anything):**

1. `AGENTS.md` (conda-only, no installs, no deletions by ANY mechanism, no fabricated refs)
2. `adaptplans/1_plan/DECISIONS.md` — in particular the **D-2 un-postpone note** and
   **D-15** (all stage-2 decisions; FINAL), plus standing constraints + D-12 data semantics
3. `adaptplans/1_plan/PLAN-REPORT.md` §§2/4/6 (layout, handoff contracts, conventions)
4. `adaptplans/1_plan/DATA-INVENTORY.md` (case-data facts; D-11 designated locations)
5. `adaptplans/2_apo_control/FLOWCHARTS.md` (method picture; numbers you will fill)
6. `adaptplans/2_apo_control/REPORT-FULL.md` / `REPORT-BRIEF.md` (you fill `[FILL: …]`)
7. Stage-1 summaries: `SUMMARY-M1.md`, `SUMMARY-M2.md`, `SUMMARY-M5.md`,
   `SUMMARY-FULLSET.md` (conventions, pseudo-null baselines, the reuse inventory)

Method citations (MUST appear in every new module docstring and every report section you
fill): Koseki et al. 2025 (JCIM 65:5567, doi:10.1021/acs.jcim.4c02111) and the DAIS paper
(Comput. Struct. Biotechnol. J. 21:2950, doi:10.1016/j.csbj.2023.05.09). Deviations are
recorded in `adaptplans/1_plan/DECISIONS.md` and restated in the reports (§ Deviations
register in REPORT-FULL.md).

---

## 0. Conventions (binding on every task; from PLAN-REPORT §6 + AGENTS.md)

- **Environment:** `py3` conda env; run everything as `python -u -m …` from the repo root;
  GUDHI is imported ONLY via `PYTHONPATH=tmp/gudhi_pkg` (D-7; never install anything).
- **Testing:** stdlib `unittest` ONLY (no pytest in this env). Full gate:
  `PYTHONPATH=tmp/gudhi_pkg python -m unittest discover -s adapted/tests -p 'test_*.py' -v`
  — currently **104 tests** (verified count, 2026-12-19); all 104 + your new tests must be OK.
- **No deletion by any mechanism** (no `rm`, `os.remove`, `Path.unlink`, glob deletes,
  `__pycache__` cleanups — leave strays alone). Overwrite-in-place or add-only.
- **No git commits**, no branch/`git config` changes. Working tree only.
- **No edits to existing module sources.** Stage 2 is pure composition: the new code
  IMPORTS `adapted.pydais.*`, `adapted.weighting.*`, `adapted.pyffscore.*`,
  `adapted.common.*` and never rewrites them. The only existing files this stage is allowed
  to modify are the three stage-2 documents (`FLOWCHARTS.md`, `REPORT-FULL.md`,
  `REPORT-BRIEF.md`) and only to replace `[FILL: …]` / `[TBD by executor]` markers.
- **Named constants only** (`adapted/common/constants.py`); nothing hardcodes frame counts,
  protein sizes, or residue ranges (D-12). One documented exception: the apo inventory
  contract check (T1) compares the DATA-DERIVED frame count against the user-verified
  inventory value and fails loudly on mismatch; it is never used to generate indices.
- **Provenance JSON written LAST** in every output dir (D-10); no filename-encoded values;
  logs live under each output dir (`python -u` for unbuffered logging).
- **Path hygiene:** repo-relative paths everywhere in code, logs, params, and docs; never
  absolute home paths or usernames.
- **Licensing:** new files are clean-room (headers cite both DOIs + "independent
  implementation from method description; not derived from AGPL sources"). Do not copy
  from `cosmdanalyzer/`, `DAIS/`, `source/`, `CrypToth.ipynb` (reference-only, D-6).
- **Labels (D-2-style, binding):**
  - machinery-validation outputs keep stage-1 labels (`machinery_null`,
    `machinery_null_weighted`) — they are never re-branded as real;
  - EVERY real output carries `comparison = "real_weighted_primary"` and the pair/arm
    provenance states `pseudo_null: false`, `machinery_validation: false`,
    `weighted_primary: true`;
  - the uniform mirror is labeled `comparison = "uniform_mirror_sidecar"` everywhere
    (validation traceability, D-15 §1);
  - the apo-vs-apo null is labeled `comparison = "apo_vs_apo_machinery_null"`.
- **Determinism:** every new arm writes `run_fingerprint.json` via
  `adapted.pydais.run.write_fingerprint` (static metadata only — no timestamps/timings);
  rerun checks are byte-comparable.

## 1. Objective and must-be-true at completion

**Goal (outcome):** For each of the 10 completed probes, a REAL case-vs-control structural
change comparison — WHAM-weight-stratified case arm (M5 `pick_weighted_frames`, 500 frames)
paired against a uniform apo cMD control arm — joined to the 52 merged fullset hotspots as
per-(probe, merged-site) FF scores and a ranked table, with a machinery-validating
apo-vs-apo null, an all-probes uniform-mirror sidecar, contingency/calibration reporting,
and all stage-2 documents filled with measured numbers.

| # | Truth | Verified by |
|---|---|---|
| S1 | `apo_ctrl` arm exists: uniform even 500 frames over the 80,008-frame concatenated apo stream, protein Cα only, no weights | T1 + params/inventory check |
| S2 | An apo-vs-apo null pair exists with finite, reported \|ID\| distribution (machinery sanity on control data; NOT expected to be exactly 0) | T2 + `apo_null_report.md` |
| S3 | Real weighted-primary pair tables exist for all 10 probes (case `ligN_w0a` vs control `apo_ctrl`), all schema-valid, all labeled real | T3 + schema validators |
| S4 | Uniform-mirror sidecar pairs exist for all 10 probes (`ligN_t0a` vs `apo_ctrl`), labeled sidecar | T4 |
| S5 | Per-(probe, merged-site) FF tables exist against the 52 merged fullset spots (admitted primary + unfiltered sidecar + per-lig pre-merge sidecars), zero-count spots present and logged, never dropped | T5 |
| S6 | Retention sparsity is reported per the contingency protocol; `ID_RETENTION_MIN`/`ADMIT_GATE` untouched | T3/T5/T6 + constants diff |
| S7 | All three stage-2 docs have zero remaining `[FILL: …]`/`[TBD by executor]` markers and `SUMMARY-2.md` exists | T6 |
| S8 | Full suite green (104 + new); one weighted-arm rerun produces an identical fingerprint; stage-1 inputs bit-identical before/after | T7 |

## 2. File map (task → files; planner-fixed)

All NEW files; **no existing source file is edited** (justification for each import instead
of edit is inside the task actions).

```
T1, T3  adapted/control/__init__.py        (new package; clean-room header)
T1, T3  adapted/control/arms.py           (arm specs/build/load; fingerprints)
T2–T5   adapted/control/pairs.py           (cross-root pair, admitted filter, quantiles,
                                            ranked FF tables, join-summary helpers)
T1–T7   adapted/pilot/run_real.py          (stage-2 orchestrator CLI)
T1–T7   adapted/tests/test_control_arms.py (new stdlib-unittest tests)
T6      adaptplans/2_apo_control/{FLOWCHARTS,REPORT-FULL,REPORT-BRIEF}.md  ([FILL]/[TBD] only)
T6      adaptplans/2_apo_control/SUMMARY-2.md                               (new)
```

Stage-1 reuse (read-only): `adapted/out/weighting/lig{1,8}_w0a` (weighted case arms),
`adapted/out/weighting/lig{1,8}/picks.json`, `adapted/out/dais/ligN_t0a` (uniform arms,
10 probes incl. `lig8_t0a`), `adapted/out/pilot/fullset/{hotspots,hotspot_residues,spot_probe}.csv`
+ `hotspot_voxels.npz`, the ten per-lig pre-merge residue tables — resolved per probe by
the stage-1 helper `adapted.weighting.run.hotspot_residues_path(lig)`: lig2–lig7/lig9/lig10
at `adapted/out/hotspot/ligN/hotspot_residues.csv`, **lig1 at
`adapted/out/pilot/lig1/hotspot/hotspot_residues.csv`, lig8 at
`adapted/out/pilot/lig8/hotspot/hotspot_residues.csv`** (verified on disk, 2026-12-19) —
and `tmp/LFS-hrex/ligN/{v1.pdb,v1.xtc,weights.xvg}` + `tmp/LFS-hrex/apo/*` (symlinks,
read-only).

## 3. Output layout and exact tables (stage-2 owned; everything under `adapted/out/control` + `adapted/out/real`)

```
adapted/out/control/
    apo_ctrl/  apo_null_a/  apo_null_b/      # arms; each:
    #   dais_frames/<system>.npz  dais_features.csv  feature_atoms.npz
    #   dais_series.npz  run_fingerprint.json  params_pydais.json  pydais.log
    apo_null/                            # apo-vs-apo machinery null pair:
    #   dais_pairs.csv  id_features.csv  id_residues.csv  id_series.npz
    #   id_top20_positive.csv  id_top20_negative.csv  pair_report.json
    #   apo_null_report.md  dais_admitted/{id_features.csv,id_residues.csv,
    #                                       admitted_filter_report.json}
    #   params_pydais.json  pydais_pair.log
    apo_construct_check.json             # 121 Cα; resid range; resname seq == lig1
    params_control.json                   # written LAST for the apo stages
    control_console.log

adapted/out/real/
    ligN_w0a/          (N in lig2..lig7, lig9, lig10 — NEW weighted case arms; layout
                        identical to the apo arm dirs above)
    ligN/              (all 10 probes)
        picks.json                     # written for the 8 new-build probes;
        #                               lig1/lig8 cite the stage-1 picks.json path
        dais_pair_real/                # REAL weighted-primary pair (case ligN_w0a
        #                               #  vs control apo_ctrl):
        #   dais_pairs.csv  id_features.csv  id_residues.csv  id_series.npz
        #   id_top20_positive.csv  id_top20_negative.csv  pair_report.json
        #   dais_admitted/{id_features.csv,id_residues.csv,admitted_filter_report.json}
        #   params_pydais.json  pydais_pair.log
        dais_pair_uniform_sidecar/     # SIDECAR (case ligN_t0a vs apo_ctrl); same layout
        ff_merged_admitted/            # primary FF join vs the 52 merged fullset spots
        ff_merged_unfiltered/          #   (each: ff_scores.csv params_pyffscore.json
        #                               #    pyffscore.log)
        ff_uniform_sidecar_admitted/   # uniform-sidecar merged join (labeled sidecar)
        ff_uniform_sidecar_unfiltered/
        ff_premerge_admitted/          # per-lig pre-merge sidecar joins (own spot table)
        ff_premerge_unfiltered/
    ff_merged/
        ff_scores_merged_by_probe.csv  # long form: lig,comparison,filter,spot_id,count,
        #                               # ave_score,cor_score,run  (10×2×2×52 = 2080 rows)
        ff_scores_premerge_by_probe.csv
        ff_ranked.csv                   # real_weighted merged only: lig,filter,spot_id,
        #                               # count,ave_score,cor_score,rank,n_voxels,probe_types
        ff_join_summary.csv  ff_join_summary.json
    id_quantiles.csv                    # per (lig, comparison, subset) |ID| quantiles
                                        # + retention + calibration flag
    real_summary.csv  real_summary.json # per-probe headline counts + flags
    real_report.md                      # auto-generated analysis report (numbers anchor)
    stage1_inventory.json               # SHA-256 of every reused stage-1 input (baseline)
    stage1_inventory_check.json         # rehash at verification; per-file identical=true
    rerun_check/lig3_w0a/                # determinism rebuild (arm layout)
    rerun_check.json                     # fingerprint comparison result
    params_real.json                    # written LAST (whole stage)
    real_console.log  test_suite_stage2.log
```

**Run labels (exact strings, used verbatim in `run` columns and provenance):**

| Where | Allowed values |
|---|---|
| `ff_scores.csv` `run` column | `real_weighted_admitted`, `real_weighted_unfiltered`, `real_uniform_admitted`, `real_uniform_unfiltered`, `real_weighted_admitted_premerge`, `real_weighted_unfiltered_premerge` |
| `pair_report.json["comparison"]` | `real_weighted_primary`, `uniform_mirror_sidecar`, `apo_vs_apo_machinery_null` |

All ID/FF CSVs use the existing `adapted/common/io.py` schemas (`id_features`, `id_residues`,
`ff_scores`) — do not invent columns; the combined `*_by_probe.csv`/`id_quantiles.csv`/
`ff_join_summary.csv`/`ff_ranked.csv` are driver-level tables (free-form, like stage-1
`ff_join_summary.csv`/`merged_membership.csv`).

**`id_quantiles.csv` columns (one row per lig×comparison×subset):**
`lig` (`apo` for the null), `comparison`, `pair_dir`, `subset` (`all`|`admitted`), `n`,
`q0,q25,q50,q75,q90,q95,q99,q100` (NumPy-linear |ID| quantiles — levels
`0.0,0.25,0.5,0.75,0.9,0.95,0.99,1.0` as in `adapted.weighting.report.abs_id_quantiles`),
`n_admitted`, `n_retained_admitted` (|ID| >= `ID_RETENTION_MIN` among admitted),
`n_retained_unfiltered`, `calibration_flag` (`ok`|`calibration_needed_D8`).

**`pair_report.json` keys (each pair, beyond the existing stage-1 summary content from
`idscore.distribution_summary`):**
`case`, `control`, `comparison`, `weighted_primary` (bool), `pseudo_null` (false;
  true only for `apo_vs_apo_machinery_null`), `machinery_validation` (true only for the
  null), `n_case_anchors`, `n_matched`, `n_scored`, `n_admitted`, `n_skipped`,
`residue_set_mode: "union"`, `retention: {id_retention_min, admit_gate,
n_retained_admitted, n_retained_unfiltered, calibration_needed_D8}`,
`case_arm_origin` (`stage1_m5_reuse` | `stage2_build`), `label` (human-readable sentence
citing D-15).

**`apo_construct_check.json`:** `n_ca_apo`, `n_ca_lig1`, `resid_min`, `resid_max`,
`same_resid_sequence` (bool), `same_ca_resname_sequence` (bool), `n_hetatm_apo`,
`apo_frames_total` (data-derived), `frames_match_inventory` (bool vs the D-15 fact
80,008), `matches_inventory` (bool, overall). Must come out as 121/121, resid 1–121, all
`true` — else STOP before any pairing.

**`ff_join_summary.csv` columns:** `lig`, `comparison`, `filter` (`admitted`|`unfiltered`),
`join` (`merged`|`premerge`), `n_spots_table`, `n_retained_features`,
`n_nonzero_ff_spots`, `total_count`, `max_abs_id_retained`, `n_zero_count_spots`,
`calibration_flag`, `ff_dir`. `ff_join_summary.json` adds the zero-count spot-id lists.

## 4. Contingency protocol (MANDATORY whenever retained sets come out empty; D-15 §4)

Stage-1 M5 pseudo-null evidence: weighted arms' max admitted |ID| = 3.71 < the 5.0
retention. Expect many/all real weighted-primary retained-admitted sets to be EMPTY. When
that happens, for each affected probe the executor MUST:

1. **Report** the per-probe |ID| quantile tables, admitted AND unfiltered, in
   `id_quantiles.csv` + `pair_report.json` + `real_report.md` + the report documents;
2. **Flag** `calibration_needed_D8` in every table/summary above;
3. **NEVER lower `ID_RETENTION_MIN` or `ADMIT_GATE`** (nor any other constant) — constants
   change only via a future user decision. The unfiltered FF join is the labeled informative
   sidecar (stage-1 M5 precedent) and is NOT presented as the primary method mirror;
4. If ALL 10 probes have empty retained-admitted real sets, also set
   `demux_revisit_trigger: true` in `real_summary.json` and flag it in the reports
   (D-15 §3 revisit condition). Do NOT act on the trigger — a future user decision.

## 5. Tasks

### T1 — Control-arm loader: `apo_ctrl` + three-way-disjoint `apo_null_a`/`apo_null_b`

**Files:** `adapted/control/__init__.py`, `adapted/control/arms.py`,
`adapted/pilot/run_real.py`, `adapted/tests/test_control_arms.py`

**Action (design decisions are FINAL — recorded as D-15 §arm-layout):**

- Null-arm option chosen: **two disjoint 500-frame subsets** (NOT 250+250).
  Justification (restate in the module docstring): (a) matches every established arm
  convention (`N_ARM_FRAMES = 500`; stage-1 t0a/t0b and M5 w0a/w0b); (b) the common
  observed-range ID grid then spans the same arm length (500) as the real comparisons, so
  the null validates exactly the geometry that the real pairs use; (c) measured cost is
  ~15 s per arm at 121 Cα (M2: 14.5 s per 500-frame arm, 0.03 s/frame wall) — negligible.
- Three arms, **pairwise-disjoint** (nulls never share frames with the real control):
  `apo_ctrl` offset 0; `apo_null_a` = data-derived quarter-stride offset
  `n_frames // (4 * N_ARM_FRAMES)` (= 40 at 80,008); `apo_null_b` = half-stride offset
  `n_frames // (2 * N_ARM_FRAMES)` (= 80; the M2 t0b convention). Build index sets with
  `adapted.pydais.ca_frames.even_frame_indices(n_frames, N_ARM_FRAMES, offset)` and
  ASSERT `np.intersect1d` size 0 for all three pairs (raise on collision). All indices
  data-derived (D-12); record `n_frames_total`.
- Inventory contract check (NOT a hardcode used for generation): read the data-derived
  frame count of `tmp/LFS-hrex/apo/apo1us_merged_fit.xtc` and compare with the D-15
  inventory fact (8 runs × 10,001 = 80,008; 1 µs runs, 100.0 ps stride). Mismatch → raise
  with an actionable message (wrong file/env). Record `frames_match_inventory: true`.
  Stage-1 precedent for an expected-frames contract table (assert-only, never
  generation): `adapted/pilot/run_fullset.py::expected_frames(lig)` + its
  `check_frame_weight_params` usage.
- Arm build = pure composition (do NOT edit or call `adapted.pydais.run.run_arm` for the
  apo arms — its provenance string asserts "merged 8-replica t0 stream" semantics that are
  wrong for apo): `ca_frames.extract_ca_frames(top, trj, out_path, system, frame_indices=…)`
  → `ph_gudhi.run_persistence(...)` → `ph_gudhi.read_feature_store` →
  `ph_gudhi.group_features_by_frame(..., n_frames=len(coords))` →
  `track.track_system(...)` → `track.save_series(..., frame_indices=…)`. Write
  `run_fingerprint.json` via `adapted.pydais.run.write_fingerprint(path, files, extra)`
  over the four scientific products with static meta mirroring M2 (system, n_frames,
  n_ca, frame_indices, offsets, constants via `adapted.pydais.run.m2_constants()` — no
  timings). Then params JSON written last with stage label `apo_control_arm` and this
  exact provenance sentence: *"8 independently equilibrated 1 µs runs from the same
  initial structure, 100 ps output stride, concatenated in run order; protein-only (no
  HETATM); plain cMD — uniform sampling, no reweighting (D-15 §6/§7)."*
- Apo data paths (module constants in `arms.py`):
  `APO_TOP = "tmp/LFS-hrex/apo/apo1us_0_pbc_0.pdb"`,
  `APO_TRJ = "tmp/LFS-hrex/apo/apo1us_merged_fit.xtc"`. No weights file exists or is
  needed; do NOT look for one.
- Construct check (driver `apo-arms` stage writes `adapted/out/control/apo_construct_check.json`):
  load both `APO_TOP` and `tmp/LFS-hrex/lig1/v1.pdb` with MDAnalysis, select
  `"protein and name CA"` (`ca_frames.CA_SELECTION`), compare Cα count (expect 121 each),
  resid vectors (expect 1–121, identical), and the Cα resname sequences (expect
  identical). If anything differs → STOP (case/control joins would be invalid).
- CLI (orchestrator `adapted/pilot/run_real.py`), stage `apo-arms`:
  `PYTHONPATH=tmp/gudhi_pkg python -u -m adapted.pilot.run_real --stage apo-arms [--force-arms] [--quiet]`.
  Arm skip rule (mirror stage-1 `_arm_reusable` idea): if `dais_series.npz` +
  `dais_frames/<system>.npz` exist and `params_pydais.json["system"]` matches, skip the
  rebuild unless `--force-arms`. `params_control.json` (whole-apo-stage params, all
  constants + versions + input paths + git hash) is written LAST.
- `adapted/tests/test_control_arms.py` part 1 (stdlib `unittest`): for several synthetic
  `(n_frames, count)` pairs (include a non-round size, e.g. 12345) the three offset sets
  are pairwise disjoint, strictly increasing, in-range; offsets data-derived formula
  returns the documented quarter/half values; a real-data smoke test extracting a
  8-frame apo Cα slice asserts `n_ca == 121`, `resids == 1..121`, and the Cα resname
  sequence equals lig1's (runtime seconds; stage-1 precedent: tests touch `tmp/LFS-hrex/`
  read-only). Module constants/labels asserted (run-label strings verbatim).

**Verify (run these):**

```bash
PYTHONPATH=tmp/gudhi_pkg python -u -m adapted.pilot.run_real --stage apo-arms
python -c "import json;c=json.load(open('adapted/out/control/apo_construct_check.json'));print(c['n_ca_apo'],c['same_resid_sequence'],c['same_ca_resname_sequence'],c['frames_match_inventory'])"
# expect: 121 True True True
PYTHONPATH=tmp/gudhi_pkg python -m unittest discover -s adapted/tests -p 'test_control_arms.py' -v
```

**Done:** the three arm dirs exist under `adapted/out/control/` with that layout;
`apo_construct_check.json` all-true as above and `matches_inventory` true at 80,008 frames;
the three index sets pairwise disjoint (in-driver assert + unit test); no weights touched;
unit tests OK.

### T2 — Apo-vs-apo machinery null: `pair(apo_null_a, apo_null_b)`

**Files:** `adapted/control/pairs.py`, `adapted/pilot/run_real.py` (stage `apo-null`),
`adapted/tests/test_control_arms.py` (add pure-function tests)

**Action:**

- Implement `pair_arms(case_root, case_system, ctrl_root, ctrl_system, out_dir,
  comparison, weighted_primary=False, machinery_validation=False, residue_mode="union",
  case_arm_origin=..., quiet=False)` in `pairs.py` as a cross-root generalization of the
  PROVEN composition in `adapted/weighting/run.py::run_weighted_pair` (do NOT edit that
  file — it hardcodes same-root `{lig}_w0a` vs `{lig}_w0b` and machinery-null labels):
  load both arms (`ca_frames.load_ca_frames`, `track.load_series`), assert
  `np.array_equal(case_resids, ctrl_resids)` (D-12 consistent-topology rule),
  `pair.pair_systems(case_system, ctrl_system, case_series, ctrl_series)` →
  `idscore.score_pairs(pairs, n_frames=case_n_frames)` (case arm's n_frames) →
  `pair_mod.write_pairs_csv(paths["pairs"], pairs)` →
  `idscore.write_id_outputs(out_dir, scores, skipped)` →
  `residues_mod.write_id_residues(path, pairs, case_resids, mode="union")` →
  `idscore.distribution_summary(scores)` → `pair_report.json` (§3 keys; the retention
  block from `pyffscore.join.retain_id_features` semantics — count
  `abs(id_score) >= ID_RETENTION_MIN` among admitted and among all scored) →
  admitted filter (below) → params written last (stage label `pydais_pair`).
  Static-meta fingerprint optional for pairs (M5 pairs had none); keep byte-determinism
  by excluding timings from fingerprints where written.
- Admitted pre-filter: implement `filter_admitted_real(id_features_path,
  id_residues_path, outdir, label)` — same logic as
  `adapted.weighting.run.filter_admitted` but with a stage-2 `label` parameter. (Do NOT
  import the M5 one: its report hardcodes `MACHINERY_LABEL` "NOT method validation",
  which would mislabel real pairs. Justification recorded in the docstring.)
- Null invocation (driver stage `apo-null`): `pair_arms(case_root="adapted/out/control",
  case_system="apo_null_a", ctrl_root="adapted/out/control", ctrl_system="apo_null_b",
  out_dir="adapted/out/control/apo_null", comparison="apo_vs_apo_machinery_null",
  machinery_validation=True, case_arm_origin="stage2_build")`.
- Write `adapted/out/control/apo_null/apo_null_report.md`: n_case_anchors / n_matched /
  n_scored / n_admitted / retained counts; |ID| quantile table (all + admitted — same
  levels as `abs_id_quantiles`); signed-ID range; comparison against the stage-1
  pseudo-null landmarks (M2 lig1_null: 35 matched, admitted median |ID| 2.13, max 6.24;
  uniform fullset per-probe max admitted 4.23–10.40; M5 weighted: max admitted 3.71);
  the explicit statement that **|ID| ≈ 0 is the ideal but NOT the expectation** — the
  expected pass bar is "finite, sane-shaped, deterministic machinery output on control
  data"; the observed quantiles; and the D-15 §2 machinery-validation status sentence.
- Add pure-function unit tests: `pair report` retention-count logic on synthetic
  `id_features` rows; quantile-row assembly; calibration-flag logic; label constants.

**Verify (run):**

```bash
PYTHONPATH=tmp/gudhi_pkg python -u -m adapted.pilot.run_real --stage apo-null
python -c "from adapted.common.io import read_table; r=read_table('adapted/out/control/apo_null/id_features.csv','id_features'); print(len(r))"
python -c "import json;p=json.load(open('adapted/out/control/apo_null/pair_report.json'));print(p['comparison'],p['machinery_validation'],p['n_scored'],p['retention'])"
test -s adapted/out/control/apo_null/apo_null_report.md && echo null-report-ok
```

**Done:** all null-pair tables schema-valid with `case=apo_null_a, control=apo_null_b`;
`pair_report.json` has `comparison="apo_vs_apo_machinery_null"`,
`machinery_validation=true`, `pseudo_null=true`, the |ID| quantiles, and the retention
block; `apo_null_report.md` exists with the quantile table + the not-exactly-zero
statement; unit tests still OK.

### T3 — REAL weighted-primary pairs, all 10 probes (`ligN_w0a` vs `apo_ctrl`)

**Files:** `adapted/control/arms.py` (`build_case_arm`), `adapted/control/pairs.py` (used),
`adapted/pilot/run_real.py` (stages `real`, `inventory`), `adapted/tests/test_control_arms.py`
(case-arm unit tests)

**Action:**

- `build_case_arm(lig, out_root="adapted/out/real", n_workers=None, force=False)`:
  - REUSE: if `lig` is `lig1` or `lig8` and `adapted/out/weighting/<lig>_w0a/` loads
    (frames + series npz present), return those paths with
    `case_arm_origin="stage1_m5_reuse"` and never rebuild (stage-1 immutable). Record the
    stage-1 `picks.json` path (`adapted/out/weighting/<lig>/picks.json`) in pair params.
  - BUILD (the other 8 probes): data-derived frame count via MDAnalysis
    (mirror `adapted.weighting.run.trajectory_n_frames` semantics),
    `load_weights("tmp/LFS-hrex/<lig>/weights.xvg", n_frames)`
    (asserts length + sum≈1), picks =
    `adapted.weighting.subsample.pick_weighted_frames(weights, N_ARM_FRAMES, phase=0.0)`
    (500 frames, phase 0 — the D-15 §1 primary case arm), then the full arm composition
    as in T1 (extract → PH → track → fingerprint → params last) with system
    `ligN_w0a` under `adapted/out/real/ligN_w0a/`. Params label the arm
    `real_weighted_case_arm`, `variant="wham_stratified_primary"`, and include the ESS
    block (`adapted.weighting.subsample.ess(weights)` and
    `ess(weights[picks])`) exactly as M5 did, plus `D-15` citation. Write
    `adapted/out/real/<lig>/picks.json` (same fields as M5's: picks_w0a, ess_full,
    ess_picked_w0a, n_frames, weight_sum; picks_w0b NOT built in stage 2).
    Do NOT edit `adapted/weighting/run.py` (its CLI `choices` restricts `--ligs`, but the
    module functions are lig-agnostic; we import only
    `subsample.pick_weighted_frames`/`ess` — justification: `compute_picks` also builds
    w0b and writes machinery-null-labeled provenance, both unwanted for stage 2).
- Real pair per probe (driver stage `real`): `pair_arms(case_root=<weighting_root for
  lig1/lig8 else "adapted/out/real">, case_system="ligN_w0a", ctrl_root="adapted/out/control",
  ctrl_system="apo_ctrl", out_dir="adapted/out/real/<lig>/dais_pair_real",
  comparison="real_weighted_primary", weighted_primary=True,
  case_arm_origin=<per above>)` — writes `id_features.csv` (`case=ligN_w0a`,
  `control=apo_ctrl`), `id_residues.csv`, plus `dais_admitted/` admitted copies via
  `filter_admitted_real(label="real_weighted_primary admitted pre-filter (D-15)")`.
- Stats + retention per contingency (§4): every real pair's `pair_report.json` carries the
  full |ID| distribution + retention block + `calibration_needed_D8` flag; the driver
  accumulates per-probe rows for `id_quantiles.csv` and `real_summary.{csv,json}`
  (comparison-real rows assembled in the `report` stage, T6, from the pair reports).
- Driver stage `inventory`: record SHA-256 (stdlib `hashlib`, mirror
  `pydais.run.sha256_file`) of every reused stage-1 input that stage 2 reads —
  the two M5 arm dirs' `dais_series.npz`+`params_pydais.json`, all ten
  `adapted/out/dais/ligN_t0a/dais_series.npz`, the fullset tables
  (`hotspots.csv`, `hotspot_residues.csv`, `hotspot_voxels.npz`, `spot_probe.csv`), and
  the ten per-lig pre-merge `hotspot_residues.csv` files as resolved by
  `adapted.weighting.run.hotspot_residues_path` (see §2) — into
  `adapted/out/real/stage1_inventory.json` (map path→sha256, plus counts). Run this
  BEFORE any pairing stage.
- Unit tests: reuse-vs-build decision logic (path-existence table), picks manifest field
  presence on a synthetic case, retention/calibration helpers, no test writes outside
  `adapted/out/tests/` (create if needed, mirroring `adapted/out/dais/tests/`).

**Verify (run):**

```bash
PYTHONPATH=tmp/gudhi_pkg python -u -m adapted.pilot.run_real --stage inventory
PYTHONPATH=tmp/gudhi_pkg python -u -m adapted.pilot.run_real --stage real
for N in 1 2 3 4 5 6 7 8 9 10; do python -c "from adapted.common.io import read_table; r=read_table('adapted/out/real/lig$N/dais_pair_real/id_features.csv','id_features'); assert all(x['case']=='lig${N}_w0a' and x['control']=='apo_ctrl' for x in r); print(len(r))"; done
python -c "import json;p=json.load(open('adapted/out/real/lig1/dais_pair_real/pair_report.json'));print(p['comparison'],p['weighted_primary'],p['pseudo_null'],p['case_arm_origin'],p['retention'])"
ls adapted/out/real/lig1_w0a 2>/dev/null || echo "lig1 arm correctly NOT rebuilt in real root (reuse)"
```

**Done:** 10 real pair dirs with schema-valid tables labeled `real_weighted_primary`,
`pseudo_null=false`, `machinery_validation=false`, case `ligN_w0a` (lig1/lig8 = stage-1
reuse, provenance says so; the other 8 = new arms + `picks.json` in this stage with ESS);
every pair has the retention block + calibration flag; per-probe |ID| data in the pair
reports ready for T6 assembly; `stage1_inventory.json` exists with 28 hashed files
  (2 M5 arms × 2 files + 10 uniform arms × 1 file + 4 fullset tables + 10 per-lig residue
  tables; report the exact count in `SUMMARY-2.md`).

### T4 — Uniform-mirror SIDECAR pairs (`ligN_t0a` vs `apo_ctrl`), all 10 probes

**Files:** `adapted/pilot/run_real.py` (stage `sidecar`; uses `pairs.pair_arms`)

**Action:** For each probe: `pair_arms(case_root="adapted/out/dais", case_system="ligN_t0a",
ctrl_root="adapted/out/control", ctrl_system="apo_ctrl",
out_dir="adapted/out/real/<lig>/dais_pair_uniform_sidecar",
comparison="uniform_mirror_sidecar", weighted_primary=False,
case_arm_origin="stage1_uniform_arm")`. The uniform arms are read in place — never
rebuilt, never modified. Write the same admitted copies + retention/calibration blocks
(D-14(iii) admitted-pre-filter method mirror, labeled SIDECAR per D-15 §1: published-method
semantics for validation traceability; the weighted-primary remains the methodological
contribution, the D-5 uniform-first history is cited in the report docs).

**Verify (run):**

```bash
PYTHONPATH=tmp/gudhi_pkg python -u -m adapted.pilot.run_real --stage sidecar
for N in 1 2 3 4 5 6 7 8 9 10; do python -c "from adapted.common.io import read_table; r=read_table('adapted/out/real/lig$N/dais_pair_uniform_sidecar/id_features.csv','id_features'); assert all(x['case']=='lig${N}_t0a' and x['control']=='apo_ctrl' for x in r); print(len(r))"; done
python -c "import json;p=json.load(open('adapted/out/real/lig9/dais_pair_uniform_sidecar/pair_report.json'));print(p['comparison'],p['weighted_primary'])"
```

**Done:** 10 sidecar pair dirs, schema-valid, `comparison="uniform_mirror_sidecar"`,
`weighted_primary=false`, uniform arms untouched; retention + calibration blocks present
for T6.

### T5 — FF joins to the merged fullset hotspots (52 spots) + pre-merge sidecars

**Files:** `adapted/control/pairs.py` (FF join helpers), `adapted/pilot/run_real.py`
(stage `ff`)

**Action:**

- FF join semantics (D-15 §7 — paper-faithful U-spots): all real joins go to the MERGED
  fullset tables: `adapted/out/pilot/fullset/hotspot_residues.csv` (52 spots, schema
  `hotspot_residues`; the per-lig pre-merge tables are SIDEcar joins). Per-lig pre-merge
  join path is RESOLVED per probe by importing the stage-1 helper
  `adapted.weighting.run.hotspot_residues_path(lig)` (pure path resolver, lig-agnostic;
  lig1/lig8 resolve under `adapted/out/pilot/lig{1,8}/hotspot/`, the others under
  `adapted/out/hotspot/ligN/` — see §2; verified on disk). Per-probe spot counts
  (lig1=10, lig2=9, lig3=7, lig4=10, lig5=14, lig6=8, lig7=13, lig8=10, lig9=8, lig10=6)
  are read data-derived from the resolved table, never hardcoded.
- Use the PROVEN stage-1 in-process pattern (mirror
  `adapted/pilot/run_fullset.py::run_ff_joins` lines 567–599 — import, do not edit):
  `from adapted.pyffscore.run import run_scoring` and call it with an
  `argparse.Namespace(id_features_csv=…, id_residues_csv=…,
  hotspot_residues_csv=…, run=<label §3>, id_retention_min=float(ID_RETENTION_MIN),
  multirun_sd_drop=float(MULTIRUN_SD_DROP), out=<dir>, quiet=True)`. This writes
  `ff_scores.csv` + `params_pyffscore.json` + log per join dir. `ID_RETENTION_MIN`
  (`|ID| >= 5.0`) and `ADMIT_GATE` are used as-is (contingency §4).
- Joins per probe (`lig`, all 10):
  1. `ff_merged_admitted/` ← admitted real ID tables (`dais_pair_real/dais_admitted/`)
     vs merged 52-spot table — **PRIMARY deliverable**, `run="real_weighted_admitted"`;
  2. `ff_merged_unfiltered/` ← unfiltered real tables vs merged —
     `run="real_weighted_unfiltered"` (informative sidecar, stage-1 M5 precedent);
  3. `ff_uniform_sidecar_admitted/` and `ff_uniform_sidecar_unfiltered/` ← sidecar-pair
     admitted/unfiltered tables vs merged — labeled sidecar;
  4. `ff_premerge_admitted/` and `ff_premerge_unfiltered/` ← admitted/unfiltered real
     tables vs the probe's own pre-merge spot table (stage-1 M4 convention preserved).
- Zero-count spots: `compute_ff_scores` already emits all spots with Count=Ave=Cor=0;
  REQUIRE every merged join to have exactly 52 rows and log zero-count spot-id lists in
  `ff_join_summary.json` (never drop rows).
- Combined tables (driver): `ff_scores_merged_by_probe.csv` and
  `ff_scores_premerge_by_probe.csv` (long form, §3 columns; read each per-lig
  `ff_scores.csv` via `io.read_table(path, "ff_scores")` and prepend lig/comparison/filter
  columns from the §3 run labels); `ff_ranked.csv` = for `comparison=real_weighted` merged
  joins only: rank per (lig, filter) by `cor_score` descending, ties → `method="min"`
  pandas rank, joined with `n_voxels`,`probe_types` from
  `adapted/out/pilot/fullset/hotspots.csv`;
  `ff_join_summary.csv/.json` rows per (lig, comparison, filter, join) with the §3
  columns (counts via `retain_id_features` output lengths, `n_nonzero_ff_spots`,
  `total_count`, spot lists).
- `params_real.json` still written last (T6/T7 finalize).

**Verify (run):**

```bash
PYTHONPATH=tmp/gudhi_pkg python -u -m adapted.pilot.run_real --stage ff
python - <<'EOF'
import csv
rows=list(csv.DictReader(open('adapted/out/real/ff_merged/ff_scores_merged_by_probe.csv')))
prim=[r for r in rows if r['comparison']=='real_weighted' and r['filter']=='admitted']
assert len(prim)==520 and len({r['lig'] for r in prim})==10, (len(prim))
for lig in ('lig1','lig5','lig10'):
    spots={r['spot_id'] for r in prim if r['lig']==lig}
    assert len(spots)==52 and all(1<=int(s)<=52 for s in spots)
print('merged-join rows:', len(rows))
EOF
python -c "import csv;r=list(csv.DictReader(open('adapted/out/real/ff_merged/ff_join_summary.csv')));print(len(r), sum(1 for x in r if x['calibration_flag']=='calibration_needed_D8'))"
```

**Done:** each of the 10 probes has its 6 join dirs + 52-row merged joins; combined
`ff_scores_merged_by_probe.csv` has exactly 2080 merged rows (10×2×2×52) with the §3 run
labels; the premerge long table has 95 spots × 2 filters = 190 rows (per-lig spot counts
10/9/7/10/14/8/13/10/8/6 = 95, read data-derived from the resolved per-lig tables —
note lig8's own table HAS 10 spots at `adapted/out/pilot/lig8/hotspot/`; it is the lig8
t0b/`dais_pair` that does not exist in stage 1); `ff_ranked.csv`
and `ff_join_summary.csv/.json` complete with zero-count spot lists and calibration
flags; zero probes dropped.

### T6 — Reports, flowchart numbers, `SUMMARY-2.md`

**Files:** `adaptplans/2_apo_control/REPORT-FULL.md`, `REPORT-BRIEF.md`, `FLOWCHARTS.md`
(marker replacement ONLY — fixed prose must not be reworded),
`adaptplans/2_apo_control/SUMMARY-2.md` (new),
`adapted/pilot/run_real.py` (stage `report`), `adapted/control/pairs.py` (assembly helpers)

**Action:**

- Driver stage `report` assembles, from the pair reports + join tables only (no re-runs):
  `id_quantiles.csv` (42 rows: 1 apo-null pair + 10 real + 10 sidecar, subsets
  `all`+`admitted`; `apo` row from `adapted/out/control/apo_null/pair_report.json`),
  `real_summary.csv/.json` (per lig: n_scored, n_admitted, n_retained_admitted/unfiltered
  per comparison, calibration flags, `demux_revisit_trigger` if §4 rule fires), and
  `real_report.md` (auto tables: per-probe ID quantiles; per-probe FF nonzero-counts;
  top-10 ranked merged spots per filter for the primary; the calibration/contingency
  statements in fixed sentences whose numbers come from the tables).
  Keep the auto-report's wording free of the literal marker strings (see next bullet).
- Replace every `[FILL: …]` marker in `REPORT-FULL.md`/`REPORT-BRIEF.md` and every
  `[TBD by executor]` in `FLOWCHARTS.md` with the measured values citing the artifact
  paths (`id_quantiles.csv`, `ff_join_summary.csv/.json`, `ff_ranked.csv`,
  `real_summary.json`, `rerun_check.json`, `apo_null_report.md`,
  `test_suite_stage2.log`). Keep the surrounding sentences byte-identical except for the
  marker spans.
- Write `SUMMARY-2.md` in the stage-1 summary style (see `SUMMARY-FULLSET.md` / `M5`):
  outcome; files created (source + artifacts, tree form); constants/deviations used
  (reference D-15, both DOIs); verification section (the exact commands + counts);
  compliance section (no installs/deletions/commits; stage-1 immutable; labels
  everywhere). State explicitly: constants untouched; contingency outcome per probe; the
  weighted-primary/sidecar/machinery-null label inventory.

**Verify (run):**

```bash
PYTHONPATH=tmp/gudhi_pkg python -u -m adapted.pilot.run_real --stage report --quiet
grep -n "\[FILL: \|\[TBD by executor\]" adaptplans/2_apo_control/REPORT-FULL.md adaptplans/2_apo_control/REPORT-BRIEF.md adaptplans/2_apo_control/FLOWCHARTS.md && echo "MARKERS REMAIN - FIX" || echo all-markers-filled
test -s adaptplans/2_apo_control/SUMMARY-2.md && echo summary-exists
python -c "import csv;r=list(csv.DictReader(open('adapted/out/real/id_quantiles.csv')));print(len(r))"
```

**Done:** zero markers remain in the three docs; `SUMMARY-2.md` exists; `id_quantiles.csv`
has 42 rows; every number filled in the docs matches the artifact tables (spot-check three
values against the CSVs and note the checks in `SUMMARY-2.md`).

### T7 — Full-suite verification + determinism + stage-1 immutability

**Files:** `adapted/pilot/run_real.py` (stages `rerun-check`, `inventory-check`)

**Action:**

- Determinism: driver stage `rerun-check` rebuilds ONE new weighted case arm — `lig3_w0a`
  (fixed choice: it is a new-build probe, so the check exercises the full stage-2 arm
  path; lig1/lig8 are reuse and lig3 is mid-set) into
  `adapted/out/real/rerun_check/lig3_w0a/`, then compares the two `run_fingerprint.json`
  files (source-of-record arm `adapted/out/real/lig3_w0a/` vs the rebuild) — they contain
  static metadata + SHA-256 of the four scientific products, so byte-identity is expected;
  write `adapted/out/real/rerun_check.json`
  `{lig, source_dir, rerun_dir, identical, fingerprints: {source_sha256, rerun_sha256},
  per_file: {dais_frames: bool, dais_features: bool, feature_atoms: bool,
  dais_series: bool}}`. Mismatch → STOP and report (do not tune anything).
- Stage-1 immutability: driver stage `inventory-check` rehashes every file in
  `stage1_inventory.json` into `stage1_inventory_check.json`
  `{files: {path: {before, after, identical}}, all_identical}`. Any
  `identical: false` → STOP and report.
- Full suite (write the log under the stage dir):

```bash
PYTHONPATH=tmp/gudhi_pkg python -m unittest discover -s adapted/tests -p 'test_*.py' -v 2>&1 | tee adapted/out/real/test_suite_stage2.log
```

Expect **104 pre-existing + all new tests, 0 failures** (the 104 count is the verified
2026-12-19 baseline; state the final total in `SUMMARY-2.md`).
- Final compliance sweep (report in `SUMMARY-2.md`): no writes outside
  `adapted/out/control`, `adapted/out/real`, `adapted/out/tests`, the marker fills in
  `adaptplans/2_apo_control/`, and the new source files; `git status --porcelain` shows no
  staged commits and no modifications to locked paths (`adapted/common/constants.py`,
  `adapted/pydais/`, `adapted/weighting/`, `adapted/pyffscore/`, `adapted/pyhotspot/`,
  `adapted/pilot/run_pilot.py`, `adapted/pilot/run_fullset.py`, fences, `tmp/`).
- `params_real.json` written LAST covering the entire stage (both out roots, all stages,
  constants, versions, git hash, inventory + rerun results).

**Verify (run):**

```bash
PYTHONPATH=tmp/gudhi_pkg python -u -m adapted.pilot.run_real --stage rerun-check
PYTHONPATH=tmp/gudhi_pkg python -u -m adapted.pilot.run_real --stage inventory-check
python -c "import json;print(json.load(open('adapted/out/real/rerun_check.json'))['identical']);print(json.load(open('adapted/out/real/stage1_inventory_check.json'))['all_identical'])"
tail -2 adapted/out/real/test_suite_stage2.log
python -c "import json;p=json.load(open('adapted/out/real/params_real.json'));print(sorted(p['output_dirs']))"
```

**Done:** `rerun_check.json` has `identical: true` (all four per-file booleans true);
stage-1 inventory `all_identical: true`; suite log ends `OK` with 104+new tests and 0
failures; `params_real.json` exists and was the last file written under `adapted/out/real/`.

---

## 6. Runtime budget (measured stage-1 anchors, 121 Cα)

Per-arm PH ≈ 0.83 CPU s/frame, ≈ 0.03 s/frame wall at 32 workers (~15 s per 500-frame arm);
pairs/FF ≈ 1 s each. Full stage-2 single-command budget (3 apo arms + 8 case arms + 21
pairs + 60 joins + summaries): **well under 15 minutes**; `--stage all` is the intended
one-shot entry (`python -u -m adapted.pilot.run_real --stage all` runs T1→T6 in order;
T7 stages run after). Memory: the M2 guard (`ph_gudhi.memory_worker_cap`) applies
unchanged; apo/lig arms are the same 121-Cα size class as all measured stage-1 runs.

## 7. Output

After T1–T7: `adaptplans/2_apo_control/SUMMARY-2.md` (see T6). No git commits — the user
commits when they choose. If ANY signature in this plan disagrees with the code on disk
(all were grep-verified on 2026-12-19: `ca_frames.even_frame_indices/extract_ca_frames`,
`ph_gudhi.run_persistence/read_feature_store/group_features_by_frame`,
`track.track_system/save_series/load_series`, `pair.pair_systems`,
`idscore.score_pairs/write_id_outputs/distribution_summary`,
`residues.write_id_residues`, `pydais.run.write_fingerprint/m2_constants`,
`weights.load_weights`, `weighting.subsample.pick_weighted_frames/ess`,
`weighting.report.abs_id_quantiles`, `weighting.run.hotspot_residues_path`,
`pyffscore.run.run_scoring`,
`pyffscore.join.retain_id_features`, `pyffscore.scores` writers, `io.read_table`,
`provenance.base_run_params/write_params_json/setup_logging`), STOP and report the
mismatch — do not adapt silently.
