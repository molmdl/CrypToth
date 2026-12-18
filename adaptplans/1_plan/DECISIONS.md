# DECISIONS — Stage-1 planning kickoff (2026-12-17)

Authoritative record of user-locked gates for the pure-Python CrypToth adaptation onto
LFS-HREX sampling. **Supersedes any conflicting default stated elsewhere** in the
exploration reports. All planning documents (PLAN-REPORT, module plans M1–M5) MUST conform
to this file.

Sources: user kickoff Q&A on 2026-12-17; `adaptplans/0_explore/HANDOFF.md` §3/§9 gates;
`adaptplans/0_explore/EXPLORE-REPORT.md` §9.

---

## Locked decisions

**D-1 Pilot dataset = BRD4, via the user-curated symlink set `tmp/LFS-hrex/`.**
10 completed probe types (`lig1`–`lig10`; `ligMQO` still running), one production repeat
each (t0). Primary pilot probe = `lig1` (nominal choice, user may override); `lig8`
doubles as the length-heterogeneity robustness case (50,008 vs 30,008 frames). Full
verified facts: `DATA-INVENTORY.md`. Secondary validation input (repo-internal): the
shipped 2AM9 sample `cosmdanalyzer/sample_input/multi/` — the exact inputs of the oracle
run — for fidelity comparison against `tmp/cosmd_out/multi/` (see D-13).

**D-2 Water-only control arm: POSTPONED (user, 2026-12-17).**
No water-only controls are stored on this machine (disk-footprint rationale).
- Postponed **with a note**, kept as a future gate (not planned work now). Future control
  spec, for when it is revived: same BRD4 protein form, topology with residue numbering
  consistent with the HREX runs, plain-water bath, ensemble comparable to the case arm.
- The repeat-vs-repeat **null test is also deferred**: only the first production repeat
  (t0) is symlinked; repeats are still running for some ligands. When t1 is symlinked,
  run the null comparison (t0 vs t1 of one probe; expect ID ≈ 0).
- Until then, `pydais` (M2) machinery is built and **plumbing-validated** only
  (end-to-end runs, determinism, sane shapes/curves). ID-score validation remains a
  documented gate.

**D-3 Smoothing substitute for MARS (`earth()`): LOWESS via statsmodels** (already in `py3`).
Documented as a deviation from the original in the tool docs; smoothing parameters
cited from EXPLORE-REPORT §5.

**D-4 Exposed-atom admittance radius: 3.5 Å (paper text), NOT the original code's 5.0 Å.**
Kept as a single named constant used everywhere that radius appears. Comparisons against
the original-cosmdanalyzer oracle outputs (`tmp/cosmd_out/multi/`) carry this documented
parameter deviation — compare with tolerance and state it in validation reports.

**D-5 Weighting: uniform-weight mirror of the published method first.**
The pilot (M4) runs unweighted frames, inheriting the published method semantics for
validation. WHAM weight-aware extensions (frame subsampling ≤500/arm, weighted counting)
are deferred to **M5**, after pilot validation, and labeled as a methodological
contribution.

**D-6 Clean-room policy — default clean-room, user-authorized R→Python exception.**
- Default: implement from the papers + EXPLORE-REPORT spec + handoffs (clean-room).
- **User exception:** the R-language components (DAIS R scripts and
  `PU-Change-Point.R`) MAY be ported R→Python directly.
- **Consequence (must appear in derived module headers + docs):** direct R→Python ports
  of AGPL-3.0 code are derivative works; if the tool is shared/distributed, ported
  modules (and combined works containing them) must carry **AGPL-3.0** plus attribution.
  Internal academic use unaffected.
- `cosmdanalyzer/` (Python, AGPL) stays reference-**only**: 1:1 porting of it is NOT
  authorized.
- OPEN item (later, if the user ever distributes): overall distribution license of the
  adapted tool.

**D-7 GUDHI 3.13.0: `PYTHONPATH=tmp/gudhi_pkg` import.** No installs into any env;
`environment.yml` formalization deferred ( exploration-grade setup stays sanctioned).

**D-8 Deferred to pilot calibration (M4), decided empirically then:**
occupancy-grid voxel threshold (author's criterion: aim ≈20–30 raw clusters);
|ID| ≥ 5 retention-rule scale verification.

**D-8 backfill (M4 Task 1, 2026-12-17):** mode-A occupancy threshold
`OCC_THRESHOLD_LFS = 5.080166852e-05` on the lig1 WHAM-weighted fraction
grid.  Refined 48-point log sweep (1e-5...2e-4; raw per-probe and post-merge
counts): the author's ≈20–30 raw-cluster band does **not** exist on this
normalization (maximum 10 raw clusters).  Selected the knee/max-count
plateau: 4.617e-5...5.590e-5 gives 10 raw / 10 post-merge clusters at each
of 4 points; the locked value is its geometric midpoint.  Bracketing sweep
points: 4.332e-5 (8 raw / 8 post-merge) and 5.958e-5 (8 / 8).  Deviation
from the author's 20–30 criterion is documented in
`adapted/out/pilot/lig1/threshold_sweep_refined.csv` (+ `.json`,
`threshold_choice.json`).  The value is applied per run via
`--occ-threshold`; **locked into `adapted/common/constants.py`
(2026-12-18) per the M4 user checkpoint (D-14)**.  The |ID| >= 5
retention scale is NOT finalized here: M2 pseudo-null admitted |ID| median
2.13 / max 6.24 (unfiltered median 2.24 / max 10.96); retention/admission
remains a Task-5 user-checkpoint decision (no matcher change).

**D-14 M4 checkpoint outcome (user, 2026-12-18: "pass, continue" after
PyMOL acceptance).**  M4 Tasks 4–5 approved; defaults adopted:
(i) extend the same pipeline to all 10 completed probes (fullset run);
(ii) `OCC_THRESHOLD_LFS = 5.080166852e-05` locked into constants.py;
(iii) `admitted=true` pre-filter remains the PRIMARY FF input
(method-mirror); unfiltered sidecar kept;
(iv) Ave.Score stays UNWEIGHTED (paper/plan text); the original R's
count-weighted discrepancy stays documented (SUMMARY-M3), not adopted;
(v) M5 weight-aware extension proceeds (wave 4).
All five remain cheaply flippable (constants/flags); threshold re-sweep
advised if any normalization choice changes.

**D-9 Environment: `py3` is the primary env for ALL adapted code** (MDAnalysis replaces
every rdkit use; no rdkit anywhere in the new toolchain). `prolif` runs the *original*
cosmdanalyzer oracle only (recipe in PRELIM-TEST.md; always `python -u`).

**D-10 Handoffs between stages as CSV/JSON + per-stage provenance JSON written last.**
No filename-encoded data values (anti-pattern from the original
`Pickup-Variation-Data` naming).

**D-11 Data access: user-designated locations ONLY.**
Agents (planning or execution) must NOT search/crawl the user's project filesystem
beyond this repo's own files. Inventory and analysis touch ONLY locations the user
explicitly designates (e.g., a symlinked set of **processed** trajectories they
curate). Reason (user, 2026-12-17): other dirs may contain **incomplete data** that
would lead to wrong conclusions. Any data fact outside the repo that is not in a
designated location must come from the user directly.

**D-12 Trajectory semantics (user-stated 2026-12-17; binding on all planned tasks).**
- `v1.xtc` = production repeat **t0** (first repeat; t1–t3 pending for ≥4 ligands). One
  merged xtc per ligand, **NO demux** — the file interleaves 8 HREX replica streams.
- Trajectories are **rotated-fit** (alignment applied by the user upstream).
- `weights.xvg`: headerless, one WHAM float per merged-stream frame; **sums to exactly
  1.0**; counts 30,008 nominal / **50,008 for lig8** (verified: `DATA-INVENTORY.md`).
- `v1.pdb`: trjconv single-frame box representative ("ligand flooding in water"); probe
  molecules are not HETATM-labeled — identification follows the user's established
  `sdf_receptors.py` conventions (prove in the first execution smoke test).
- Consequences: frame counts are ALWAYS data-derived; loaders assert
  `n_frames == len(weights)`; grid/PBC handling inherits `sdf_receptors.py` conventions
  (that tool already consumes exactly this data form); DAIS feature tracking is
  content-based (no temporal-adjacency assumption about the undemuxed stream).
- The files are symlinks into the user's LFS storage: read-only; never move/rename/delete.

**D-13 Pilot sequencing: validation-first; pyhotspot has two input modes.**
- **Phase I (mode B, repo-internal):** `pyhotspot` consumes the shipped 2AM9 sample
  (`cosmdanalyzer/sample_input/multi/A0{0,1}/output/`: `maxPMAP_*_nVH.dx` thresholded
  grids + `*_position_check2.pdb` frame sets) → hotspots compared against the oracle
  `tmp/cosmd_out/multi/` (13 spots; per-patch `*_info.txt` scores, `spots/spot*.pdb`,
  `spot_probe.toml` probe membership). Known deviation: radius 3.5 Å (D-4). No
  dependency on BRD4 data.
- **Phase II (mode A, production):** `pyhotspot` builds WHAM-weighted occupancy grids
  end-to-end from `tmp/LFS-hrex/` (trajectories + weights; no precomputed grids exist),
  then hotspots/APOL/spots CSV on BRD4. `pydais` case-arm + `pyffscore` joins follow with
  internal-consistency checks only (uniform mirror, D-5); ID-score validation stays gated
  (D-2).

---

## Standing constraints (AGENTS.md / HANDOFF §4 — binding on every planned task)

- Conda-only user-space; **never install/`pip` without explicit user approval** (the user
  fetches wheels themselves); never `sudo`.
- **Never delete files by ANY mechanism** — no `rm`, no `os.remove`, no
  `shutil.rmtree`, no unlink scripts — inline code included. Overwrite-in-place or
  add-only. Stray `__pycache__`: leave alone.
- **Never fabricate references.** Cite Koseki 2025 (JCIM 65:5567,
  doi:10.1021/acs.jcim.4c02111) and the DAIS paper (CSBJ 21:2950,
  doi:10.1016/j.csbj.2023.05.009) in tool docs, plus deviations from both.
- Fenced reference-only originals: `cosmdanalyzer/`, `DAIS/`,
  `source/FF-score_calculator/PU-Change-Point.R`, `CrypToth.ipynb`, `source/`,
  `Input and Setting Files/`.
- Path hygiene in every new document: repo-relative paths; the parent project directory
  (containing `BRD4/`, `code2git/`, `MAPK14/`, `report/`) is referenced via the
  placeholder **`<Umbrella>`**; never write absolute home paths or usernames.

---

## Consequence ledger (accepted trade-offs, to restate in the plans)

1. Oracle comparison (M1 vs `tmp/cosmd_out/multi/`) carries the **3.5 Å vs 5.0 Å radius
   deviation** (D-4) → diff comparisons interpreted with tolerance; sensitivity
   re-check possible later since the value is a named constant.
2. DAIS ID scores are **internally consistent but not bit-comparable** with the original
   R pipeline (persistence backend + smoothing substitution + R-port policy).
3. Water-control arm postponed (D-2, disk) + only t0 repeats present (D-12) → M2 is
   plumbing-validated now; the t0-vs-t1 null test and true case-vs-water validation are
   documented future gates.
4. `lig8` length anomaly (50,008 vs 30,008 frames) → every count/shape is data-derived
   (never hardcoded); `lig8` is the designated robustness case.
