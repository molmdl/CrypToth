# SESSION HANDOFF — Exploration stage `adaptplans/0_explore` → next: plan the pure-Python adaptation

*Written for the agent session that picks this up next. Everything below was verified in the
exploration sessions of 2026-12-08/09 unless marked otherwise. This file is the orientation entry
point; details live in the companion reports referenced inline.*

---

## 0. Mission (the user's purpose, distilled)

Adapt the **CrypToth cryptic-pocket method** (MSMD → occupancy-grid hotspots → persistent-homology
"DAIS" case-vs-water structural-change analysis → ID/FF ranking of hotspots as cryptic-site
candidates) **away from its original mixed-solvent MD protocol and into the user's own sampling**:

- the user's simulations are **LFS-HREX** (enhanced sampling) trajectories of a protein in a bath of
  **different probe-like molecules** (not the paper's six solvents), giving **WHAM per-frame weights**
  (their existing tool `sdf_receptors.py` already computes WHAM-reweighted ligand-occupancy grids,
  free-energy grids −kT· ln ρ, OpenDX out, medoid/cluster machinery);
- sampling/system setup is **already done** by the user — analysis-only adaptation (skip
  exprorer_msmd, cpptraj, tleap; all confirmed replaceable);
- everything should be **pure Python in the existing conda envs**, honoring `AGENTS.md`
  (conda-only; **never install/`pip` without user approval**; **never delete files by any
  mechanism**; no fabricated references; user downloads binaries themselves).

**Current stage status:** exploration COMPLETE (workflow traced, licenses inspected, environments and
gudhi validated, oracle outputs captured). Next stage: **plan the adaptation** (e.g.
`adaptplans/1_plan/...` or the user's preferred GSD flow).

---

## 1. Where everything is

### 1.1 This directory (`adaptplans/0_explore/`)

| File | Contents / when to read |
|---|---|
| `explore.md` | The user's original exploration brief (authoritative statement of intent — read first) |
| **`EXPLORE-REPORT.md`** | Master doc. §2 = full original-workflow diagram + parameter table + code-quality findings; §3 = glue-code pitfalls a rewrite must fix; §4 = what exprorer_msmd outputs are actually consumed (PMAP dx + PDB frames) and how our grid replaces them; **§5 = precise DAIS core spec** (the algorithm the Python rewrite must reproduce, PH backend guidance, smoothing gate); §6 = role mapping onto LFS-HREX + where WHAM weights can enter; §7 = per-component feasibility table (incl. *measured* runtimes); §8 = verified discrepancy log; §9 = decisions/next-step list (updated) |
| `LICENSES.md` | License inventory. Key: **CrypToth repo + DAIS = AGPL-3.0 (non-commercial dual-license)** → clean-room policy (§2 there): reimplement from method descriptions, cite papers, fence originals as reference-only. exprorer_msmd/GUDHI/ripser.py/PACKMOL = MIT; MDAnalysis GPL/LGPL family; R TDA GPL-3 |
| `PRELIM-TEST.md` | Environment validation. §1–4 = running original cosmdanalyzer in the `prolif` env (rdkit there; deterministic, byte-identical reruns; ~12–15 min/sample; use `-u`). **§5 = gudhi wheel validation + DAIS-style smoke test on a real 2AM9 Cα frame** |
| `ci4c02111_paper.txt` | Extracted text of the CrypToth paper (pdftotext -layout; gitignored PDF alongside). Methods section = ground truth for parameters |
| `sdf_receptors.py` | User's existing analysis tool (Phase-28 of their other project): WHAM-weighted grid machinery, weights loader, OpenDX writer, segmentation, occupancy/medoid/PDB conventions — **the style/convention substrate the new code should match** (defaults blocks, params/provenance JSON written last, memory guards, PBC handling, never delete outputs) |

### 1.2 Gitignored but persistent local assets — repo `tmp/` (all on THIS machine)

| Path | What it is / how to use |
|---|---|
| `tmp/gudhi-3.13.0-cp312-...whl` | GUDHI wheel, **user-downloaded** from PyPI; SHA-256 `d7ce52905d147a7e599607758843c7f37525c98e7aeaca87cbbbcbd3adb71598` (verified vs PyPI). If ever missing: ask the user to re-fetch from https://pypi.org/project/gudhi/#files (this exact filename or the cp314 one if the target env is `prolif`) — do NOT download/install yourself |
| `tmp/gudhi_pkg/` | Same wheel unpacked (add-only). Compiled `.so` cannot import from a zipped wheel, so import from here: `PYTHONPATH=tmp/gudhi_pkg` (relative to repo root) — **no installation into any env** |
| `tmp/shims/tomli.py` | 2-line `tomllib`→`tomli` shim (only needed when running *original* cosmdanalyzer on py≥3.11: `PYTHONPATH=tmp/shims`) |
| `tmp/gudhi_smoke_test.py` | Self-path-resolving smoke test: extracts 250 protein Cα from a sample frame, full Rips to 20 Å, dims 0–2, `persistence_pairs()` locations; **last result: PASSED, ≈2 s/frame, 3.6 M simplices, 1.2 GB peak** |
| `tmp/cosmd_out/multi/` | **Oracle outputs** of the original cosmdanalyzer on the shipped 2-probe sample (13 hotspots, spot_probe.toml, all_info.txt, spots/*.pdb, APOL-marker `_out.pdb`s) — byte-identical across two independent runs; use as the reference when validating our clean-room hotspot stage |
| `tmp/cosmd_run.log` | Visible (unbuffered) stdout record of that oracle run |

### 1.3 Original code locations (reference-only; fence off)

- `cosmdanalyzer/` (in-repo, AGPL) + `cosmdanalyzer/sample_input/multi/` (2AM9 sample w/
  `maxPMAP_*_nVH.dx` + `*_position_check2.pdb`); `DAIS/` (R clone, gitignored, AGPL);
  `source/FF-score_calculator/PU-Change-Point.R`; `CrypToth.ipynb` (protocol screenshots;
  Pickup-Variation-Data naming `A00-008_vs_WT-018_4.403.pdf` = ID score in filename — do NOT
  replicate this pattern; use JSON/CSV handoffs). `Input and Setting Files/` = exprorer YAMLs,
  useful for protocol parameters only.

---

## 2. Environment contract (validated 2026-12-09)

| Env | Role | Notes |
|---|---|---|
| **`py3`** (3.12.6; the user's preference) | **Primary env for ALL new adapted code** | Has MDAnalysis 2.7.0, numpy 1.26.4, scipy 1.14.1, sklearn 1.5.2, gridData (`import gridData`), pandas, matplotlib, **statsmodels (LOWESS option)**, networkx. GUDHI via `PYTHONPATH=tmp/gudhi_pkg`. No rdkit — **by the user's explicit choice** — and none needed: MDAnalysis replaces every rdkit use for the new pipeline |
| **`prolif`** (3.14.1) | Oracle only: running *original* cosmdanalyzer (rdkit 2025.9.3 lives here) | Run recipe: from `cosmdanalyzer/` dir, `PYTHONPATH=../tmp/shims python -u cosmdanalyzer.py -s setting.toml <out> sample_input/multi -v` (always `-u`: stdout is block-buffered to file and one buffered log was lost) |
| R / AmberTools / cpptraj | **Not needed** | No R anywhere on PATH; none required by the adapted method |

Reproducibility conventions to inherit from the user's `sdf_receptors.py`: defaults as named
constants, params/provenance JSON written LAST, memory guards, overwrite-in-place (never delete),
log under the output dir.

---

## 3. What the adaptation must produce (spec for the planner)

Inputs (all from the user — **confirm paths/availability at planning kickoff**):

- [ ] LFS-HREX (mixed/co-solvent) trajectories + a topology with **consistent residue numbering**;
      ligand/probe-like molecules identified per type (the "probe" role) incl. per-copy info
- [ ] WHAM per-frame weights (already their native format: plain one-float-per-line or xvg — reuse
      the `load_weights` pattern from `sdf_receptors.py`)
- [ ] **Water-only control trajectories of the same protein** — REQUIRED for the DAIS case-vs-control
      arm; if these don't exist yet, the method is blocked on generating them (surface early!)
- [ ] Pilot target protein choice (suggest: one where results can be eyeballed; the 2AM9 sample of
      the original repo can serve as a fixed oracle case)

Outputs (per CrypToth semantics, cleaner engineering): ranked hotspots with **FF score** (and
per-feature **ID scores**), per-hotspot residue ("U-spots-like") tables, APOL-style marker PDBs for
PyMOL inspection, per-stage provenance JSON. Data handoffs between stages as CSV/JSON (no filenames
as data carriers).

Method skeleton the planner should turn into modules (details in EXPLORE-REPORT §2, §5, §6):

1. **M1 `pyhotspot`** — WHAM-weighted per-molecule-type heavy-atom occupancy grid (their grid code)
   → voxel threshold + exposed-atom admittance (cKDTree, 5.0 Å) → DBSCAN (ε=3.0 Å, minPts=7; voxel
   units) → cross-molecule merge at ≥20 % voxel overlap → per-hotspot patch residues → APOL PDBs +
   spots CSV. Threshold re-derived on their normalization, targeting ≈20–30 raw clusters (author's
   empirical criterion). Original-cosmdanalyzer outputs in `tmp/cosmd_out/multi` = comparison oracle.
2. **M2 `pydais`** — per-frame Cα clouds (MDAlignment conventions as in their Phase-28 tools);
   gudhi `RipsComplex(max_edge_length=20)→SimplexTree(max_dimension=3)→compute_persistence→
   persistence_pairs()` (≈2 s/frame; multiprocessing over frames; memory re-check >400 residues);
   frame-1-anchored greedy feature tracking (participating-Cα-set overlap > 0.75, dim-matched);
   case-vs-control pairing; polar transform r=√(b²+d²), θ=atan((d−b)/b); MAD outlier rule;
   normalization y=r/r₀, z=θ−θ₀; smoothing (USER GATE: statsmodels LOWESS vs scipy spline vs
   Savitzky–Golay — R original used `earth()` MARS); ID score = Σ(y_case − y_ctrl) over a 100-pt
   grid; admission gate |y_case(1) − y_ctrl(1)| < 0.05; change-point → residue numbers.
3. **M3 `pyffscore`** — |ID| ≥ 5 retention (verify scale on pilot); per-residue mean |ID|; join to
   hotspot residue sets; per-spot Count / Ave.Score / Cor.Score = Count×Ave/N_res; multi-run
   averaging with >1 SD-from-mean-of-means outlier-drop (rule stated in CrypToth.ipynb cell 29;
   the original `Estimate-Average-Scores.R` is missing from the public repo — reimplement from the
   notebook description, and note it).
4. **M4 pilot integration + validation** on one protein/one molecule + water control; compare
   hotspots against the oracle sample; sanity-eyeball APOL PDBs; only then extend to full molecule
   set / multi-run.
5. **M5 weighted extension (post-pilot, labeled as a methodological contribution)** — WHAM weights
   beyond the grid (weight-aware frame subsampling ≤500/arm, weighted FF counting). Keep the pilot
   **uniform-mirror** of the published method first for inheritable validation.

Gates to ask the user at planning (EXPLORE-REPORT §9, updated): smoothing substitute; patch radius
(5.0 Å code vs 3.5 Å paper); uniform-first vs weighted-first (recommend uniform-first);
clean-room confirmation (recommend yes); formal gudhi env inclusion now vs deferred (recommend
deferred while exploration-grade); calibration decisions for occupancy threshold and |ID| retention
on the pilot.

---

## 4. Hard do's / don'ts (distilled)

1. **Clean-room only for new code** (LICENSES.md §2): implement from the papers + EXPLORE-REPORT
   §2/§5 + this handoff; never copy from cosmdanalyzer/DAIS/PU-Change-Point.R (AGPL-3). Cite
   Koseki 2025 (JCIM 65:5567, doi:10.1021/acs.jcim.4c02111), the DAIS paper (CSBJ 21:2950,
   doi:10.1016/j.csbj.2023.05.009), and mention deviations from both.
2. Leave the original repos/DAIS clone untouched; reference-only.
3. **No installs**: anything package-shaped → ask the user (they download wheels themselves);
   `tmp/gudhi_pkg` via PYTHONPATH is the sanctioned pattern. `gudhi` for `prolif` would be the
   cp314 wheel — only if the user ever asks for TDA in that env.
4. **No file deletion, ever** (`AGENTS.md`); overwrite-in-place / add-only; beware stray `__pycache__`
   (gitignored, leave alone).
5. Don't port the original's bugs/patterns (EXPLORE-REPORT §3, §8): filename-encoded scores,
   `list.files+grep` data flow, the dead `sep.id` line, hardcoded `center :1-420`, `Pickup_Atoms`
   auto-create-all-atoms footgun, buffered-stdout log loss, 5.0-vs-3.5 Å radius ambiguity (gate it).
6. Fidelity caveats to state in tool docs (not blockers): gudhi `persistence_pairs()` vertex sets ≈
   DAIS `cycleLocation` roles but not bit-identical; smoothing substitute ≠ MARS; ID scores therefore
   not bit-comparable with a hypothetical R run — but the pipeline is internally consistent.
7. Memory/scale: full Rips to 20 Å measured fine at 250 Cα (1.2 GB); re-verify before running much
   larger proteins.

---

## 5. Exploration-session log (provenance, brief)

- 2026-12-08: full workflow trace of CrypToth (paper extracted via `pdftotext`; cosmdanalyzer DAIS
  R scripts + notebook + RM-equivalent analysis; exprorer_msmd role from upstream repo; licenses
  verified from local files + upstream + installed metadata) → EXPLORE-REPORT.md, LICENSES.md.
- 2026-12-08/09 (after requested 18 h pause): prelim runs of original cosmdanalyzer on the shipped
  sample in `prolif` (deterministic; oracle captured); DAIS parallel-variant scripts confirmed to
  carry the ID-score-in-filename logic; missing upstream scripts (`PDB_for-TDA.bash`,
  `Estimate-Average-Scores.R`) confirmed against GitHub → PRELIM-TEST.md.
- 2026-12-09 (later): user fetched GUDHI 3.13.0 cp312 wheel into `tmp/` (checksum verified);
  unpacked at `tmp/gudhi_pkg`; DAIS-style smoke test PASSED (≈2 s/frame, H1=201/H2=17, vertex-set
  locations OK) → PRELIM-TEST.md §5; report gates updated; oracle outputs persisted to
  `tmp/cosmd_out/`.
- Nothing was installed into any environment; no files deleted; the only repo-visible additions are
  the `.md` reports and `.gitignore` lines (`ci4c02111_paper.txt`, `__pycache__/`, `tmp/`).
- 2026-12-10 (stage close-out): sensitive-info audit performed on all stage reports (usernames,
  absolute home/cluster paths) and sanitized — paths are repo-relative or env-name-only; the
  personal launcher `run_oc.sh` is gitignored. Exploration-stage files were committed at session end
  (see `git log` for the hash). Deliberately excluded from version control: the DAIS clone (AGPL,
  reference-only), the paper pdf/txt (copyright), `tmp/` (gudhi wheel + unpacked package + shims +
  smoke test + oracle outputs), `oc_logs/`, `__pycache__`.

**Pickup instruction for the next session:** read `explore.md` → this file → EXPLORE-REPORT §5/§6 →
ask the user the §3 input checklist + §3 gates → then produce the planning documents for
modules M1–M5 under a new `adaptplans/` stage dir.
