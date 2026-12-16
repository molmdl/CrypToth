# CrypToth Workflow Trace & Pure-Python Adaptation Assessment

*Exploration session: 2026-12-08/09, `adaptplans/0_explore/`.*
*Inputs examined: this repo (CrypToth + cosmdanalyzer + FF-score_calculator + notebook + sample input,
  DAIS R clone), the provided paper (`ci4c02111.pdf`; text extracted with `pdftotext -layout` to
  `ci4c02111_paper.txt`), `sdf_receptors.py` (our preexisting WHAM-reweighted SDF-style tool), the
  exprorer_msmd GitHub README, and the live conda environments on this machine.*

**Companion files:** **`HANDOFF.md` (session handoff — the pickup entry point for the next agent
session)**, `LICENSES.md` (license inspection), `PRELIM-TEST.md` (cosmdanalyzer run test + gudhi
wheel validation §5), `ci4c02111_paper.txt` (extracted paper text for reference; gitignored per
request).

---

## 0. Executive summary (answers first)

**Q1 — Can the whole workflow be rewritten in pure Python?**
**Yes.** Every analysis step (hotspot detection, the TDA/"DAIS" structural-change analysis, ID/FF
scoring) is implementable in Python with libraries *already present* in the `py3` env plus **one new
TDA package** (GUDHI, MIT — *now on hand*: user-fetched wheel 3.13.0 in gitignored `tmp/`, imported
via PYTHONPATH, no installation; validated in PRELIM-TEST.md §5). Strictly nothing else is missing in
py3 (py3 even has statsmodels for LOWESS; prolif does not).
No R, no tleap, no cpptraj, no fpocket, no Schrödinger is required for the adapted analysis. The compute
core is: per-frame persistent homology on ~100–300 Cα points (**measured ≈ 2 s/frame** at 250 Cα,
embarrassingly
parallel across 500 frames), set-overlap feature matching, trivial time-series maths, and CSV-level score
aggregation.

**Q2 — Can we skip `exprorer_msmd`?** Your assumption is **correct for simulation, with one wrinkle**.
`exprorer_msmd` does two distinct jobs: (a) run MSMD (GROMACS) — irrelevant to you, you already have
LFS-HREX trajectories+weights; (b) compute the **PMAP probe-occupancy grids** (`maxPMAP_*_nVH.dx`) that
cosmdanalyzer consumes, plus the protein-only trajectory PDBs used for exposed-atom/patch assignment.
Job (b) is exactly what your weighted-grid tool does — so exprorer_msmd is skippable *provided we produce
equivalent artifacts* (an occupancy dx + protein trajectory frames). Details and normalization caveats in
§4.

**Q3 — Is cpptraj needed for the grid calculation?** In the original pipeline cpptraj **is** the PMAP
grid calculator (the YAML `map:` block; selector `(!@VIS)&(!@H*)`, `normalization: snapshot`,
`aggregation: max`) and also the Amber-format→PDB converter in DAIS prep (`mdcrd2pdb_for-TDA.bash`). In
the adaptation **neither use is needed**: MDAnalysis (already installed) reads your topologies/trajectories
directly, and your own tool computes weighted occupancy grids. So: no cpptraj. (If you ever need GROMACS
or AmberTools binaries, just install a suitable version in a conda env — licenses are LGPL/GPL-family, no
issue for internal use; but the analysis side does not require them.)

**Q4 — Is DAIS-in-R okay?** It *runs* (the R `TDA` package is active on CRAN: v1.9.4, 2025-02-02, GPL-3,
with Dionysus/GUDHI/PHAT backends), **but** the shipped DAIS is research-quality glue: CSV/dir-convention
data flow, ID scores passed through *PDF filenames*, two referenced-but-missing scripts
(`PDB_for-TDA.bash`, `Estimate-Average-Scores.R`), a to-be-compiled Fortran splitter, a hardcoded `center
:1-420` residue range, and an ID-score-annotating variant that exists only in the *parallel* script
variants. Verdict: **do not build on the R code**; reimplement the (small) computational core in Python
cleanly. Nothing in the algorithm requires R.

**Q5 — Adaptation to our LFS-HREX (different molecules, different sampling strategy) feasible?**
Yes — the method's stages map cleanly, with three genuine *methodological* decisions you must make
(weights in the grid ✓ your tool already does; case/control definition — **you will need water-only
reference trajectories** for the control arm; and re-tuned thresholds, see §5–§6).

**Bottom-line recommendation:** build a small, clean-room, pure-Python pipeline (three modules:
`pyhotspot`, `pydais`, `pyffscore`) on MDAnalysis+numpy+scipy+GUDHI (or ripser.py), implement from the
publications + this trace (copyright covers code, not methods — see `LICENSES.md`), run the original
repo as-is once on its own sample for a sanity cross-check, and keep strict outputs (reproducible JSON
params like our Phase-28 tools).

---

## 1. What CrypToth is (one paragraph)

MSMD with six small probes (A00 dimethyl ether, A01 benzene, A20 phenol, A37 methyl imidazole, B71
acetonitrile, E20 ethylene glycol; 0.25 M, RESP charges, GAFF2/ff14SB/TIP3P, LJ self-repulsion between
probe centers, εLJ=1e-6 kcal/mol, Rmin=20 Å; 20×40 ns runs/probe, last 20 ns analyzed; GROMACS 2021.5)
maps ligandable hotspots from probe occupancy. Hotspots are then *ranked* as candidate **cryptic sites**
by the conformational variability of the protein around them under cosolvent vs water, quantified by the
DAIS persistent-homology analysis (ID score = magnitude of matched topological feature change; FF score =
frequency of structurally-different Cα "topology points" among the residues lining the hotspot). Ranked by
FF score, the phenol probe placed the cryptic-site hotspot 1st in 7/9 validation proteins (2nd in 2AM9),
beating PocketMiner top-3 recall.

---

## 2. Component & data-flow map of the ORIGINAL pipeline

```
                     ┌──────────────────────────────────────────────────────┐
  expression         │ exprorer_msmd (external, MIT, Go+YAML+GROMACS)       │
  side               │  • MSMD: 20 runs × 40 ns per probe (6 probes)        │
                     │  • WAT runs: 5 × 5 ns per probe (seeds from MSMD@20ns)│
                     │  • protein_hotspot → PMAP via cpptraj masks          │
                     └────────────┬─────────────────────────┬───────────────┘
            (per probe)            │                         │
   maxPMAP_<prot>_<probe>_nVH.dx  │  trajectory PDBs        │ (WAT) *_woWAT_10ps.pdb
   (80×80×80 Å³, 1 Å voxel,      │  *_position_check2.pdb │  = CONTROL trajectories
    occupancy normalized by probe │  = CASE-side frames    │  (protein-only, 500 frames
    heavy atoms & #snapshots;     │  (protein+probe atoms, │   = 5 ns @ 10 ps)
    aggregation: max over runs)   │   multi-MODEL)         │
                                  ▼                        ▼
                     ┌──────────────────────────────────────────────────────┐
  hotspot side       │ cosmdanalyzer (in-repo, Python, needs rdkit+GridData)│
                     │  threshold voxels: occupancy/Nheavy ≥ 0.0004 (see §8), │
                     │   keep only voxels within 5 Å of any protein           │
                     │   solvent-exposed atom (all frames pooled)             │
                     │  DBSCAN ε=3.0 Å, min_points=7  →  per-probe clusters │
                     │  MERGE clusters across probes at ≥ 20 % voxel overlap │
                     │   → hotspot list + probe tags (spot_probe.toml)       │
                     │  PATCH = residues with any exposed atom within 5 Å   │
                     │   of a hotspot voxel (union over frames)             │
                     │  per-hotspot scores: GFE=−RTln(o/O_bulk) + size/…    │
                     │   (the composite cosmdanalyzer "score" is NOT used   │
                     │   for cryptic ranking — only the hotspot positions,  │
                     │   patches and _out.pdb APOL markers are consumed)    │
                     └────────────┬─────────────────────────────────────────┘
     per probe: <PID>_out.pdb (hotspot voxels as APOL STP pseudo-atoms,
     last frame), spots/ dir (spotsN.pdb patch atoms; manually distilled
     into plain "U-spots" Res.name/PDB.Number tables for the FF stage)
                                   │ + CONTROL/CASE protein trajectory PDBs (DAIS layout)
                                  ▼
                     ┌──────────────────────────────────────────────────────┐
  ranking side       │ DAIS (in-repo copy, R + TDA pkg; AGPL-3; via bash)    │
  ("Case vs Control")│  prep: center + strip to (≈)Cα trace per frame        │
                     │   (cpptraj in mdcrd2pdb_for-TDA.bash; separate-pdb2.exe│
                     │   splits the 500 frames; PDB_for-TDA.bash MISSING)    │
                     │  01(P) ripsDiag on Cα cloud per frame (maxdim=2,     │
                     │   maxscale=20 Å, library="Dionysus", location=TRUE) → │
                     │   per-frame persistence diagrams + feature→atom(Cα)  │
                     │   index sets (Location CSVs)                          │
                     │  02: track features across frames within a system     │
                     │   (best Jaccard-ish set-overlap > 0.75 matcher)       │
                     │  03: Case(probe)-vs-Control(WAT, run) matching        │
                     │  04: matched-pair time series of (birth, death)      │
                     │  05: polar transform r=√(b²+d²), θ=atan((d−b)/b)      │
                     │  07P: MAD outliers; y=r/r₀, z=θ−θ₀; earth() (MARS)    │
                     │   smoothing on 100-pt grid; X=y_case−y_ctrl;         │
                     │   ID Score = rowSum(X); top-20 ± ranked features with │
                     │   |y_case(1)−y_ctrl(1)|<0.05 → Pickup-Variation-Data/ │
                     │   IFF RUN PARALLEL VARIANT: PDF named                 │
                     │   {Case}-{case feat}_vs_{WT}-{ctrl feat}_{ID}.pdf     │
                     │  08(P): feature Cα sets → PDB residue numbers →       │
                     │   {Case}-Change-point.csv                             │
                     └────────────┬─────────────────────────────────────────┘
                                  ▼
                     ┌──────────────────────────────────────────────────────┐
  FF score           │ source/FF-score_calculator/PU-Change-Point.R (+      │
                     │ MISSING Estimate-Average-Scores.R wrapper)          │
                     │  keep |ID| ≥ 5 change points; per-residue mean |ID|; │
                     │  join to U-spots residue tables; per hotspot:        │
                     │   Count (#change-points touching its residues),      │
                     │   Ave.Score (mean |ID|), Cor.Score = Count×Ave/Nres; │
                     │  × 5 runs per probe → average Tot.Counts, drop runs  │
                     │   >1 SD from mean-of-means, average FF per spot      │
                     │  → rank hotspots by FF score                          │
                     └──────────────────────────────────────────────────────┘
```

Key quantitative protocol parameters (paper + code cross-checked):

| Parameter | Value | Source |
|---|---|---|
| Probe list | A00 dimethyl ether, A01 benzene, A20 phenol, A37 methyl-imidazole, B71 acetonitrile, E20 ethylene glycol | README/paper |
| MSMD sampling | 20 runs × 40 ns; analyzed window = last 20 ns (grid) and 20–25 ns (DAIS case) | paper Methods |
| DAIS case/control frames | 500 Cα conformations each = 5 ns @ 10 ps; 5 runs per probe | paper |
| Occupancy grid | 80×80×80 Å³, 1 Å voxels, PMAP normalized per heavy atom | sample dx + YAML |
| Occupancy threshold | 0.0004 (setting.toml; DBSCAN "min_samples" 7, ε 3.0 Å; hotspots≈6–21 depending on protein — paper says threshold + ε + min_samples varied over 0.001–0.0005 / 3–4 Å / 7–10) | paper + setting.toml |
| Voxel admissibility | within 5 Å of solvent-exposed protein atom (pooled over frames) | calcmain.py (`5.0`) |
| Patch (spot residues) | residue has an exposed atom within 5.0 Å of a hotspot voxel (union across frames) — **note: paper text says 3.5 Å for score-attribution residues; code hardcodes 5.0 Å. Discrepancy to re-decide at adaptation; either choice must be documented as ours** | spot.py:307 vs paper |
| Cross-probe merge | ≥ 20 % voxel overlap → same hotspot | spot_marge_rate=0.2 |
| PH parameters | Vietoris–Rips, maxdim 2, maxscale 20 Å, per-frame, **with representative-cycle locations** | 01-CA_location.R |
| Feature matching | atom-index-set overlap ratio > 0.75 (dim-wise, best match) | 02/03 R |
| ID score | Σ gridSize(=100) of (smoothed normalized-r Case − Control); sign indicates which is more mobile; absolute value used | 07P + paper Eq(1) |
| FF score | count of residues around the hotspot whose Cα belong to DAIS-flagged structurally-different topology; averaged ID-score variant; runs deviating >1 SD excluded | paper Eq(2) + notebook |

---

## 3. Code quality / engineering observations (what a rewrite should fix)

1. **Results encoded in filenames** — DAIS passes numeric ID scores from step 07 to PU-Change-Point via
   PDF filenames (parsed by splitting on `"WT-"` and `"_"`). Serial-vs-parallel script variants differ
   here (ID-in-name exists **only** in `R-script_parallel computing/07P` and is parsed by `08P`/the FF
   script). Fragile and worth replacing by a single JSON/CSV handoff in any rewrite.
2. **Missing artifacts in the public release** — `PDB_for-TDA.bash` (GROMACS-trajectory → DAIS layout)
   and `Estimate-Average-Scores.R` (final 5-run FF averaging) are referenced by README/notebook but
   absent (checked against the GitHub repos too). The averaging logic IS described precisely in the
   notebook and is trivially reimplementable. `separate-pdb2.exe` is provided as Fortran source
   (`separate-PDB.f`; a system `gfortran` is available on this cluster if ever needed —
   MDAnalysis replaces it anyway).
3. **Glue code smells** — `mdcrd2pdb_for-TDA.bash` hardcodes `center :1-420`; 02/03 recompute the
   same overlap overlaps repeatedly (O(F²) matmuls over features); file discovery via
   `list.files(...)+grep` everywhere; `Pickup_Atoms.csv` auto-creates with ALL atoms if missing
   (silently wrong if the prep PDB isn't the Cα trace); `01-CA_location.R` has a bug-suspect grep
   overwrite at lines 13–14 (`sep.id <- grep("Separate_", f.list); sep.id <- grep("CA-data", f.list)` —
   the second assignment discards the first); in 05, the `d<-b` `atan` is singular at b=0.
4. **Serial 07 vs parallel 07P differ** in output naming (see 1) — must use the *parallel* versions when
   reconstructing the CrypToth behavior from the shipped DAIS.
5. cosmdanalyzer's own composite "score" (all_info.txt) plays **no role** in the published cryptic-site
   ranking — only hotspot locations (APOL markers), patch residues (spots PDBs → U-spots) enter DAIS/FF.
   A rewrite can therefore skip the entire score zoo (size/protrusion/convexity/compactness/charge/
   hydrophobicity/RMSF/GFE) unless we want them as extra descriptors — **massive simplification**.
6. cosmdanalyzer has **one hard external dependency** beyond GridData/tomli: **rdkit** (used to wrap the
   protein PDB as a `Chem.Mol` and for vdW radii/atomic masses + writing a PyMOL `.pml`). All its uses are
   trivially replaceable by an MDAnalysis `Universe` (py3 env has MDA 2.7.0) or a small element table.
   Prelim-run details in `PRELIM-TEST.md`.

---

## 4. Replacing exprorer_msmd: what cosmdanalyzer really consumes

From the code (`src/main/input.py`), per probe/system it needs exactly:

1. **`maxPMAP_<name>_<probe>_nVH.dx`** — OpenDX 80³ grid, 1 Å, values = probe heavy-atom
   occupancy "per (heavy-atom-normalized) snapshot" (the YAML `map:` block: type `pmap`, selector
   `(!@VIS)&(!@H*)`, `normalization: snapshot`, `aggregation: max` — i.e., max over the independent
   runs of the per-voxel occupancy; `protein_hotspot` runs cpptraj under the hood);
2. **`*_position_check2.pdb`** files — protein(+probe) multi-MODEL trajectories (the "CAsE frames"; used
   for exposed-atom determination per frame, patch assignment, last-frame output scaffold; cosmdanalyzer
   detects the probe resname from the first non-protein residue in frame 1 and cross-checks heavy-atom
   counts against the probes) — see `input.py::_first_frame_probe_counter`; XTC/DCD etc. would suffice as
   sources in a rewrite.

The published sample also ships `PMAP`, `GFE_PMAP`, `InvGFE_PMAP` files, but the input parser picks up
the first `.*PMAP.*_nVH.dx` per system (in practice the `maxPMAP_*` at the output root) — the GFE grids
are leftovers from exprorer's standalone usage, not consumed by CrypToth.

→ **Adaptation:** our `sdf_receptors.py` already computes WHAM-weighted ligand occupancy/density grids on
the same 0.1 nm (= 1 Å) spacing with OpenDX output and −kT·ln ρ free-energy grids. To emulate `maxPMAP`:
compute a **per-ligand-type heavy-atom occupancy grid** (fraction of (frame, copy) instances whose heavy
atoms occupy each voxel — optionally WHAM-weighted; note the original is unweighted over snapshots), with
`aggregation: max` replaced by anything we define (with HREX, per-replica grids reweighted is the more
natural choice; "max over runs" doesn't map cleanly to one HREX trajectory — document as our design
choice). The 0.0004 threshold is then re-derived on our normalized scale (target ≈ 20–30 raw clusters, as
the authors did) — do **not** carry it over blindly since the normalization differs.

---

## 5. The DAIS core, precisely (what a Python rewrite must reproduce/decide)

Data model per "system" (one case trajectory OR one control trajectory):
- frames 1..500 → per frame: Vietoris–Rips persistence on the Cα point cloud (maxdim=2, maxscale 20 Å),
  each dim-1/dim-2 feature carrying the set of participating point indices (representative-cycle location).
- Feature anchoring: frame-1 features are tracked forward greedily: each feature k of frame 1 is matched
  to the frame-t feature whose participating-atom-set overlap ratio (|A∩B|/max(|A|,|B|)) is maximal,
  accepted if > 0.75 (dim-matched). Unmatched → time series stops (NA).
- Case↔Control pairing: same greedy matcher between the case anchor set and the control anchor set
  (dim-matched, overlap > 0.75). Unmatched case features = novel topological features (kept, NA control).
- Time series per matched pair: (b_t, d_t) matched at each t → polar r_t=√(b²+d²), θ_t.
- Normalization+smoothing: outliers by MAD (×0.67449, 5-MAD); y = r_t/r_1; z = θ_t − θ_1 (note both start
  at exactly 1/0 — the later `|y_case(1)−y_ctrl(1)|<0.05` admission gate then selects pairs whose
  normalized r starts equal); smoothing of y, z vs step 1..500 on a 100-point grid — in R via **earth()
  (MARS)**. → **Decision needed:** the Python MARS landscape is weak (py-earth archived). Candidate
  substitutes: statsmodels LOWESS, scipy UnivariateSpline, Savitzky–Golay. All differ slightly from MARS
  piecewise-linear fits; ID scores will not be bit-identical either way (also because of PH backend
  differences). This is the single most sensitive fidelity knob besides the PH backend itself.
- ID score = Σ over the 100 grid points of (y_case − y_ctrl) (signed). Top-20 by +Σ, top-20 by −Σ,
  admission gate |y_case(1) − y_ctrl(1)| < 0.05 → "variation features".
- Residue attribution: each feature's participating Cα set → PDB residue numbers (via the Pickup_Atoms
  row-index ↔ `resno` map of frame 1).
- FF stage: keep |ID| ≥ 5; per feature row expand to residues; per residue mean |ID| across its features;
  per hotspot (U-spots residue list): Count = Σ residues×(n times the residue appears in the |ID|≥5
  feature rows), Ave.Score = mean |ID| over counted residues, Cor.Score = Count × Ave / N_residues.
  Per probe: 5 runs → mean Tot.Count per run ± sd → drop runs >1 sd from mean of means → final FF score =
  average of the retained runs' (FF) score. (Exact retained-score formula is the one piece defined only
  in the missing `Estimate-Average-Scores.R`; the notebook describes the outlier logic precisely.)

**PH backend choice (Python):**
- **GUDHI** (MIT): `RipsComplex(max_edge_length=20)` → `SimplexTree.persistence(min_persistence=0…,
  homology_coeff_field)` and — crucial for DAIS-style "locations" — `st.persistence_pairs()` returns, per
  persistence pair, the **vertices of the birth and death simplices** — a well-defined participating-atom
  set. Dionysus's representative-cycle location is not identical (it is a cycle, usually smaller than
  birth∪death vertices) but serves the same role in the matching. Not bit-compatible with R TDA; the
  matching is robust to small set differences in practice (threshold 0.75 is generous) — still, results
  will differ slightly from a literal DAIS run. Document as an implementation-level deviation, or…
- **ripser.py** (MIT): much faster, but provides representative *cochains* (H1 only) — usable for H1, not
  H2 locations. Fine if we restrict feature matching to H1 (paper counts both H1 & H2 features;
  restricting to H1 is a science decision to weigh: the H2 "void" features are physically meaningful for
  pockets).
- Performance (**measured**, gudhi 3.13.0 wheel in py3, see PRELIM-TEST.md §5): full Rips to 20 Å on
  250 Cα = 3.6 M simplices, persistence in ≈ 2 s/frame, 1.2 GB peak RAM → 500 frames ≈ 20 core-min
  per system, frame-level multiprocessing is trivial (and the R/Dionysus original was slower than
  this). For proteins well beyond ~400 residues, re-check memory / consider per-protein
  `max_edge_length` tuning or sparse-Rips variants.

**What is NOT needed** from DAIS for CrypToth: scripts 09P (H-bonding), 10 (DSSP), 11 (interaction
matrix) — outputs unused by the FF ranking (they belong to the original mutation-analysis DAIS).
AUTO-DAIS.bash nonetheless runs 09, so skip in the rewrite (or keep as optional diagnostics).

---

## 6. Adapting to our sampling (LFS-HREX, custom molecules, WHAM weights)

Mapping of roles:

| CrypToth role | Original | Ours |
|---|---|---|
| Probes (diverse chemotypes) | 6 fixed solvents @ 0.25 M | our co-solvent/fragment set from LFS-HREX (any N molecules; each molecule = one "probe") |
| Case trajectories (cosolvent) | MSMD 20–25 ns windows, 5 runs per probe | LFS-HREX (or per-molecule) trajectories in the mixed/co-solvent bath; reweighted frames |
| Control trajectories (water!) | 5×5 ns water runs per probe started from MSMD@20 ns structures | **water-only reference trajectories — required**; can be started from equivalent seed structures (e.g., window representatives) for the same protein form |
| Occupancy grid | cpptraj PMAP (unweighted) + heavy-atom norm + max-over-runs | `sdf_receptors.py`-style grid code: WHAM-weighted heavy-atom occupancy per ligand type, chosen aggregation |
| Hotspots | occupancy threshold + DBSCAN + cross-probe merge (20 %) + 5 Å exposed-atom admittance | same algorithm; thresholds re-derived on our normalization; multi-molecule merge generalizes as-is |
| Case/control topological comparison | DAIS on ~500 Cα frames | same; number of frames = our (weighted) sampled subset — weights can enter here sensibly (see below) |
| Ranking | FF score (frequency) > ID score (magnitude); phenol best | unchanged; will need revalidation of which of our molecules carries the "aromatic+polarizable" role phenol played (paper §S4: dispersive π + polarizability drives success) |

**Where WHAM weights can enter** (currently *not* in the original method — it is unweighted):
1. occupancy grids (your tool already does this) — clear win;
2. frame selection/subsampling for DAIS (weight-aware stratified subsampling to ≤500 frames per arm);
3. frame-level statistics within the ID/FF aggregation (e.g., weighting the "frequency" counting by
   frame weights). Options 1–3 progressively deviate from the published method; recommend: pilot study
   = plain method (uniform) to inherit its validation, then a weighted variant as a labeled extension.
   This is a deliberate, documentable improvement enabled by our sampling — but it changes FF's
   "frequency" semantics, so treat it as a methodological contribution, not a port.

**Required inputs from our side** (checklist before building):
- [ ] protein-only, washed trajectories of the **water control** ensemble (same protein construct!)
- [ ] the mixed/co-solvent trajectory, ligand-type-labeled, with per-copy assignments + weights
- [ ] topology with consistent residue numbering (PDB `resno` = the numbering we want in U-spots)
- [ ] decided patch-distance (5.0 Å as in code, or 3.5 Å as in paper text) — needs one consistent pick
- [ ] decided |ID| ≥ 5.0 retention (paper) — verify scale on pilot, since our ID sums use our smoothing
- [ ] decided H1-only vs H1+H2 features (GUDHI gives both)

---

## 7. Feasibility verdict per rewrite component (pure Python, env at hand)

| Component | In py3 env already | New deps | Effort estimate (OpenCode-scale) | Verdict |
|---|---|---|---|---|
| Occupancy grids (WHAM) | MDAnalysis, numpy, scipy ✔ | none | **already exists** (`sdf_receptors.py`; needs PMAP-style normalization wrapper) | trivial |
| Hotspot detection (voxel filter + DBSCAN + merge + patches + APOL PDB) | sklearn ✅ (or scipy cKDTree), MDAnalysis ✔ | none | 1 focused phase (parse dx gridData or reuse our native dx reader; DBSCAN `sklearn.cluster` or copy the repo's hand-rolled one — copying is fine as we choose AGPL or clean-room; clean preferred) | small |
| Trajectory → Cα frames prep | MDAnalysis ✔ (align like our Phase-28 tools; replaces cpptraj + Fortran splitter) | none | tiny (stream frames directly — no per-frame PDB files needed) | trivial |
| ripsDiag-with-locations step | GUDHI wheel **on hand** (user-fetched 3.13.0 cp312 → `tmp/gudhi_pkg`, PYTHONPATH-import; validated in PRELIM-TEST.md §5) | none new at runtime (numpy already present) | mechanical loop; parallel map over frames | small — dependency already validated without installing |
| Feature tracking + matching | numpy ✔ | none | plain matrix/vectorization; the R logic is ~100 lines and clear | small |
| Polar/normalize/MAD/smoothing/ID | numpy; statsmodels ✓ (LOWESS) / scipy ✓ (spline) | none (MARS-swap decision) | small; smoothing choice is the fidelity knob | small |
| Change-point → residues; U-spots join; FF aggregation; 5-run averaging | pandas ✔ | none | plain pandas reimplementation of PU-Change-Point.R + notebook rule (NOT a code translation — clean-room from the described method) | small |
| Plots (r-course time series, persistence diagrams) | matplotlib ✔ | none | optional (our IDs are data, not filenames!) | optional |
| **Only genuinely new software** | — | **none at runtime anymore** — gudhi 3.13.0 wheel on hand (user-fetched, `tmp/gudhi_pkg`, PYTHONPATH-import, smoke-tested; formal env inclusion optional/deferred) | | |

Runtime sanity (updated with measured numbers, PRELIM-TEST.md §5): hotspots stage ≈ 12–15 min for a
2-probe × 42-frame reference sample (the original cosmdanalyzer; the rewrite will be faster via
cKDTree); PH step **measured ≈ 2 s/frame** (250 Cα, gudhi) → 500 frames ≈ 20 core-min ÷ nproc;
matching/aggregation ≈ seconds. Overall per protein per (case, control): ~1 core-hour, parallelizable.
This is **no loss** versus the original (R TDA/Dionysus is slower).

---

## 8. Discrepancies & open questions log (verified against sources during this trace)

1. **Occupancy threshold**: paper Methods says "exceeding 0.0004"; the 1JWP discussion says lowering to
   0.0002 revealed hotspots near TEM clash residues (but then failing the ≥50 %-within-3.5 Å criterion);
   repo `setting.toml` = 0.0004. → keep 0.0004 semantics, re-derive for our normalization.
2. **Patch radius**: code 5.0 Å (spot.py:307, calcmain voxel admittance 5.0 Å) vs paper "residues located
   within 3.5 Å of a hotspot" (score attribution) — also the cryptic-site *definition* uses 3.5 Å/4.5 Å
   voxel criteria. Different roles; adapt with explicit constants and document ours.
3. **"ID Score"**: paper's Eq (1) — Σ(r_target − r_reference) — matches 07P's `apply(X,1,sum)` where X
   is the 100-pt smoothed normalized-r difference. Note X is *normalized-to-first-frame* r differences,
   so ID is dimensionless (a relative-change integral), **not** an energy.
4. **FF score**: paper Eq (2) is the count; PU-Change-Point computes Count/Ave/Cor — and the notebook's
   final averaging (missing script) treats "Tot.Count" as the run statistic outlier-filtered across the
   5 runs. The exact final formula (Ave of Cor.Score? of Tot.Count? weighted?) is **not fully pinned
   down** by the two descriptions; we will implement per the notebook text and mark it explicit; if exact
   parity matters, a question to the authors (or AIST support per the LICENSE contacts) resolves it.
5. **DAIS 01 line 13–14**: `sep.id <- grep("Separate_", f.list); sep.id <- grep("CA-data", f.list)` —
   first grep's result is overwritten (dead line); the effective filter is "CA-data" only. Quote in our
   reimplementation, don't blindly "port bugs".
6. **Form/efficiency of the original**: cosmdanalyzer's exposed-atom surface calculation is O(N²)-ish
   pure Python with vp-trees and is the slow part of a 21-frame sample (see PRELIM-TEST.md) — a rewrite
   using scipy cKDTree KD-trees should use the era-correct 10–100× shortcut; original pipeline's slowness
   NOT worth preserving.
7. **The typo'd file** `DAIS/LISENCE` and README's "DASI"/"DAIS" spellings — cosmetic; the AGPL text is
   normal.
8. **mda-xdrlib not needed** for xtc reading (MDAnalysis reads xtc natively); only for legacy Amber
   mdcrd if ever.

---

## 9. Proposed next steps (for /gsd-style planning)

1. **Decisions to lock** (user gate): PH backend (**GUDHI locked in practice** — wheel 3.13.0 fetched by
   the user into gitignored `tmp/`, unpacked at `tmp/gudhi_pkg`, PYTHONPATH-import, smoke-tested in py3;
   ripser H1-only no longer necessary); smoothing
   substitute (LOWESS via statsmodels vs scipy spline vs SG); patch radius (5.0 vs 3.5 Å); weighted vs
   uniform pilot (recommend uniform pilot first); clean-room vs AGPL-derivative licensing (recommend
   clean-room). `gudhi` needs **no env change for now** — only a later, optional formalization
   (`environment.yml` entry + conda-forge/pip install) when tooling moves from exploration to a pinned,
   reproducible setup.
2. **Pilot to build** (small scope): one protein, one "probe" (phenol-analogue) + water control:
   grid → hotspots → pydais(run=1) → FF spot scores → spot ranking sanity vs eye-balling APOL PDBs in
   PyMOL. Cross-check option: run original cosmdanalyzer (+ sample inputs) with the `prolif` env rdkit as
   reference (PRELIM-TEST.md demonstrates feasibility of running it unmodified).
3. Then expand to the full probe set + multi-run FF averaging.

*This report documents the method and its parameters explicitly enough to support a clean-room
implementation (together with the cited papers). No code from CrypToth/DAIS/cosmdanalyzer should be
copied into the new tool under the clean-room policy decided above.*
