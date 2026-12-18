"""Named constants for the adapted CrypToth pipeline (M1 scope).

Every value carries a provenance comment.  Nothing here encodes a frame
count, protein size, or residue range (DECISIONS D-12: those are always
data-derived).

References: Koseki et al. 2025 (JCIM 65:5567,
doi:10.1021/acs.jcim.4c02111) and the DAIS paper (CSBJ 21:2950,
doi:10.1016/j.csbj.2023.05.009).  Clean-room implementation; no AGPL
source text copied.

Deviations: 3.5 A admittance/patch radii (D-4, paper value) instead of the
original code's 5.0 A; Shrake-Rupley exposure approximation (64 points,
heavy atoms) instead of the original's sphere-surface exposure test;
WHAM-weighted-mean aggregation over one merged HREX stream instead of the
original max-over-independent-runs; LOWESS smoothing belongs to M2 and is
not used here.
"""

# --- Occupancy grid -------------------------------------------------------
GRID_SPACING_A = 1.0
"""Voxel edge length (A).  Original: 80^3 grid, 1 A voxels
(EXPLORE-REPORT section 2 parameter table; sample maxPMAP dx delta=1)."""

VOXEL_ADMITTANCE_RADIUS_A = 3.5
"""Max distance (A) from an exposed heavy atom for a voxel to be admissible.
PAPER value 3.5 A per DECISIONS D-4.  DEVIATION: the original
cosmdanalyzer code hardcodes 5.0 A (calcmain.py pos_threshold)."""

PATCH_RESIDUE_RADIUS_A = 3.5
"""Max distance (A) from a hotspot voxel to an exposed heavy atom for its
residue to join the patch.  PAPER value 3.5 A per DECISIONS D-4.
DEVIATION: original spot.py hardcodes 5.0 A."""

# --- Clustering / merging -------------------------------------------------
DBSCAN_EPS_A = 3.0
"""DBSCAN epsilon in Angstrom (paper / cosmdanalyzer setting.toml
[clustering.dbscan] epsilon=3.0; voxel spacing is 1 A so index-space and
Angstrom-space coincide on the sample grid)."""

DBSCAN_MIN_SAMPLES = 7
"""DBSCAN min_samples (setting.toml min_pts=7; the original's custom
implementation counts the point itself, matching sklearn min_samples)."""

MERGE_OVERLAP_FRACTION = 0.20
"""Cross-probe cluster merge threshold (setting.toml spot_marge_rate=0.2).
Two clusters merge when their shared voxel count is >=
ceil(fraction * min(size_i, size_j)); this is the order-independent
union of the original's directional merge tests (EXPLORE-REPORT 2)."""

# --- Occupancy thresholds -------------------------------------------------
OCC_THRESHOLD_SAMPLE = 4.0e-4
"""2AM9 sample occupancy threshold on the ORIGINAL normalization
(setting.toml occupancy=0.0004; paper value).  The shipped maxPMAP grids
hold per-snapshot probe-heavy-atom counts, so the raw-grid comparison value
is OCC_THRESHOLD_SAMPLE * n_probe_heavy_atoms_total; equivalently the grid
may be divided by the total probe heavy-atom count first and compared to
OCC_THRESHOLD_SAMPLE directly (EXPLORE-REPORT 4 / calcmain
to_detect_hotspot)."""

OCC_THRESHOLD_LFS = 5.080166852e-05
"""Mode-A occupancy threshold on the WHAM-weighted fraction grid.

LOCKED 2026-12-18 per the M4 user checkpoint (DECISIONS D-14 approving the
M4 Task-1 derivation, previously recorded as the D-8 backfill): refined
48-point log sweep on the lig1 grid; the author's ~20-30 raw-cluster band
does not exist on the WHAM-weighted normalization (max 10 raw clusters);
value = geometric midpoint of the widest max-count plateau
(4.617e-5...5.590e-5 -> 10 raw / 10 post-merge).  The mode-A hotspot stage
refuses to run if this is None; --occ-threshold overrides per run.
RE-SWEEP ADVISORY: if any weighting/normalization choice changes
(e.g. M5 variants affecting accumulation), re-derive before trusting
counts."""

# --- Exposure (Shrake-Rupley approximation) -------------------------------
SAS_PROBE_RADIUS_A = 1.4
"""Solvent probe radius (A) for the Shrake-Rupley SASA exposure test
(textbook value; cosmdanalyzer setting.toml solvent_radius=1.4)."""

SASA_N_POINTS = 64
"""Deterministic Fibonacci-sphere test points per atom for the
Shrake-Rupley approximation (M1-PLAN Task 3; documented approximation of
the original's sphere-surface exposure test)."""

EXPOSED_SASA_MIN_A2 = 1.0
"""An atom is solvent-exposed when its max-over-pooled-frames SASA is at
least this many A^2 (M1-PLAN Task 3)."""

EXPOSURE_N_FRAMES = 100
"""Mode-A exposure frame subset size (evenly spaced over the trajectory,
M1-PLAN Task 3).  Mode B pools all shipped sample frames."""

# --- Weights / memory / IO ------------------------------------------------
WEIGHT_SUM_TOL = 1.0e-6
"""Absolute tolerance on |sum(weights) - 1| for the WHAM loader
(DATA-INVENTORY section 4 checklist item 2)."""

MEMORY_SAFETY_FRACTION = 0.75
"""Fraction of available RAM a grid allocation may consume
(sdf_receptors.py convention)."""

DEFAULT_PBC = True
"""Apply per-residue PBC wrapping of probe copies (sdf_receptors.py
DEFAULT_PBC=True; w_sdf.py per-RESIDUE wrap convention)."""

GRID_BOX_MARGIN_A = 2.0
"""Margin (A) added around the probe/protein bounding box when a grid is
built without a trajectory box (synthetic fixtures / fallback)."""

DX_BACKGROUND = -1.0
"""Background sentinel used by the shipped maxPMAP grids; values below any
physical occupancy threshold, so it is naturally excluded.  Mode-A grids
use 0.0 for empty voxels (fraction grid)."""

# --- Probe identification -------------------------------------------------
SOLVENT_ION_RESNAMES = frozenset({
    # water
    "HOH", "WAT", "SOL", "TIP", "TIP3", "TIP3P", "TP3", "TP3M",
    # monoatomic ions / common salts
    "NA", "CL", "K", "LI", "RB", "CS", "MG", "CA", "ZN", "CU", "FE",
    "MN", "CO", "NI", "CD", "HG", "SR", "BA", "IOD", "BR", "F",
    "CL-", "NA+", "K+", "LI+", "MG2+", "CA2+", "ZN2+",
    "SOD", "CLA", "POT", "CAL", "BAR", "CES", "RUB",
})
"""Residue names excluded when identifying probe molecules among
non-protein residues (no HETATM assumption; D-12)."""

# --- Provenance / citations ----------------------------------------------
CITATION_KOSEKI = ("Koseki et al. 2025, J. Chem. Inf. Model. 65:5567, "
                   "doi:10.1021/acs.jcim.4c02111")
CITATION_DAIS = ("DAIS paper, Comput. Struct. Biotechnol. J. 21:2950, "
                 "doi:10.1016/j.csbj.2023.05.009")

DEVIATION_NOTES = (
    "3.5 A admittance/patch radii per DECISIONS D-4 (paper value; original "
    "code used 5.0 A); exposure is a Shrake-Rupley SASA approximation "
    "(64 Fibonacci points/atom, heavy atoms, max over pooled frames) of the "
    "original geometric exposure test; mode-A occupancy uses WHAM-weighted "
    "mean accumulation over the single merged HREX stream, replacing the "
    "original aggregation=max over independent runs (D-12); LOWESS replaces "
    "MARS earth() only in M2 (not used in M1)."
)

# =========================================================================
# M2 / M3 constants (pydais / pyffscore) — added by the orchestrator on
# 2026-12-17 so that parallel module executors never write this shared file.
# Values are transcribed from adaptplans/1_plan/M2-PLAN.md and M3-PLAN.md.
# =========================================================================

# --- M2: persistent homology / DAIS machinery ------------------------------
FEAT_DIMS = (1, 2)
"""Feature dimensions to keep (H1 + H2), mirroring the paper (H1 loops and
H2 voids both counted; EXPLORE-REPORT section 6 checklist).  Sensitivity
knob -- restrict to (1,) for an H1-only variant."""

RIPS_MAX_EDGE_LENGTH_A = 20.0
"""Vietoris-Rips max edge length in Angstrom (EXPLORE-REPORT section 5;
smoke-tested at 250 C-alpha: ~2 s/frame, 1.2 GB peak, PRELIM-TEST 5)."""

SIMPLEX_TREE_MAX_DIM = 3
"""SimplexTree skeleton dimension: persistence_pairs() needs births in
dims <= 2 to exist (HANDOFF M2 skeleton; validated in the gudhi smoke test)."""

OVERLAP_ACCEPT = 0.75
"""Feature matching threshold: participating-set overlap |A n B| /
max(|A|,|B|), dim-matched, greedy best (DAIS 02/03; EXPLORE-REPORT 5)."""

N_ARM_FRAMES = 500
"""Frames per DAIS arm for the pilot: uniform subsample of the merged HREX
stream (D-5 uniform mirror; original used 500 C-alpha conformations/arm).
weight-aware variant is M5."""

ID_GRID_POINTS = 100
"""Smoothing grid size over the normalized time axis (EXPLORE-REPORT 5)."""

MAD_SCALE = 0.67449
"""MAD-to-sigma scale factor in the 05/07P outlier rule."""

MAD_K_OUT = 5.0
"""Drop normalized MAD deviations beyond this many scale units (5-MAD rule)."""

LOWESS_FRAC = 0.2
"""LOWESS fraction (statsmodels) -- DOCUMENTED SUBSTITUTE for earth()/MARS
smoothing per DECISIONS D-3.  Sensitivity knob for the pilot."""

ADMIT_GATE = 0.05
"""Admission gate |y_case(1) - y_ctrl(1)| < ADMIT_GATE (EXPLORE-REPORT 5)."""

# --- M3: FF-score aggregation ----------------------------------------------
ID_RETENTION_MIN = 5.0
"""Keep change-point feature rows with |ID| >= this (paper value).
SCALE TO RE-VERIFY on the pilot per DECISIONS D-8 (our ID uses our own
smoothing, so the published scale is not guaranteed identical)."""

MULTIRUN_SD_DROP = 1.0
"""Multi-run outlier rule: drop runs whose Tot.Count deviates more than
this many SDs from the mean-of-means (CrypToth.ipynb cell 29 rule;
Estimate-Average-Scores.R is missing upstream -- reimplemented from the
notebook text; output column labelled ff_score_notebook_rule)."""
