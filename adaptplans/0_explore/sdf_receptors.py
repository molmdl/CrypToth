#!/usr/bin/env python3
"""
WHAM-reweighted spatial-distribution-function (SDF-style) ligand-density
analysis for receptor extraction and binding-site residue contributions.
Clusters HIGH-DENSITY SPATIAL REGIONS of ligand positions (WHAM-reweighted
for LFS-HREX, uniform for cMD) — explicitly DIFFERENT from fp.py, which
clusters on contact fingerprints. Generic CLI (w_sdf.py-style); NO
system-specific hardcoding.

This is the Phase 28 analysis tool, created in plan 28-01 (skeleton). Per the
POST-RESEARCH PLANNING DIRECTIVE (28-DESCRIPTION.md, 2026-10-13) the tool is
SELF-CONTAINED repo-native code: no import/exec/subprocess of the phase-dir
`w_sdf.py`. Parts of the user's reference script `w_sdf.py` are ADAPTED here
with provenance comments citing the source lines (copying/adapting parts of
w_sdf.py INTO code/ is explicitly allowed); `w_sdf.py` itself stays byte
untouched in the phase directory. Repo `code/` conventions (fp.py defaults
block, fp.py logging, fp.py MEMORY_SAFETY machinery patterns) are reused.

Plan 28-01 built the skeleton: defaults block, full pinned CLI, tolerant +
normalized weights loader, receptor/ligand selection parsing, startup memory
guard, logging, output-dir handling, params/provenance JSON writer scaffold.
Plan 28-02 added pass 1 (the WHAM-reweighted density substrate): average-box
pre-scan, grid + memory guard, frame-0 alignment reference, weighted bincount
histogram loop, density normalization + SINGLE Gaussian smoothing (of the
density only), F = -kT ln density (kJ/mol, min shifted to exactly 0), DX
writers, per-(frame,copy) heavy-atom COM storage and the pass-2 placeholder.
Plan 28-03 adds the between-passes SCIENCE CORE as pure importable functions
(unit-tested in test/test_sdf_receptors_internal.py): segment_density
(bulk-relative threshold + 26-connectivity labeling + per-cluster stats +
diagnostics), bin_positions_to_voxel (the SHARED fractional-binning helper),
assign_instances (COM -> voxel -> cluster), compute_occupancies
(fp.py-consistent instance-based 0-1 fractions) and select_medoid
(deterministic, PBC-safe) — wired into main() between the passes. Plan 28-04
COMPLETES the tool: pass-2 streaming contacts (second read of the SAME
subset with the SAME transform; capped_distance contacts for ASSIGNED
(frame, copy) instances only, INDICATOR-weighted per-residue contributions),
ligand_clusters.csv (pinned 18-column cluster-statistics datafile),
per-cluster cluster{C}_residues.csv (full-precision per-residue weighted
contact fractions), receptor_cluster{C}.pdb (full receptor + medoid copy at
the medoid frame; B-factor column = per-residue weighted contact fraction,
occupancy column = cluster occupancy; REMARK 265 stats block), HETATM
centroid marker PDBs (cluster{C}_centroid.pdb + cluster_centroids.pdb) and
the finalized params JSON (written LAST, after all outputs). Wrapper
integration (plan 28-05) depends on the EXACT CLI flag names defined
here — they are contract.

Plan 28-08 applies the user gate decisions (plan 28-07, 2026-10-14):
item (a) keep-defaults — values UNCHANGED, now with an adjacent gate
comment; item (b) the combined visualization PDB — --combined_receptor
writes receptor_all_clusters.pdb: full receptor at the DOMINANT cluster's
medoid frame + the dominant cluster's medoid ligand copy + one HETATM CLU
centroid marker per retained cluster (resid 90+c, occupancy column =
occ_c, identical convention to cluster_centroids.pdb); receptor B-factors
= sum_c occ_c*frac_c(r)/sum_c occ_c (bound-normalized cross-cluster
weighted mean), occupancies = sum_c occ_c (total bound fraction), ligand
copy B-factors 0.0; item (c) the NEW within-site conformational ensemble
extraction — --n_reps K: per retained cluster, weighted k-means
(k-means++, n_init=10, random_state=42, sample_weight = per-unique-frame
assigned copy weight sums; 26.1.4 pocketrmsd_kmeans_lanes.py conventions)
on the CA coordinates of the cluster's own top-10 weighted-contact
residues in the frame-0-aligned frame; real-frame representatives
(min distance to the subcluster center, tie-break higher frame weight,
then lower frame id) written as receptor_cluster{C}_rep{J}.pdb + indexed
in receptor_cluster{C}_reps.csv (fp.py-consistent 0-1 subcluster weighted
occupancies).

Output discipline: NOTHING in this tool ever deletes files. All outputs go
under the required -o/--output_dir (created with mkdir -p; re-runs overwrite
in place; the log file is always resolved under the output directory so
nothing is ever written to the CWD).

Environment: MDAnalysis 2.7.0 + numpy 1.26.4 + scipy 1.14.1 (conda py3 env).
ZERO new packages.
"""

import argparse
import datetime
import json
import logging
import os
import sys
import time

import numpy as np
import MDAnalysis as mda
from MDAnalysis.analysis import align
from MDAnalysis.lib.distances import capped_distance  # PBC-aware contacts (plan 28-04; fp.py:2834-2835 pattern)
from scipy.ndimage import gaussian_filter  # single density smoothing (plan 28-02)
from scipy import ndimage  # segmentation core: label/sum_labels/center_of_mass/
                            # minimum/find_objects (plan 28-03; scipy 1.14.1)
from sklearn.cluster import KMeans  # weighted within-site k-means (plan 28-08,
                                     # gate 28-07 item c; sklearn 1.5.2 pinned in
                                     # the env, 28-RESEARCH.md; NOT a new package)

# ============================================================================
# CONFIGURATION DEFAULTS
# ============================================================================
# fp.py:57-133 precedent: all defaults live as named constants at the top for
# easy management and bash wrapper integration. Phase-28 constants below are
# contract values; do not rename (wrapper/config plans depend on the names).
TOOL_NAME = 'sdf_receptors'
TOOL_VERSION = '0.2.1'
TOOL_VERSION_STRING = 'sdf_receptors v0.2.1 (Phase 28)'  # startup banner string
# v0.2.1 (28-09): bugfix — ensemble rep dereference through frame_ids at the
# main() call site (rep_local is a POSITION within the cluster's frame_ids
# array, not a subset-frame id; using it directly made scattered-frame
# clusters fail with 'no ligand copies assigned at the rep frame'). lig4
# (v0.2.0) is unaffected: its dominant cluster covers every subset frame.
DEFAULT_LOG_FILE_NAME = 'sdf_receptors.log'

# Grid / density defaults (w_sdf.py:19-27 adapted)
DEFAULT_GRID_SPACING_NM = 0.1        # w_sdf.py:20
DEFAULT_GAUSSIAN_SIGMA_NM = 0.05     # 28-RESEARCH.md Q1 default; 0 disables smoothing (w_sdf.py:22 default was 0.0)
DEFAULT_TEMPERATURE = 300.0          # Kelvin (w_sdf.py:21)

# Threshold defaults confirmed by user gate (plan 28-07, 2026-10-14): fkbt=2.0, sigma=0.05 nm, bulk mode
# Density -> cluster segmentation defaults (Phase 28; 28-RESEARCH.md Q1/Pitfall 1)
DEFAULT_THRESHOLD_MODE = 'bulk'      # choices: {bulk, fixed}; bulk-relative is the validated default
DEFAULT_FKBT = 2.0                   # threshold depth N in kBT (synthetic-grid validated, 28-RESEARCH.md Example 1)
DEFAULT_MIN_OCC = 0.001              # fp.py:81 DEFAULT_MIN_OCC value (cross-tool consistency)
DEFAULT_MIN_VOXELS = 10              # 28-RESEARCH.md Pitfall 9 (>= 0.01 nm^3 at 0.1 nm spacing)
DEFAULT_CUTOFF = 4.5                 # receptor-ligand contact cutoff, Angstrom (fp.py:69 default; user answer 7)
DEFAULT_REP_SELECTION = 'medoid'     # choices: {medoid, max_weight}; real-frame medoid precedent (26.1.4)
DEFAULT_MAX_CLUSTERS = None         # no cap

# Within-site conformational ensemble defaults (plan 28-08; gate item (c)):
# k=10 per the 26.1.4 ensemble-docking precedent; CLI-adjustable via --n_reps.
DEFAULT_N_REPS = 10

# Alignment / PBC / outputs defaults (w_sdf.py:23-24, :51 adapted)
DEFAULT_ALIGN_SELECT = 'backbone'   # w_sdf.py:24 (per-frame mass-weighted alignto selection in pass 1)
DEFAULT_PBC = True                  # w_sdf.py:23 (pass 1 uses per-RESIDUE wrap; 28-RESEARCH.md Pitfall 2)
DEFAULT_CALC_GRID_FREE_ENERGY = True  # user answer 10: ON (free_energy.dx = -kT ln rho, normalized comparison scale)
DEFAULT_AVG_PDB = False             # w_sdf.py:51 (--avg_pdb averaged receptor PDB)

# Selection defaults (CLI -r/-l are required; constants kept for wrapper symmetry, fp.py:63-66 precedent)
DEFAULT_RECEPTOR_RANGE = None       # e.g. '1-121'
DEFAULT_NUM_LIGANDS = None          # e.g. 20

# Memory guard (fp.py:129 precedent, ANA-15 pattern; 28-RESEARCH.md Pitfall 8)
MEMORY_SAFETY_FRACTION = 0.75

# Physical constant
R_GAS = 8.314462618e-3  # Gas constant in kJ/mol/K (w_sdf.py:26)


# ============================================================================
# LOGGING
# ============================================================================
def resolve_log_path(log_file_arg, output_dir):
    """Resolve the log file path strictly under ``output_dir``.

    NEVER log to or write into the CWD: the log file is always stored inside
    the required -o/--output_dir (fixes the w_sdf.py CWD-only ``analysis.log``
    quirk — 28-RESEARCH.md Pitfall 11). A user-supplied --log_file value
    contributes its basename only, so all outputs stay confined to
    ``output_dir`` even on explicit override.
    """
    name = os.path.basename(log_file_arg) if log_file_arg else DEFAULT_LOG_FILE_NAME
    return os.path.join(output_dir, name)


def setup_logging(log_path, quiet=False):
    """Set up logging to file (INFO) and console (fp.py:173-190 style).

    fp.py:173 setup_logging / fp.py:323 (--log-file) precedent; w_sdf.py:29-35
    wrote ``analysis.log`` into the CWD — fixed here by resolving the file
    handler path under the output directory.

    The log file appends across runs (never truncated, never deleted).
    Console shows WARNING messages unless ``quiet`` (ERROR only).
    """
    formatter = logging.Formatter('%(asctime)s - %(levelname)s - %(message)s')
    file_handler = logging.FileHandler(str(log_path))
    file_handler.setLevel(logging.INFO)
    file_handler.setFormatter(formatter)
    console_handler = logging.StreamHandler(sys.stdout)
    if quiet:
        console_handler.setLevel(logging.ERROR)
    else:
        console_handler.setLevel(logging.WARNING)
    console_handler.setFormatter(formatter)
    logger = logging.getLogger()
    logger.setLevel(logging.DEBUG)
    logger.addHandler(file_handler)
    logger.addHandler(console_handler)
    return logger


# ============================================================================
# COMMAND-LINE INTERFACE
# ============================================================================
def parse_args(argv=None):
    """Parse command-line arguments (pinned contract surface for plans 02-05).

    Adapted from w_sdf.py:38-57 (parse_arguments) with:
    - PMF flags dropped: --calc_pmf_free_energy / --pocket_resids /
      --pmf_bin_size (PMF is user-locked OFF; Phase 10.2.5 territory —
      28-DESCRIPTION.md user answer 10) and matplotlib dropped entirely.
    - -o/--output_dir REQUIRED (fixes w_sdf.py CWD-only output quirk #11).
    - Phase-28 segmentation flags added: --threshold_mode / --fkbt /
      --min_occ / --min_voxels / --cutoff / --rep_selection / --max_clusters.
    - Wrapper-friendly --start/--stop/--stride frame subsetting, --log_file
      and --quiet (fp.py:323-326 precedent).
    """
    parser = argparse.ArgumentParser(
        description=('WHAM-reweighted SDF-style ligand-density analysis for '
                     'receptor extraction: clusters high-density spatial '
                     'regions of ligand positions (WHAM-reweighted for '
                     'LFS-HREX, uniform for cMD).'))
    parser.add_argument('-t', '--topology', required=True,
                        help='Topology file (e.g., v1.pdb).')
    parser.add_argument('-x', '--trajectory', required=True,
                        help='Trajectory file (e.g., v1.xtc).')
    parser.add_argument('-w', '--weights', default=None,
                        help=('Optional per-frame weights file: plain '
                              'one-float-per-line OR xvg with #/@ header '
                              'lines. Absent = uniform weights (cMD '
                              'semantics).'))
    parser.add_argument('-r', '--receptor_range', required=True,
                        help=(f'Receptor residue range, e.g. "1-121" '
                              f'(default constant: {DEFAULT_RECEPTOR_RANGE}).'))
    parser.add_argument('-l', '--num_ligands', type=int, required=True,
                        help=(f'Number of identical ligand copies, assumed '
                              f'contiguous at receptor_end+1..+n, one resid '
                              f'per copy (default constant: '
                              f'{DEFAULT_NUM_LIGANDS}).'))
    parser.add_argument('-o', '--output_dir', required=True,
                        help=('REQUIRED output directory: ALL outputs go '
                              'here (mkdir -p, overwrite in place; nothing '
                              'is ever deleted).'))
    parser.add_argument('-s', '--grid_spacing', type=float,
                        default=DEFAULT_GRID_SPACING_NM,
                        help=('Grid spacing in nm (default: '
                              f'{DEFAULT_GRID_SPACING_NM}).'))
    parser.add_argument('-g', '--gaussian_sigma', type=float,
                        default=DEFAULT_GAUSSIAN_SIGMA_NM,
                        help=('Gaussian smoothing sigma in nm; 0 disables '
                              'smoothing (default: '
                              f'{DEFAULT_GAUSSIAN_SIGMA_NM}).'))
    parser.add_argument('-T', '--temperature', type=float,
                        default=DEFAULT_TEMPERATURE,
                        help=f'Temperature in K (default: {DEFAULT_TEMPERATURE}).')
    parser.add_argument('--cutoff', type=float, default=DEFAULT_CUTOFF,
                        help=('Receptor-ligand contact cutoff in Angstrom '
                              f'(default: {DEFAULT_CUTOFF}; fp.py default, '
                              'user answer 7).'))
    parser.add_argument('--threshold_mode', choices=['bulk', 'fixed'],
                        default=DEFAULT_THRESHOLD_MODE,
                        help=("High-density threshold mode: 'bulk' = "
                              "F <= F_bulk - N*kBT (bulk-relative, "
                              "recommended; 28-RESEARCH.md Pitfall 1), "
                              "'fixed' = F <= F_min + N*kBT (expert use) "
                              f"(default: {DEFAULT_THRESHOLD_MODE})."))
    parser.add_argument('--fkbt', type=float, default=DEFAULT_FKBT,
                        help=('Threshold depth N in kBT units (default: '
                              f'{DEFAULT_FKBT}).'))
    parser.add_argument('--min_occ', type=float, default=DEFAULT_MIN_OCC,
                        help=('Minimum weighted occupancy to retain a '
                              'cluster (default: '
                              f'{DEFAULT_MIN_OCC}; fp.py:81 value).'))
    parser.add_argument('--min_voxels', type=int, default=DEFAULT_MIN_VOXELS,
                        help=('Minimum voxel count to retain a cluster '
                              f'(default: {DEFAULT_MIN_VOXELS}).'))
    parser.add_argument('--rep_selection',
                        choices=['medoid', 'max_weight'],
                        default=DEFAULT_REP_SELECTION,
                        help=("Per-cluster representative real frame: "
                              "'medoid' (closest instance to the density "
                              "centroid) or 'max_weight' (fp.py best "
                              "instance convention) (default: "
                              f"{DEFAULT_REP_SELECTION})."))
    parser.add_argument('--max_clusters', type=int, default=DEFAULT_MAX_CLUSTERS,
                        help=('Cap on retained clusters, most-occupant '
                              'first (default: None = no cap).'))
    parser.add_argument('--n_reps', type=int, default=DEFAULT_N_REPS,
                        help=('Per-cluster within-site conformational '
                              'ensemble reps: weighted k-means subclusters '
                              'within each retained cluster on the CA '
                              'coordinates of its own top-contact residues '
                              '(receptor_cluster{C}_rep{J}.pdb + '
                              'receptor_cluster{C}_reps.csv); 0 disables '
                              '(default: '
                              f'{DEFAULT_N_REPS}; gate 28-07 item c).'))
    parser.add_argument('--combined_receptor', action='store_true',
                        default=False,
                        help=('Also write receptor_all_clusters.pdb: the '
                              'combined VISUALIZATION PDB (full receptor '
                              'at the DOMINANT cluster medoid frame + the '
                              'dominant cluster medoid ligand copy + one '
                              'HETATM CLU centroid marker per retained '
                              'cluster; NOT a docking input; gate 28-07 '
                              'item b).'))
    parser.add_argument('--align_select', default=DEFAULT_ALIGN_SELECT,
                        help=('Receptor selection string for per-frame '
                              'mass-weighted alignment in pass 1 (default: '
                              f'{DEFAULT_ALIGN_SELECT}; w_sdf.py:54).'))
    parser.add_argument('--pbc', action='store_true', dest='pbc',
                        default=DEFAULT_PBC,
                        help=('Apply per-residue PBC wrapping of ligand '
                              'copies in pass 1 (default: on; w_sdf.py:52 '
                              'adapted to per-residue wrap, Pitfall 2).'))
    parser.add_argument('--no-pbc', action='store_false', dest='pbc',
                        help='Disable PBC treatment.')
    parser.add_argument('--calc_grid_free_energy', action='store_true',
                        dest='calc_grid_free_energy',
                        default=DEFAULT_CALC_GRID_FREE_ENERGY,
                        help=('Write free_energy.dx = -kT ln density '
                              '(kJ/mol, min shifted to 0) for normalized '
                              'comparison (default: on; user answer 10).'))
    parser.add_argument('--no_grid_free_energy', action='store_false',
                        dest='calc_grid_free_energy',
                        help='Do not write the free-energy grid.')
    parser.add_argument('--avg_pdb', action='store_true',
                        default=DEFAULT_AVG_PDB,
                        help=('Also write an averaged receptor PDB '
                              '(w_sdf.py:51 avg_receptor.pdb port).'))
    parser.add_argument('--start', type=int, default=None,
                        help=('First trajectory frame to analyze, 0-based '
                              '(default: 0; full trajectory).'))
    parser.add_argument('--stop', type=int, default=None,
                        help=('Frame index to stop at, exclusive (default: '
                              'n_frames).'))
    parser.add_argument('--stride', type=int, default=None,
                        help=('Frame stride (default: 1).'))
    parser.add_argument('--log_file', default=None,
                        help=('Log file NAME; always stored under '
                              '--output_dir (default: '
                              f'{DEFAULT_LOG_FILE_NAME} there) so nothing is '
                              'ever written to the CWD.'))
    parser.add_argument('--quiet', action='store_true',
                        help=('Suppress console messages below ERROR (the '
                              'log file keeps INFO).'))
    return parser.parse_args(argv)


# ============================================================================
# WEIGHTS LOADER (module-level pure function; unit-tested by plan 28-03)
# ============================================================================
def load_weights(filename, n_frames):
    """Load per-frame weights and normalize to sum = 1 (pure function).

    Adapted from w_sdf.py:59-74 (load_weights) with normalization + xvg
    tolerance added (28-RESEARCH.md Pitfall 5 + Example 5):

    - ``filename`` None -> uniform ``np.ones(n_frames) / n_frames`` (cMD
      semantics; fp.py:2748 / w_sdf.py:72-73 convention).
    - File formats accepted: plain one-float-per-line (the BRD4
      weights.xvg files are PLAIN, no headers) AND GROMACS xvg files with
      ``#`` comment / ``@`` metadata header lines, which are skipped; the
      LAST whitespace-separated column of each data line is parsed
      (test/nmr_analysis/scripts/utils.py:458-519 load_weights_xvg
      pattern: one loader covers both single-column and time+weight
      formats).
    - Length contract: len(weights) == n_frames of the FULL trajectory,
      else ValueError with both counts in the message (w_sdf.py:65-66).
    - Normalization: ``weights /= weights.sum()`` (fp.py:2746 convention —
      w_sdf.py lacked this; 28-RESEARCH.md Pitfall 5).

    Returns
    -------
    np.ndarray (float64, shape (n_frames,)) summing to 1.0.
    """
    if filename is None:
        # Uniform weights for cMD (user-locked: "uniform weight if cMD")
        weights = np.ones(n_frames, dtype=np.float64) / n_frames
        logging.info('No weights file given: uniform weights over %d frames '
                     '(sum=%.6f)', n_frames, weights.sum())
        return weights
    values = []
    with open(filename, 'r') as f:
        for line in f:
            if line.startswith('#') or line.startswith('@'):
                continue  # xvg comment/metadata header lines (utils.py:504-505)
            parts = line.split()
            if not parts:
                continue  # blank line
            try:
                values.append(float(parts[-1]))  # last column (utils.py:509)
            except ValueError:
                # Tolerate stray non-numeric lines (utils.py:511-512 skip)
                continue
    weights = np.asarray(values, dtype=np.float64)
    if len(weights) != n_frames:
        # w_sdf.py:65-66: error message carries BOTH counts (Pitfall 5)
        raise ValueError(f'Number of weights ({len(weights)}) does not '
                         f'match number of frames ({n_frames})')
    total = float(weights.sum())
    if total <= 0.0:
        # Zero/negative-sum guard required by the plan 28-01 Task 3 contract
        # (all-zeros probe file must fail with a clear message; division by
        # a non-positive sum would silently produce NaN weights). Verified
        # by Task 3 probes on 30,008-weight inputs.
        raise ValueError('weights sum must be positive')
    logging.info('Loaded %d weights from %s (raw sum=%.6g)',
                 len(weights), filename, total)
    weights = weights / total  # fp.py:2746 normalization convention
    logging.info('Normalized weights: sum=%.6f min=%.6e max=%.6e',
                 float(weights.sum()), float(weights.min()),
                 float(weights.max()))
    return weights


# ============================================================================
# RECEPTOR / LIGAND SELECTIONS
# ============================================================================
def parse_residue_range(range_str):
    """Parse a 'start-end' residue range string into (start, end) ints.

    Validates end >= start >= 1 ("1-121" -> (1, 121)). Pure function.
    """
    if not range_str:
        raise ValueError("Receptor range is empty; expected 'start-end', "
                         "e.g. '1-121'")
    text = str(range_str).strip()
    if '-' not in text:
        raise ValueError(f"Invalid receptor range {range_str!r}: expected "
                         f"'start-end', e.g. '1-121'")
    parts = text.split('-')
    if len(parts) != 2:
        raise ValueError(f"Invalid receptor range {range_str!r}: expected "
                         f"exactly two integers 'start-end'")
    try:
        start = int(parts[0].strip())
        end = int(parts[1].strip())
    except ValueError:
        raise ValueError(f"Invalid receptor range {range_str!r}: both ends "
                         f"must be integers, e.g. '1-121'") from None
    if start < 1:
        raise ValueError(f"Invalid receptor range {range_str!r}: start "
                         f"({start}) must be >= 1")
    if end < start:
        raise ValueError(f"Invalid receptor range {range_str!r}: end ({end}) "
                         f"must be >= start ({start})")
    return start, end


def build_selection_strings(receptor_start, receptor_end, num_ligands):
    """Build resid-based receptor/ligand selection strings (w_sdf.py:212-218).

    w_sdf.py convention: NO chain/resname hardcoding — purely resid-based.

    - receptor selection: ``resid {start}-{end}``
    - ligand copies: contiguously numbered resids
      ``{end+1} .. {end+num_ligands}`` (one resid per identical copy).

    Returns (receptor_sel, ligand_sel, (ligand_first_resid, ligand_last_resid)).
    """
    receptor_sel = f'resid {receptor_start}-{receptor_end}'
    ligand_first = receptor_end + 1
    ligand_last = receptor_end + int(num_ligands)
    ligand_sel = f'resid {ligand_first}-{ligand_last}'
    return receptor_sel, ligand_sel, (ligand_first, ligand_last)


# ============================================================================
# MEMORY GUARD (startup; fp.py ANA-15 pattern, psutil-free)
# ============================================================================
def get_available_memory_bytes():
    """Estimate currently-available RAM in bytes without psutil.

    Modeled loosely on fp.py:350-399 (get_available_memory) but simplified
    and psutil-free per the plan 28-01 spec:

    1. Linux: ``/proc/meminfo`` MemAvailable (kB -> bytes) — accounts for
       reclaimable caches, i.e. the closest estimate to what a new large
       allocation can actually get.
    2. Fallback (documented): ``os.sysconf`` threshold —
       ``SC_PAGE_SIZE * SC_AVPHYS_PAGES`` (available physical pages), for
       non-Linux systems or systems without a readable /proc.
    3. Conservative 32 GB default (fp.py:398-399 precedent) if both fail.
    """
    try:
        with open('/proc/meminfo') as f:
            for line in f:
                if line.startswith('MemAvailable'):
                    return int(line.split()[1]) * 1024  # kB -> bytes
    except (OSError, ValueError, IndexError):
        pass
    try:
        # Documented fallback: sysconf-based available memory (POSIX)
        return os.sysconf('SC_PAGE_SIZE') * os.sysconf('SC_AVPHYS_PAGES')
    except (OSError, ValueError):
        return 32 * 1024 ** 3


def check_grid_memory(nx, ny, nz):
    """Startup grid-memory guard (fp.py ANA-15 pattern; Pitfall 8).

    Estimates the bytes the density pipeline will allocate for the voxel
    grid: three float64 grids (density, free energy, smoothed copy) plus one
    int32 label grid -> ``est_bytes = nx*ny*nz*(3*8 + 4)``.

    The estimate is logged UNCONDITIONALLY. If it exceeds
    ``MEMORY_SAFETY_FRACTION`` (0.75) x available RAM, an error is logged and
    the tool exits with status 1 (reduce --grid_spacing or free memory).
    """
    est_bytes = int(nx) * int(ny) * int(nz) * (3 * 8 + 4)
    available = get_available_memory_bytes()
    budget = MEMORY_SAFETY_FRACTION * available
    logging.info('Grid memory estimate: %dx%dx%d voxels -> %.2f GB '
                 '(3 float64 grids + 1 int32 label grid)',
                 int(nx), int(ny), int(nz), est_bytes / 1e9)
    logging.info('Available memory: %.2f GB; MEMORY_SAFETY_FRACTION=%.2f '
                 '-> safe budget %.2f GB', available / 1e9,
                 MEMORY_SAFETY_FRACTION, budget / 1e9)
    if est_bytes > budget:
        logging.error('Estimated grid memory %.2f GB exceeds the safe '
                      'budget %.2f GB — reduce --grid_spacing or increase '
                      'available memory.', est_bytes / 1e9, budget / 1e9)
        sys.exit(1)
    return est_bytes


# ============================================================================
# PARAMS / PROVENANCE JSON SCAFFOLD (extended by plans 28-02 and 28-04)
# ============================================================================
def get_library_versions():
    """Collect MDAnalysis/numpy/scipy versions for the provenance JSON."""
    versions = {'MDAnalysis': mda.__version__, 'numpy': np.__version__}
    try:
        import scipy  # scipy 1.14.1 present in the pinned env; lazy import
        versions['scipy'] = scipy.__version__
    except ImportError:  # pragma: no cover - scipy is pinned in this env
        versions['scipy'] = 'unavailable'
    return versions


def build_params_dict(args, extra=None):
    """Assemble the base run-params dict for the provenance JSON scaffold.

    Contains: tool/version, UTC timestamp, input file paths, selection
    parameters, all density/segmentation CLI parameters, and
    MDAnalysis/numpy/scipy versions. Plans 28-02/28-04 extend the dict via
    ``extra`` (grid counts, average box, weights stats, cluster results).
    """
    params = {
        'tool': {
            'name': TOOL_NAME,
            'version': TOOL_VERSION,
            'version_string': TOOL_VERSION_STRING,
        },
        'created_utc': datetime.datetime.now(
            datetime.timezone.utc).isoformat(timespec='seconds'),
        'paths': {
            'topology': os.path.abspath(args.topology),
            'trajectory': os.path.abspath(args.trajectory),
            'weights': os.path.abspath(args.weights) if args.weights else None,
            'output_dir': os.path.abspath(args.output_dir),
        },
        'selection': {
            'receptor_range': args.receptor_range,
            'num_ligands': args.num_ligands,
            'align_select': args.align_select,
        },
        'params': {
            'grid_spacing_nm': args.grid_spacing,
            'gaussian_sigma_nm': args.gaussian_sigma,
            'temperature_K': args.temperature,
            'cutoff_A': args.cutoff,
            'threshold_mode': args.threshold_mode,
            'fkbt': args.fkbt,
            'min_occ': args.min_occ,
            'min_voxels': args.min_voxels,
            'rep_selection': args.rep_selection,
            'max_clusters': args.max_clusters,
            'n_reps': args.n_reps,
            'combined_receptor': args.combined_receptor,
            'pbc': args.pbc,
            'calc_grid_free_energy': args.calc_grid_free_energy,
            'avg_pdb': args.avg_pdb,
            'start': args.start,
            'stop': args.stop,
            'stride': args.stride,
        },
        'versions': get_library_versions(),
    }
    if extra:
        params.update(extra)
    return params


def write_params_json(path, params_dict):
    """Write the params/provenance JSON (indent=2, numpy-tolerant) scaffold.

    Non-numpy rule: numpy scalars/arrays found in the dict are converted to
    plain JSON types by ``_json_default`` (all base entries are already plain
    Python; plans 28-02/28-04 may pass numpy values). Overwrites in place;
    never deletes.
    """
    def _json_default(obj):
        # numpy-tolerant JSON default (scaffold for plan 02/04 extensions)
        if isinstance(obj, np.integer):
            return int(obj)
        if isinstance(obj, np.floating):
            return float(obj)
        if isinstance(obj, np.ndarray):
            return obj.tolist()
        raise TypeError(f'Object of type {type(obj).__name__} is not JSON '
                        f'serializable')

    with open(path, 'w') as f:
        json.dump(params_dict, f, indent=2, default=_json_default)
        f.write('\n')
    logging.info('Wrote params/provenance JSON to %s', path)
    return path


# ============================================================================
# VOLUMETRIC (OpenDX) WRITER (w_sdf.py:76-94 port)
# ============================================================================
def write_dx_file(filename, data, avg_dimensions, grid_counts):
    """Write a 3D grid to an OpenDX file (w_sdf.py:76-94 port, VERBATIM
    output convention so densities stay comparable with the user's reference
    w_sdf.py runs).

    Conventions kept exactly as in w_sdf.py:76-94:
    - ``# Data from trajectory analysis`` header;
    - gridpositions origin 0 0 0; per-axis delta = avg_axis_length/counts
      (Angstrom per voxel on the average-box grid);
    - values formatted ``%.6e``, exactly 3 per line (the final line may hold
      fewer), NaN written as ``nan``;
    - ``object "volume_data" class field`` footer.

    Overwrites in place; never deletes.
    """
    nx, ny, nz = grid_counts
    with open(filename, 'w') as f:
        f.write('# Data from trajectory analysis\n')
        f.write(f'object 1 class gridpositions counts {nx} {ny} {nz}\n')
        f.write('origin 0 0 0\n')
        f.write(f'delta {avg_dimensions[0] / nx} 0 0\n')
        f.write(f'delta 0 {avg_dimensions[1] / ny} 0\n')
        f.write(f'delta 0 0 {avg_dimensions[2] / nz}\n')
        f.write(f'object 2 class gridconnections counts {nx} {ny} {nz}\n')
        f.write(f'object 3 class array type double rank 0 items '
                f'{nx * ny * nz} data follows\n')
        flat_data = data.flatten()
        for i in range(0, len(flat_data), 3):
            line_data = flat_data[i:i + 3]
            f.write(' '.join(f'{x:.6e}' if not np.isnan(x) else 'nan'
                             for x in line_data))
            f.write('\n')
        f.write('object "volume_data" class field\n')
    logging.info('Wrote %s', filename)
    return filename


# ============================================================================
# DENSITY-GRID SEGMENTATION + INSTANCE ASSIGNMENT CORE (plan 28-03)
# Pure, importable functions: NO file I/O (they return data; main() logs and,
# in plan 28-04, writes). Signatures are contract surfaces pinned by
# test/test_sdf_receptors_internal.py (plain-runner synthetic unit tests).
# ============================================================================
def segment_density(density, F, spacing_A, threshold_mode, fkbt, kT,
                    min_voxels, max_clusters=None):
    """Segment the free-energy grid into spatial clusters (pure function).

    Implements the Phase-28 high-density cluster definition
    (28-RESEARCH.md Q1 + Pitfall 1, empirically validated Example 1):

    1. Bulk level: ``F_bulk = np.nanmedian(F)`` — with ~20 copies in a
       ~290 nm^3 box the bulk voxels dominate the occupied-voxel
       population, so the median IS the bulk level (Q1);
       ``F_min = np.nanmin(F)`` = grid minimum.
    2. Threshold mask:
       - ``'bulk'`` (validated default): ``F <= F_bulk - fkbt * kT``
       - ``'fixed'`` (expert use): ``F <= F_min + fkbt * kT``; an explicit
         warning is recorded when ``fkbt * kT >= (F_bulk - F_min)`` — the
         empirically demonstrated bulk-merge hazard (Pitfall 1: one giant
         cluster absorbing the whole box).
       NaN comparisons evaluate False, so UNOCCUPIED voxels (density == 0,
       F = NaN — the pass-1 convention) can NEVER enter any cluster.
    3. Connected-component labeling with 26-connectivity,
       ``ndimage.label(mask, structure=np.ones((3, 3, 3)))`` (research
       "Don't Hand-Roll" — no hand-rolled flood fill).
    4. Per raw label 1..n_raw: voxel count, density mass
       (``ndimage.sum_labels``), density-weighted COM
       (``ndimage.center_of_mass``) in VOXEL-INDEX space converted to
       Angstrom via ``* spacing_A`` (voxel index j spans ``[j*s, (j+1)*s)``,
       origin 0) — consistent with the pass-1 fractional-binning coordinate
       convention used for the stored ligand COMs (the medoid-distance step
       compares like with like); geometric centroid from the
       ``ndimage.find_objects`` bounding-box slice (midpoint of the INCLUDED
       voxel index range per axis, same index-space convention as the COM);
       cluster F minimum via ``ndimage.minimum`` — SAFE here because every
       labeled voxel has finite F by construction (NaN fails the threshold;
       NaN inside a label would poison it — verified in-env on scipy 1.14.1).
    5. Diagnostics: ``mask_fraction = mask.sum()/mask.size``;
       ``bulk_merge_warning = mask_fraction > 0.30`` — the bulk-merge
       symptom, warned in ANY threshold mode (28-RESEARCH.md Open
       Question 4).

    The min-OCCUPANCY filter is NOT applied here: it needs per-(frame, copy)
    instance occupancies, which only exist after the caller runs
    assign_instances + compute_occupancies. This function instead evaluates
    the VOXEL-count filter criterion per record (``passes_min_voxels`` =
    ``n_voxels >= min_voxels``, 28-RESEARCH.md Pitfall 9); the caller logs
    and applies it. ``max_clusters`` is accepted for call-site stability
    but is NOT applied inside this function: capping requires occupancies,
    so the caller applies it (occupancy desc) after assignment.

    Returns
    -------
    dict with keys: ``labels`` (int32 (nx,ny,nz), 0 = below threshold),
    ``n_raw`` (raw label count), ``records`` (list of dicts, one per raw
    label: label, n_voxels, mass, com_A, geo_centroid_A, Fmin,
    passes_min_voxels), ``F_bulk``, ``F_min``, ``threshold_kJmol``,
    ``mask_count``, ``mask_fraction``, ``bulk_merge_warning``,
    ``warnings`` (list of str), ``n_pass_min_voxels``.
    """
    # -- input validation (pure function; fail fast on contract violations) --
    if threshold_mode not in ('bulk', 'fixed'):
        raise ValueError(f"threshold_mode must be 'bulk' or 'fixed' (got "
                         f"{threshold_mode!r})")
    if kT is None or kT <= 0.0:
        raise ValueError(f'kT must be positive in kJ/mol (got {kT})')
    if fkbt is None or fkbt < 0.0:
        raise ValueError(f'fkbt must be >= 0 (got {fkbt})')
    if min_voxels is None or min_voxels < 0:
        raise ValueError(f'min_voxels must be >= 0 (got {min_voxels})')
    if spacing_A is None or spacing_A <= 0.0:
        raise ValueError(f'spacing must be positive in Angstrom (got '
                         f'{spacing_A})')
    density = np.asarray(density)
    F = np.asarray(F)
    if density.shape != F.shape:
        raise ValueError(f'density shape {density.shape} != F shape '
                         f'{F.shape}')
    if not np.any(np.isfinite(F)):
        raise ValueError('free-energy grid has no finite voxels (all NaN): '
                         'cannot segment')

    # -- 1. bulk level + grid minimum (28-RESEARCH.md Q1) ------------------
    F_bulk = float(np.nanmedian(F))   # bulk voxels dominate -> median == bulk
    F_min = float(np.nanmin(F))

    # -- 2. threshold mask ---------------------------------------------------
    warnings = []
    if threshold_mode == 'bulk':
        threshold_kJmol = F_bulk - fkbt * kT
    else:
        threshold_kJmol = F_min + fkbt * kT
        if fkbt * kT >= (F_bulk - F_min):
            warnings.append(
                f'fixed threshold depth fkbt*kT = {fkbt * kT:.3f} kJ/mol >= '
                f'F_bulk - F_min = {F_bulk - F_min:.3f} kJ/mol : the mask '
                f'absorbs the BULK phase into one giant cluster (bulk-merge '
                f'hazard; 28-RESEARCH.md Pitfall 1 — prefer '
                f'--threshold_mode bulk)')
    # NaN <= threshold evaluates False: unoccupied voxels are excluded from
    # the mask (documented invariant — this is also what makes
    # ndimage.minimum NaN-free below).
    mask = F <= threshold_kJmol

    # -- 3. 26-connectivity connected-component labeling --------------------
    labels, n_raw = ndimage.label(mask, structure=np.ones((3, 3, 3)))
    mask_count = int(mask.sum())
    mask_fraction = float(mask_count) / float(mask.size)
    bulk_merge_warning = bool(mask_fraction > 0.30)   # Open Question 4
    if bulk_merge_warning:
        warnings.append(
            f'mask fraction {mask_fraction:.3f} of the voxels pass the '
            f'threshold (> 0.30): bulk-merge symptom — the threshold is too '
            f'loose (28-RESEARCH.md Open Question 4)')

    # -- 4. per-raw-label stats ----------------------------------------------
    records = []
    if n_raw > 0:
        idx_range = range(1, int(n_raw) + 1)
        voxel_counts = np.bincount(labels.ravel(),
                                  minlength=int(n_raw) + 1)[1:]
        masses = ndimage.sum_labels(density, labels, idx_range)
        coms_voxel = np.atleast_2d(
            np.asarray(ndimage.center_of_mass(density, labels, idx_range),
                       dtype=np.float64))
        fmins = ndimage.minimum(F, labels, idx_range)
        objects = ndimage.find_objects(labels)
        for i in idx_range:
            sl = objects[i - 1]   # find_objects: list index j == label j+1
            # Geometric centroid: bounding-box midpoint of the INCLUDED voxel
            # index range sl.start..sl.stop-1 per axis — the SAME index-space
            # convention as the density-weighted COM (index j * spacing_A).
            geo_centroid_A = np.array(
                [(sl[a].start + sl[a].stop - 1) / 2.0 for a in range(3)],
                dtype=np.float64) * spacing_A
            records.append({
                'label': int(i),
                'n_voxels': int(voxel_counts[i - 1]),
                'mass': float(masses[i - 1]),
                'com_A': coms_voxel[i - 1] * spacing_A,
                'geo_centroid_A': geo_centroid_A,
                'Fmin': float(fmins[i - 1]),
                'passes_min_voxels': bool(voxel_counts[i - 1] >= min_voxels),
            })
    n_pass_min_voxels = int(sum(1 for r in records if r['passes_min_voxels']))
    return {
        'labels': labels,
        'n_raw': int(n_raw),
        'records': records,
        'F_bulk': F_bulk,
        'F_min': F_min,
        'threshold_kJmol': float(threshold_kJmol),
        'mask_count': mask_count,
        'mask_fraction': mask_fraction,
        'bulk_merge_warning': bulk_merge_warning,
        'warnings': warnings,
        'n_pass_min_voxels': n_pass_min_voxels,
    }


def bin_positions_to_voxel(positions, avg_box, grid_counts):
    """Bin positions into per-axis voxel indices on the fractional grid.

    The SHARED binning helper (plan 28-03): the pass-1 ATOM histogram and
    the pass-2 COM ASSIGNMENT call this SAME function, so every assignment
    is deterministic with respect to the density the atoms actually
    accumulated into (verbatim same convention):

        voxel = clip(floor(positions / box * grid_counts), 0, grid_counts-1)

    (w_sdf.py:298-302 fractional-binning convention; the Pitfall-4 clip is
    INHERITED and documented: aligned positions outside [0, box) are
    clipped into edge voxels — the accepted w_sdf approximation, quantified
    per run by the pass-1 face-clip diagnostics.)

    ``avg_box`` is the binning box for one batch of positions: either a
    single (3,) box or a broadcastable (n_positions_groups, 1, 3) stack of
    per-GROUP boxes. Pass 1 binned with the CURRENT (per-frame) box — the
    w_sdf convention — so the assignment MUST use, for each stored frame,
    the SAME per-frame box that frame's atoms were binned with (the
    ``boxes`` array stored during pass 1); binning COMs with the average box
    instead would put instances into voxels the density never attributed
    them to for that frame.

    Returns an int array of per-axis voxel indices with the same leading
    shape as ``positions``.
    """
    positions = np.asarray(positions, dtype=np.float64)
    avg_box = np.asarray(avg_box, dtype=np.float64)
    grid_counts = np.asarray(grid_counts)
    if np.any(grid_counts < 1):
        raise ValueError(f'grid_counts must be >= 1 per axis (got '
                         f'{grid_counts.tolist()})')
    if np.any(avg_box <= 0.0):
        raise ValueError(f'binning box lengths must be positive (got '
                         f'{avg_box.tolist()})')
    return np.clip(np.floor(positions / avg_box * grid_counts).astype(int),
                   0, grid_counts - 1)


def assign_instances(coms, boxes, labels, retained_labels):
    """Assign each (frame, copy) instance to a retained cluster (pure).

    Research Pattern 3: an instance (i, k) belongs to cluster c iff the
    pass-1 stored heavy-atom COM ``coms[i, k]`` bins — with the SAME
    per-frame box ``boxes[i]`` that pass 1 used to bin that frame's atoms
    (see bin_positions_to_voxel) — into a voxel labeled ``c`` in the
    pass-1 free-energy segmentation. Every voxel carries exactly one
    label, so the assignment is DETERMINISTIC with no double counting;
    instances whose COM voxel is unlabeled (bulk) or whose raster label was
    not retained map to 0 (bulk/unassigned).

    Returns ``(assignment, counts)``: ``assignment`` is an int array shaped
    (n_subset, n_copies) holding the raw cluster label or 0;
    ``counts`` is a dict {retained label: n_instances assigned to it}.
    """
    coms = np.asarray(coms, dtype=np.float64)
    boxes = np.asarray(boxes, dtype=np.float64)
    labels = np.asarray(labels)
    if coms.ndim != 3 or coms.shape[-1] != 3:
        raise ValueError(f'coms must be (n_subset, n_copies, 3) (got '
                         f'{coms.shape})')
    if boxes.ndim != 2 or boxes.shape[-1] != 3:
        raise ValueError(f'boxes must be (n_subset, 3) (got {boxes.shape})')
    if boxes.shape[0] != coms.shape[0]:
        raise ValueError(f'boxes has {boxes.shape[0]} frames but coms has '
                         f'{coms.shape[0]}')
    if labels.ndim != 3:
        raise ValueError(f'labels must be a 3D voxel grid (got '
                         f'{labels.shape})')
    n_raw = int(labels.max()) if labels.size else 0
    retained = sorted({int(r) for r in np.atleast_1d(retained_labels)})
    retained = [r for r in retained if r != 0]   # 0 never a cluster id
    for r in retained:
        if r < 0 or r > n_raw:
            raise ValueError(f'retained label {r} outside the labeling '
                             f'range 1..{n_raw}')
    retained_mask = np.zeros(n_raw + 1, dtype=bool)
    if retained:
        retained_mask[np.asarray(retained)] = True
    grid_counts = np.asarray(labels.shape)
    # Vectorized over ALL instances: per-frame boxes broadcast along the
    # n_copies axis, so the shared bin helper handles the whole store at once.
    voxel = bin_positions_to_voxel(coms, boxes[:, np.newaxis, :], grid_counts)
    lab = labels[voxel[..., 0], voxel[..., 1], voxel[..., 2]]
    assignment = np.where(retained_mask[lab], lab, 0).astype(np.int64)
    counts = {r: 0 for r in retained}
    for lab_val, n in zip(*np.unique(assignment, return_counts=True)):
        if int(lab_val) != 0:
            counts[int(lab_val)] = int(n)
    return assignment, counts


def compute_occupancies(assignment, w_sel, n_copies):
    """Instance-based weighted occupancies (pure, fp.py:2917-2927).

    ``occ_c = sum(w_sel[frame]) over the (frame, copy) instances assigned
    to c  /  (w_sel.sum() * n_copies)``

    — fp.py's instance-based normalization (fp.py:2921-2926
    ``total_instance_weight = total_frame_weight * n_ligs``): the weighted
    fraction of ALL frame x ligand-copy instances. With UNIFORM weights
    (cMD) this reduces EXACTLY to the raw count fraction
    ``n_instances_c / (n_subset * n_copies)`` with no code change. Each
    instance is counted at most once, so ``0 <= occ_c <= 1`` and
    ``sum_c occ_c <= 1``; the remainder is the bulk/unassigned fraction.

    Returns ``(occ, n_instances, occ_total)``: dicts keyed by the nonzero
    cluster labels present in ``assignment`` plus the sum over clusters.
    """
    assignment = np.asarray(assignment)
    w_sel = np.asarray(w_sel, dtype=np.float64)
    if assignment.ndim != 2:
        raise ValueError(f'assignment must be (n_subset, n_copies) (got '
                         f'{assignment.shape})')
    if assignment.shape[0] != w_sel.shape[0]:
        raise ValueError(f'assignment has {assignment.shape[0]} frames but '
                         f'w_sel has {w_sel.shape[0]} weights')
    if int(n_copies) != assignment.shape[1]:
        raise ValueError(f'n_copies ({n_copies}) != assignment copies '
                         f'({assignment.shape[1]})')
    total_frame_weight = float(w_sel.sum())
    if total_frame_weight <= 0.0:
        raise ValueError('weights of the selected frames sum to '
                          'zero/negative; occupancies are undefined')
    denom = total_frame_weight * int(n_copies)
    # Per-instance weights: every copy of frame i carries w_sel[i]
    # (broadcast view; no copy).
    w_inst = np.broadcast_to(w_sel[:, np.newaxis], assignment.shape)
    occ = {}
    n_instances = {}
    for lab_val in np.unique(assignment):
        lab_int = int(lab_val)
        if lab_int == 0:
            continue   # 0 = bulk/unassigned, not a cluster
        sel = assignment == lab_val
        occ[lab_int] = float(w_inst[sel].sum()) / denom
        n_instances[lab_int] = int(sel.sum())
    occ_total = float(sum(occ.values()))
    return occ, n_instances, occ_total


def select_medoid(coms_i, w_sel_i, centroid_c, box, rep_selection='medoid',
                  frames_i=None, copies_i=None):
    """Select the representative instance of ONE cluster (deterministic).

    'medoid' mode (default): the assigned instance minimizing the PBC-safe
    distance to the cluster centroid, with the MINIMUM-IMAGE convention on
    ``box`` (research Pattern 3):

        d = com - centroid; d -= box * np.round(d / box)

    Tie-breaks are DETERMINISTIC: distances grouped at tolerance 1e-9 ->
    prefer the HIGHER-weight instance; remaining ties -> lowest
    (frame, copy) lexicographically.

    Low-weight warning (medoid mode only; non-gating; research Open
    Question 2): if the selected instance's weight is below the 25th
    percentile of the cluster's assigned weights, log the suggestion to
    consider ``--rep_selection max_weight``.

    'max_weight' mode (fp.py:2866-2875 mode-PDB convention: the fp.py
    dict keeps the first strictly-best instance encountered in frame-then-
    ligand order): the highest-weight assigned instance; ties -> lowest
    (frame, copy).

    Parameters
    ----------
    coms_i : (M, 3) — COM coordinates of this cluster's assigned instances
    w_sel_i : (M,) — per-instance frame weights (w_sel[frame] per instance)
    centroid_c : (3,) — cluster centroid in Angstrom (the density-weighted
        COM in the voxel-index * spacing_A convention — same origin/frame
        as the pass-1 stored COMs)
    box : (3,) — box lengths (A) for the minimum-image distances
    rep_selection : {'medoid', 'max_weight'}
    frames_i, copies_i : optional (M,) int arrays — the (subset frame,
        copy) identifier per assigned instance, used for the tie-breaks and
        the returned identifiers. They default to arange(M) (instance-list
        order), which is exactly the (frame, copy) order when the caller
        passes the assigned instances sorted by (frame, copy) — as
        np.argwhere(assignment == label) naturally yields.

    Returns
    -------
    (medoid_frame_subset_idx, medoid_copy, medoid_dist_A, medoid_weight)
    """
    coms_i = np.asarray(coms_i, dtype=np.float64)
    w_sel_i = np.asarray(w_sel_i, dtype=np.float64)
    centroid_c = np.asarray(centroid_c, dtype=np.float64)
    box = np.asarray(box, dtype=np.float64)
    if coms_i.ndim != 2 or coms_i.shape[-1] != 3:
        raise ValueError(f'coms_i must be (M, 3) (got {coms_i.shape})')
    if w_sel_i.shape != (coms_i.shape[0],):
        raise ValueError(f'w_sel_i must be (M,) matching coms_i (got '
                         f'{w_sel_i.shape} vs M={coms_i.shape[0]})')
    if centroid_c.shape != (3,) or box.shape != (3,):
        raise ValueError('centroid_c and box must be 3-vectors')
    if rep_selection not in ('medoid', 'max_weight'):
        raise ValueError(f"rep_selection must be 'medoid' or 'max_weight' "
                         f"(got {rep_selection!r})")
    if np.any(box <= 0.0):
        raise ValueError(f'box lengths must be positive (got {box.tolist()})')
    m = int(coms_i.shape[0])
    if m == 0:
        raise ValueError('no assigned instances: cannot select a medoid')
    frames_i = (np.arange(m) if frames_i is None
                else np.asarray(frames_i, dtype=np.int64))
    copies_i = (np.arange(m) if copies_i is None
                else np.asarray(copies_i, dtype=np.int64))
    if frames_i.shape != (m,) or copies_i.shape != (m,):
        raise ValueError(f'frames_i/copies_i must be length {m}')

    # PBC-safe minimum-image distances to the centroid (research Pattern 3)
    d = coms_i - centroid_c[np.newaxis, :]
    d -= box[np.newaxis, :] * np.round(d / box[np.newaxis, :])
    dists = np.linalg.norm(d, axis=1)

    if rep_selection == 'medoid':
        d_min = float(dists.min())
        cand = np.flatnonzero(dists <= d_min + 1e-9)   # distance-tie group
        w_cand = w_sel_i[cand]
        w_best = float(w_cand.max())
        cand = cand[w_cand >= w_best - 1e-12]          # weight-tie group
        order = np.lexsort((copies_i[cand], frames_i[cand]))
        best = int(cand[order[0]])
        # Non-gating low-weight diagnostic (research Open Question 2)
        pct25 = float(np.percentile(w_sel_i, 25))
        if float(w_sel_i[best]) < pct25:
            logging.warning('Medoid weight %.6e is below the 25th percentile '
                            '(%.6e) of this cluster\'s assigned weights — a '
                            'low-weight frame won the distance criterion; '
                            'consider --rep_selection max_weight '
                            '(non-gating; 28-RESEARCH.md Open Question 2)',
                            float(w_sel_i[best]), pct25)
    else:
        w_best = float(w_sel_i.max())
        cand = np.flatnonzero(w_sel_i >= w_best - 1e-12)
        order = np.lexsort((copies_i[cand], frames_i[cand]))
        best = int(cand[order[0]])
    return (int(frames_i[best]), int(copies_i[best]), float(dists[best]),
            float(w_sel_i[best]))


# ============================================================================
# CLUSTER STATISTICS / OUTPUT WRITERS (plan 28-04)
# ============================================================================
# Pinned 18-column ligand_clusters.csv header — EXACTLY the plan-28-04-pinned
# string (18 fields, 17 commas); contract for downstream plans (28-05/28-07):
# do not rename columns.
LIGAND_CLUSTERS_CSV_HEADER = (
    'cluster_id,weighted_occupancy,density_mass_fraction,n_voxels,'
    'volume_nm3,com_x_A,com_y_A,com_z_A,'
    'geo_centroid_x_A,geo_centroid_y_A,geo_centroid_z_A,'
    'Fmin_kJmol,Fbulk_kJmol,medoid_frame,medoid_ligand_copy,'
    'medoid_com_dist_A,n_instances,top_contact_residues')

# Pinned 3-column per-cluster residue-contribution CSV header. Pitfall 6
# (28-RESEARCH): the PDB B-factor column quantizes at %6.2f (0.004 -> "0.00")
# — the residue-contact machine precision lives in THIS side file.
CLUSTER_RESIDUES_CSV_HEADER = 'resid,resname,weighted_contact_fraction'

# Number of top resids listed (space-separated, one cell) in
# ligand_clusters.csv and the REMARK 265 blocks (plan 28-04 Task 1 item 4).
TOP_CONTACT_N_RESIDUES = 10


def top_contact_resid_indices(frac_row, n_top=TOP_CONTACT_N_RESIDUES):
    """Indices of the top-``n_top`` receptor residues by contact fraction.

    Sorted by weighted contact fraction DESCENDING with a deterministic
    tie-break (ascending residue position — with resids parsed contiguously
    this is ascending resid, e.g. 1..121): ``np.lexsort`` uses the LAST key
    as primary, so ``(-fraction, position)`` ordering is deterministic and
    rerun-stable. Pure function.
    """
    frac_row = np.asarray(frac_row, dtype=np.float64)
    n_res = frac_row.shape[0]
    if n_res == 0:
        return np.array([], dtype=np.int64)
    n_top = min(int(n_top), n_res)
    order = np.lexsort((np.arange(n_res), -frac_row))
    return order[:n_top]


def write_ligand_clusters_csv(path, cluster_records, F_bulk_kJmol,
                              total_density_mass, rec_resids, fracs):
    """Write ligand_clusters.csv — the pinned cluster-statistics datafile.

    One row per retained cluster sorted by weighted_occupancy DESCENDING
    (cluster_records arrives already renumbered 1..K in that order from
    main section 9); %.6f floats, plain integers; the pinned 18-column
    header (LIGAND_CLUSTERS_CSV_HEADER). Overwrites in place; never deletes.

    Column conventions (contract for downstream consumers):
    - ``cluster_id``: retained-cluster id 1..K (occupancy-desc numbering);
    - ``medoid_frame``: ORIGINAL trajectory frame index (0-based, the value
      accepted by ``u.trajectory[frame]``) — reported via the subset
      ``indices`` map, never the subset position (plan 28-04 Task 1 item 4);
    - ``medoid_ligand_copy``: ligand copy number, 1-BASED (copy k occupies
      topology resid ligand_first + k - 1; fp.py mode-PDB LIGAND_ID
      convention — fp.py:3734 writes ``rep_lig_id + 1``);
    - ``density_mass_fraction``: cluster density mass / total grid density
      mass (28-RESEARCH.md Q2 secondary column — NOT the headline
      instance-based occupancy);
    - ``top_contact_residues``: space-separated top-%d resids (fraction desc)
      in ONE cell; machine precision lives in cluster{C}_residues.csv
      (Pitfall 6).
    """
    with open(path, 'w') as f:
        f.write(LIGAND_CLUSTERS_CSV_HEADER + '\n')
        for entry in cluster_records:
            c = entry['id']
            top_idx = top_contact_resid_indices(fracs[c])
            top_resids = ' '.join(str(int(rec_resids[j]))
                                  for j in top_idx)
            f.write(
                f'{c},'
                f"{entry['occ']:.6f},"
                f"{float(entry['mass']) / total_density_mass:.6f},"
                f"{int(entry['n_voxels'])},"
                f"{float(entry['volume_nm3']):.6f},"
                f"{float(entry['com_A'][0]):.6f},"
                f"{float(entry['com_A'][1]):.6f},"
                f"{float(entry['com_A'][2]):.6f},"
                f"{float(entry['geo_centroid_A'][0]):.6f},"
                f"{float(entry['geo_centroid_A'][1]):.6f},"
                f"{float(entry['geo_centroid_A'][2]):.6f},"
                f"{float(entry['Fmin']):.6f},"
                f'{float(F_bulk_kJmol):.6f},'
                f"{int(entry['medoid_true_frame'])},"
                f"{int(entry['medoid_copy']) + 1},"
                f"{float(entry['medoid_dist_A']):.6f},"
                f"{int(entry['n_instances'])},"
                f'{top_resids}\n')
    logging.info('Wrote %s (%d retained clusters, occupancy desc)', path,
                 len(cluster_records))
    return path


def write_cluster_residues_csv(path, rec_resids, rec_resnames, frac_row):
    """Write cluster{C}_residues.csv — full-precision residue contributions.

    One row for EVERY receptor residue (zeros included — the full list
    beats guessing thresholds; plan 28-04 Task 1 item 5), sorted by
    weighted contact fraction DESCENDING (deterministic ties: ascending
    resid position, see top_contact_resid_indices), %.6f fractions. This is
    the Pitfall-6 quantization fix: the PDB B-factor column prints %6.2f,
    this file keeps the fraction precision that survives clustering
    bookkeeping. Overwrites in place; never deletes.
    """
    frac_row = np.asarray(frac_row, dtype=np.float64)
    order = top_contact_resid_indices(frac_row, n_top=len(frac_row))
    with open(path, 'w') as f:
        f.write(CLUSTER_RESIDUES_CSV_HEADER + '\n')
        for j in order:
            f.write(f'{int(rec_resids[j])},{rec_resnames[j]},'
                    f'{frac_row[j]:.6f}\n')
    return path


def _prepend_remark_lines(path, remark_lines):
    """Prepend REMARK lines to an ALREADY-written PDB file.

    fp.py:3743-3755 pattern ADAPTED for the zero-deletion discipline: fp.py
    writes the structure to a tempfile and unlinks it after copying —
    deletion is FORBIDDEN in this repo (AGENTS.md), so this reads the
    written file back and REWRITES it in place with the REMARK lines first
    (overwrite-in-place ONLY; no tempfile, no rename, nothing deleted). The
    same technique is already used for avg_receptor.pdb (plan 28-02).
    """
    with open(path, 'r') as f:
        pdb_body = f.read()
    with open(path, 'w') as f:
        for line in remark_lines:
            f.write(f'{line}\n')
        f.write(pdb_body)
    return path


def build_cluster_remark_block(entry, rec_resids, frac_row,
                               cluster_id, F_bulk_kJmol=None):
    """Build the REMARK 265 stats block for one retained cluster.

    fp.py:3728-3741 style (the Bond-count REMARK 265 number is the
    established in-repo convention for mode/cluster statistics blocks; sdf_
    receptors reuses it for the density-cluster statistics). Documents the
    two PDB column semantics so downstream readers never have to guess.

    NOTE (Pitfall 7, 28-RESEARCH): the B-factor column is written through
    the ``tempfactors`` topology attribute — the deprecated b-factor ALIAS
    (removed in MDAnalysis 3.0) is never touched in this tool.
    """
    top_idx = top_contact_resid_indices(frac_row)
    tops = ' '.join(str(int(rec_resids[j])) for j in top_idx)
    remarks = [
        'REMARK 265 SDF-RECEPTORS DENSITY CLUSTER (plan 28-04)',
        f'REMARK 265 CLUSTER_ID: {cluster_id}',
        f"REMARK 265 WEIGHTED_OCCUPANCY: {entry['occ']:.6f}",
        f"REMARK 265 N_VOXELS: {int(entry['n_voxels'])}",
        f"REMARK 265 VOLUME_NM3: {float(entry['volume_nm3']):.6f}",
        f"REMARK 265 FMIN_KJMOL: {float(entry['Fmin']):.6f}",
    ]
    if F_bulk_kJmol is not None:
        remarks.append(f'REMARK 265 FBULK_KJMOL: {float(F_bulk_kJmol):.6f}')
    remarks.extend([
        f"REMARK 265 CLUSTER_COM_X_A: {float(entry['com_A'][0]):.3f}",
        f"REMARK 265 CLUSTER_COM_Y_A: {float(entry['com_A'][1]):.3f}",
        f"REMARK 265 CLUSTER_COM_Z_A: {float(entry['com_A'][2]):.3f}",
        f"REMARK 265 MEDOID_FRAME: {int(entry['medoid_true_frame'])} "
        '(0-BASED ORIGINAL TRAJECTORY FRAME)',
        f"REMARK 265 MEDOID_LIGAND_COPY: {int(entry['medoid_copy']) + 1} "
        '(1-BASED LIGAND COPY)',
        f"REMARK 265 MEDOID_COM_DIST_A: {float(entry['medoid_dist_A']):.6f}",
        f"REMARK 265 N_INSTANCES: {int(entry['n_instances'])}",
        f'REMARK 265 TOP_CONTACT_RESIDUES ({len(top_idx)}): {tops}',
        'REMARK 265 B-FACTOR COLUMN: PER-RESIDUE WEIGHTED CONTACT '
        'FRACTION (ALL ATOMS OF RESIDUE r SHARE THE VALUE; LIGAND COPY '
        'ATOMS 0.0)',
        'REMARK 265 OCCUPANCY COLUMN: CLUSTER WEIGHTED OCCUPANCY '
        '(FRACTION 0-1) FOR ALL ATOMS',
        'REMARK 265 FULL-PRECISION FRACTIONS: '
        f'cluster{cluster_id}_residues.csv',
    ])
    return remarks


def write_receptor_cluster_pdb(path, cluster_id, u, ref, align_sel_str,
                               receptor, copy_groups, entry, frac_row,
                               remark_lines, ligands=None, pbc=True):
    """Write receptor_cluster{C}.pdb (plan 28-04 Task 2 item 1).

    FULL receptor + the medoid ligand copy AT THE MEDOID FRAME, coordinates
    in the SAME aligned frame as the density grid:
    - random-access the medoid frame (``u.trajectory[medoid_true_frame]``
      with the ORIGINAL trajectory frame) and apply the SAME mass-weighted
      alignto as pass 1 — the extract_pocketrmsd_medoid_pdbs.py:262-278
      real-frame medoid-writer convention (no streaming-write complexity:
      frames are revisited AFTER the pass-2 loop);
    - v0.1.1 fix (plan 28-07): re-apply the pass-1 per-residue wrap
      (``ligands.wrap(compound='residues', center='com')``) so the written
      medoid copy sits in the SAME in-box PBC image pass 1 binned into
      (pre-v0.1.1 the raw aligned-frame image was written, which could
      leave the medoid copy up to one box vector away from the pocket its
      cluster represents — REMARK MEDOID_COM_DIST_A contradicted the
      written coordinates);
    - selection = receptor + medoid copy atoms (fp.py:3718 mode-PDB style);
    - B-factor column (``tempfactors`` attr — Pitfall 7; NEVER the
      deprecated b-factor alias): per-residue weighted contact fraction
      frac_row[r] shared by EVERY atom of receptor residue r; ligand-copy
      atoms keep 0.0;
    - occupancy column: occ_c for ALL atoms (user answers 6/9);
    - REMARK 265 stats block prepended IN PLACE (read-back + rewrite).

    Overwrites in place; never deletes. Returns ``path``.
    """
    # Seek the medoid's REAL trajectory frame and apply the SAME transform
    # as pass 1 (identical alignto select + weights) so the written
    # coordinates land in the SAME aligned frame as the density grid.
    u.trajectory[int(entry['medoid_true_frame'])]
    align.alignto(u, ref, select=align_sel_str, weights='mass')
    # v0.1.1: pass-1 image convention — pass 1 wraps every ligand copy
    # WHOLE into the box before binning, so the density grid, the stored
    # copy COMs and all medoid distances live in that in-box image: apply
    # the identical wrap so the WRITTEN medoid copy lands in the same
    # image its cluster numbers refer to (deterministic: same frame, same
    # align, same rigid-image wrap).
    if pbc and ligands is not None:
        ligands.wrap(compound='residues', center='com', box=u.dimensions)
    # fp.py:3718 pattern: receptor + the interacting (medoid) ligand copy.
    sel = receptor + copy_groups[int(entry['medoid_copy'])]
    # B-factor column: zeros for everything (ligand copy + any later-added
    # atoms), then the per-residue fraction for every receptor residue.
    sel.tempfactors = np.zeros(sel.n_atoms)
    for res, val in zip(receptor.residues, frac_row):
        res.atoms.tempfactors = np.full(res.atoms.n_atoms, float(val))
    # Occupancy column: occ_c for ALL atoms (0-1 fraction, user answer 9).
    sel.occupancies = np.full(sel.n_atoms, float(entry['occ']))
    with mda.Writer(path, n_atoms=sel.n_atoms) as w:
        w.write(sel)
    # REMARK 265 stats block: in-place prepend (no tempfile games).
    _prepend_remark_lines(path, remark_lines)
    logging.info('Wrote %s (%d atoms: full receptor + medoid copy %d at '
                 'true frame %d; B-factor = per-residue contact fraction, '
                 'occupancy = %.6f)', path, sel.n_atoms,
                 int(entry['medoid_copy']) + 1, int(entry['medoid_true_frame']),
                 float(entry['occ']))
    return path


def write_centroid_pdb(path, coords_A, occ, resid):
    """Write a one-atom HETATM cluster-centroid marker PDB.

    28-RESEARCH.md Example 4 (verified in-env): mda.Universe.empty(1, ...)
    + add_TopologyAttr(name/resname/resid/type/element/record_types/
    occupancies/tempfactors) + load_new(coords) + PDBWriter. The marker is
    a dummy C atom named CEN in residue CLU whose OCCUPANCY COLUMN carries
    the cluster's weighted occupancy (0-1; user answers 6b + 9) — a
    docking-box seed/target marker, NOT a physical atom.

    ``resid`` is the 90+c collision-avoidance rule (the caller passes
    90 + cluster_id): the centroid files are standalone one-atom markers,
    and a marker resid must never alias the LIGAND copies' local resids
    (receptor_end+1 .. receptor_end+num_ligands) when files are merged for
    visualization; see write_receptor_cluster_pdb callers for the warning
    that fires when 90+c > receptor_end.
    """
    cen = mda.Universe.empty(1, n_residues=1, atom_resindex=np.array([0]),
                             trajectory=True)
    cen.add_TopologyAttr('name', ['CEN'])
    cen.add_TopologyAttr('resname', ['CLU'])
    cen.add_TopologyAttr('resid', [int(resid)])
    cen.add_TopologyAttr('type', ['C'])
    cen.add_TopologyAttr('element', ['C'])
    cen.add_TopologyAttr('record_types', ['HETATM'])
    cen.add_TopologyAttr('occupancies', [float(occ)])
    cen.add_TopologyAttr('tempfactors', [0.0])
    cen.load_new(np.asarray(coords_A, dtype=np.float32)[None, None, :])
    with mda.Writer(path, n_atoms=1) as w:
        w.write(cen.atoms)
    logging.info('Wrote %s (HETATM CEN/CLU resid %d at cluster COM; '
                 'occupancy column = %.6f)', path, int(resid), float(occ))
    return path


def write_centroids_pdb(path, coords_A, occs, resids, remark_lines):
    """Write the COMBINED cluster_centroids.pdb (one HETATM per cluster).

    Same marker conventions as write_centroid_pdb but with K atoms in K
    one-atom residues (resname CLU, name CEN, element C, resids 90+c), one
    per retained cluster, occupancy column = occ_c per atom; REMARK lines
    (cluster id + occupancy per atom) prepended by the same in-place
    read-back + rewrite technique.
    """
    k = len(occs)
    if k == 0:
        raise ValueError('no clusters: nothing to write into the combined '
                         'centroid file')
    cen = mda.Universe.empty(k, n_residues=k,
                             atom_resindex=np.arange(k, dtype=np.int64),
                             trajectory=True)
    cen.add_TopologyAttr('name', ['CEN'] * k)
    cen.add_TopologyAttr('resname', ['CLU'] * k)
    cen.add_TopologyAttr('resid', [int(r) for r in resids])
    cen.add_TopologyAttr('type', ['C'] * k)
    cen.add_TopologyAttr('element', ['C'] * k)
    cen.add_TopologyAttr('record_types', ['HETATM'] * k)
    cen.add_TopologyAttr('occupancies', [float(o) for o in occs])
    cen.add_TopologyAttr('tempfactors', [0.0] * k)
    cen.load_new(np.asarray(coords_A, dtype=np.float32)[None, :, :])
    with mda.Writer(path, n_atoms=k) as w:
        w.write(cen.atoms)
    _prepend_remark_lines(path, remark_lines)
    logging.info('Wrote %s (%d HETATM centroid markers, one per retained '
                  'cluster)', path, k)
    return path


# ============================================================================
# COMBINED VISUALIZATION PDB (plan 28-08; gate 28-07 item b)
# ============================================================================
def combined_receptor_bfactors(fracs, occs):
    """Bound-normalized cross-cluster weighted mean B-factors (pure).

    Gate 28-07 item (b), user-clarified content: for each receptor residue r,

        b(r) = sum_c occ_c * frac_c(r) / sum_c occ_c

    the occupancy-weighted mean of the per-cluster weighted contact
    fractions, normalized by the TOTAL bound fraction (the bulk/unassigned
    remainder is excluded from the denominator — the map visualizes how the
    BOUND population distributes over the receptor surface). ``fracs`` holds
    one row per RETAINED cluster (shape (K, n_res)); ``occs`` the matching
    per-cluster weighted occupancies.

    Returns an (n_res,) float64 array. Raises ValueError on shape mismatch
    or a non-positive occupancy sum (no retained cluster with positive
    occupancy — unreachable for filter-retained clusters).
    """
    fracs = np.asarray(fracs, dtype=np.float64)
    occs = np.asarray(occs, dtype=np.float64)
    if fracs.ndim != 2:
        raise ValueError(f'fracs must be (K, n_res) (got {fracs.shape})')
    if occs.shape != (fracs.shape[0],):
        raise ValueError(f'occs must be (K,) matching fracs rows (got '
                         f'{occs.shape} vs {fracs.shape[0]})')
    if occs.shape[0] == 0:
        raise ValueError('no retained clusters: combined B-factors are '
                         'undefined')
    denom = float(occs.sum())
    if denom <= 0.0:
        raise ValueError('sum of cluster occupancies must be positive '
                         '(unreachable for retained clusters — report as '
                         'a bug)')
    weighted = (occs[:, np.newaxis] * fracs).sum(axis=0)
    return weighted / denom


def write_combined_selection_with_markers(path, receptor, ligand_copy_ag,
                                          bfactor_row, occ_total,
                                          marker_coords_A, marker_occs,
                                          marker_resids, box_dimensions):
    """Core combined-PDB writer: ATOM records + HETATM CLU markers (plan 28-08).

    Writes ONE PDB in a single Writer call via ``mda.Merge`` (verified probe,
    MDAnalysis 2.7.0): the receptor + ligand-copy AtomGroups keep their full
    topology attributes (chainIDs, segids, record_types ATOM) and the CLU
    markers are appended AFTER the ATOM records as HETATM lines, using the
    SAME marker conventions as cluster_centroids.pdb (name CEN, resname CLU,
    element/type C, occupancy column = occ_c, tempfactor 0.0, chainID 'X')
    with the marker resids 90+c. Overwrite-in-place path discipline; nothing
    deleted, no tempfiles.

    Column semantics (gate 28-07 item b, documented in the REMARK block
    built by build_combined_receptor_remarks):
    - receptor tempfactors: bfactor_row[r] shared by every atom of
      receptor residue r (the combined_receptor_bfactors map);
    - ligand-copy tempfactors: 0.0;
    - occupancy column: occ_total (sum_c occ_c, total bound fraction) for
      ALL receptor + ligand-copy atoms; occ_c per CLU marker.

    ``box_dimensions`` (A, (6,) box) sets the merged universe dimensions so
    CRYST1 carries the real current-frame box (same record as
    receptor_cluster{C}.pdb) instead of PDBWriter's unitary fallback.
    """
    bfactor_row = np.asarray(bfactor_row, dtype=np.float64)
    marker_occs = np.asarray(marker_occs, dtype=np.float64)
    marker_coords_A = np.asarray(marker_coords_A, dtype=np.float64)
    marker_resids = [int(r) for r in marker_resids]
    k = len(marker_occs)
    if marker_coords_A.shape != (k, 3):
        raise ValueError(f'marker_coords_A must be ({k}, 3) (got '
                         f'{marker_coords_A.shape})')
    if len(marker_resids) != k:
        raise ValueError('one resid required per marker')
    if k == 0:
        raise ValueError('no marker clusters: nothing to write')
    # CLU marker universe: K one-atom residues in ONE segment (segid 'X'),
    # chainID 'X' matching the standalone centroid-marker convention.
    # Attributes present in the PDB-parsed receptor (chainID/segid/resnum/
    # altLocs/icodes/formalcharges, plus record_types for the ATOM/HETATM
    # distinction) are attached EXPLICITLY so mda.Merge keeps them for the
    # receptor atoms too (Merge drops an attribute missing from ANY input).
    cen = mda.Universe.empty(k, n_residues=k, n_segments=1,
                             atom_resindex=np.arange(k, dtype=np.int64),
                             residue_segindex=np.zeros(k, dtype=np.int64),
                             trajectory=True)
    cen.add_TopologyAttr('name', ['CEN'] * k)
    cen.add_TopologyAttr('resname', ['CLU'] * k)
    cen.add_TopologyAttr('resid', marker_resids)
    cen.add_TopologyAttr('resnum', marker_resids)
    cen.add_TopologyAttr('type', ['C'] * k)
    cen.add_TopologyAttr('element', ['C'] * k)
    cen.add_TopologyAttr('record_types', ['HETATM'] * k)
    cen.add_TopologyAttr('occupancies', [float(o) for o in marker_occs])
    cen.add_TopologyAttr('tempfactors', [0.0] * k)
    cen.add_TopologyAttr('chainID', ['X'] * k)
    cen.add_TopologyAttr('segid', ['X'])
    cen.add_TopologyAttr('altLocs', [''] * k)
    cen.add_TopologyAttr('icodes', [''] * k)
    cen.add_TopologyAttr('formalcharges', np.zeros(k, dtype=np.int64))
    cen.load_new(marker_coords_A.astype(np.float32)[None, :, :])

    merged = mda.Merge(receptor, ligand_copy_ag, cen.atoms)
    n_res_rec = receptor.n_residues
    if len(bfactor_row) != n_res_rec:
        raise ValueError(f'bfactor_row must have one value per receptor '
                         f'residue (got {len(bfactor_row)} vs '
                         f'{n_res_rec})')
    # merged.residues iterates the receptor residues first: the zip stops
    # after n_res_rec, leaving the ligand copy AND the markers at 0.0.
    merged.atoms.tempfactors = 0.0
    for res, val in zip(merged.residues, bfactor_row):
        res.atoms.tempfactors = np.full(res.atoms.n_atoms, float(val))
    occ_arr = np.concatenate(
        [np.full(int(merged.atoms.n_atoms) - k, float(occ_total)),
         marker_occs])
    merged.atoms.occupancies = occ_arr
    if box_dimensions is not None:
        merged.dimensions = np.asarray(box_dimensions, dtype=np.float64)
    with mda.Writer(path, n_atoms=int(merged.atoms.n_atoms)) as w:
        w.write(merged.atoms)
    logging.info('Wrote %s (%d ATOM-record atoms: full receptor + dominant '
                 'medoid copy; %d HETATM CLU markers appended; occupancy '
                 'column = %.6f for ATOMs and occ_c per marker)', path,
                 int(merged.atoms.n_atoms) - k, k, float(occ_total))
    return path


def build_combined_receptor_remarks(cluster_records, dominant_entry):
    """REMARK 265 block for receptor_all_clusters.pdb (gate item b).

    Documents BOTH column formulas (the bound-normalized cross-cluster
    weighted mean B-factor map and the sum_c occ_c total-bound-fraction
    occupancy), the per-cluster occupancy list and the dominant medoid
    frame — the REMARK 265 stats-block family established in plan 28-04.
    """
    remarks = [
        'REMARK 265 SDF-RECEPTORS COMBINED VISUALIZATION PDB (PLAN 28-08; '
        'GATE 28-07 ITEM B)',
        'REMARK 265 CONTENT: FULL RECEPTOR AT THE DOMINANT CLUSTER MEDOID '
        'FRAME + THE',
        'REMARK 265 DOMINANT CLUSTER MEDOID LIGAND COPY (B-FACTOR 0.0) + '
        'ONE HETATM',
        'REMARK 265 CLU CENTROID MARKER PER RETAINED CLUSTER; '
        'VISUALIZATION ONLY, NOT A DOCKING INPUT',
        'REMARK 265 RECEPTOR B-FACTOR COLUMN = SUM_C OCC_C*FRAC_C(R) / '
        'SUM_C OCC_C',
        'REMARK 265 (BOUND-NORMALIZED CROSS-CLUSTER WEIGHTED MEAN OF THE '
        'PER-CLUSTER',
        'REMARK 265 WEIGHTED CONTACT FRACTIONS; FULL-PRECISION PER-CLUSTER '
        'VALUES: cluster{C}_residues.csv)',
        'REMARK 265 OCCUPANCY COLUMN (RECEPTOR + LIGAND COPY) = SUM_C '
        'OCC_C (TOTAL BOUND',
        'REMARK 265 FRACTION); CLU MARKER OCCUPANCY = OCC_C (IDENTICAL '
        'CONVENTION TO cluster_centroids.pdb)',
        f"REMARK 265 DOMINANT MEDOID FRAME = "
        f"{int(dominant_entry['medoid_true_frame'])} "
        '(0-BASED ORIGINAL TRAJECTORY FRAME)',
        f"REMARK 265 DOMINANT MEDOID LIGAND COPY = "
        f"{int(dominant_entry['medoid_copy']) + 1} "
        f"(OF CLUSTER {int(dominant_entry['id'])}; 1-BASED)",
    ]
    for entry in cluster_records:
        remarks.append(
            f"REMARK 265 CLUSTER {entry['id']}: OCCUPANCY "
            f"{entry['occ']:.6f} RESID {90 + entry['id']} COM_A "
            f"{float(entry['com_A'][0]):.3f} "
            f"{float(entry['com_A'][1]):.3f} "
            f"{float(entry['com_A'][2]):.3f}")
    return remarks


def write_combined_receptor_pdb(path, u, ref, align_sel_str, receptor,
                                copy_groups, dominant_entry, cluster_records,
                                fracs, remark_lines, ligands=None, pbc=True):
    """Write receptor_all_clusters.pdb (gate 28-07 item b; plan 28-08 Task 1).

    Revisits the DOMINANT cluster's medoid frame via the SAME revisit +
    mass-weighted alignto + per-residue wrap path as the
    receptor_cluster{C}.pdb writers (v0.1.1 PBC-image discipline: the
    written dominant medoid copy sits in the SAME in-box image pass 1
    binned into), then writes through the core
    write_combined_selection_with_markers (single mda.Merge Writer call:
    ATOM records then HETATM CLU markers) and prepends the REMARK 265
    documentation block in place (plan-04 discipline: read-back + rewrite,
    NO tempfile, nothing deleted).

    ``dominant_entry`` is cluster_records[0] (occupancy-desc renumbering in
    main section 9 guarantees id 1 = most-occupied cluster);
    ``cluster_records`` supplies every retained cluster's centroid marker
    (com_A/occ, resid 90+c) and the occupancy weights of the B-factor map.
    """
    occs = np.array([float(entry['occ']) for entry in cluster_records],
                    dtype=np.float64)
    bfactor_row = combined_receptor_bfactors(fracs[1:], occs)
    u.trajectory[int(dominant_entry['medoid_true_frame'])]
    align.alignto(u, ref, select=align_sel_str, weights='mass')
    if pbc and ligands is not None:
        ligands.wrap(compound='residues', center='com', box=u.dimensions)
    dims = (None if u.dimensions is None
            else np.asarray(u.dimensions, dtype=np.float64))
    write_combined_selection_with_markers(
        path, receptor, copy_groups[int(dominant_entry['medoid_copy'])],
        bfactor_row, float(occs.sum()),
        np.array([np.asarray(entry['com_A'], dtype=np.float64)
                  for entry in cluster_records], dtype=np.float64),
        occs.tolist(), [90 + entry['id'] for entry in cluster_records],
        dims)
    _prepend_remark_lines(path, remark_lines)
    logging.info('Wrote %s (combined visualization PDB: receptor at '
                 'dominant medoid frame %d + dominant medoid copy %d + %d '
                 'CLU markers)', path,
                 int(dominant_entry['medoid_true_frame']),
                 int(dominant_entry['medoid_copy']) + 1,
                 len(cluster_records))
    return path


# ============================================================================
# WITHIN-SITE CONFORMATIONAL ENSEMBLE (plan 28-08; gate 28-07 item c)
# ============================================================================
# Pinned 6-column per-cluster ensemble-reps CSV header — contract for
# downstream plans (28-09/28-10): do not rename columns.
RECEPTOR_CLUSTER_REPS_CSV_HEADER = (
    'rep_id,rep_frame,rep_ligand_copy,subcluster_weight,'
    'subcluster_weighted_occupancy,n_frames_in_subcluster')

# K-means conventions: 26.1.4 precedent (code/pocketrmsd_kmeans_lanes.py:274-278:
# k-means++ init, n_init=10, random_state=42 — "the sole RNG consumer"); the
# single plan-28-08 extension is the WEIGHTED fit (fit(X, sample_weight=...)).
ENSEMBLE_KMEANS_INIT = 'k-means++'
ENSEMBLE_KMEANS_N_INIT = 10
ENSEMBLE_KMEANS_RANDOM_STATE = 42
# Distance-tie tolerance for the rep selection (mirrors select_medoid's
# distance-tie group discipline, plan 28-03).
ENSEMBLE_REP_TIE_TOL = 1e-9


def ensemble_feature_residue_indices(frac_row,
                                     n_top=TOP_CONTACT_N_RESIDUES):
    """Feature residues of the within-site ensemble (pure; plan 28-08).

    The cluster's OWN top weighted-contact residues — the SAME ranking
    (fraction DESC, position ASC) already computed for
    top_contact_residues — RESTRICTED to frac > 0 and capped at ``n_top``
    (default 10): zero-fraction residues carry no cluster-specific contact
    signal and would only dilute the pocket-region feature space. If fewer
    than ``n_top`` residues have frac > 0, THOSE (fewer) are used — the
    caller logs the resulting feature-residue count and the params JSON
    records the list (documented adaptation, plan 28-08 Task 2 item 2).
    """
    frac_row = np.asarray(frac_row, dtype=np.float64)
    order = top_contact_resid_indices(frac_row, n_top=len(frac_row))
    positive = [int(j) for j in order if frac_row[j] > 0.0]
    return np.array(positive[:n_top], dtype=np.int64)


def weighted_kmeans_subclusters(X, frame_weights, frame_ids, n_reps):
    """Weighted k-means within-site conformational subclusters (pure).

    Gate 28-07 item (c): method A, WEIGHTED. ``X`` holds one feature row per
    UNIQUE frame assigned to one cluster (the CA coordinates of the
    cluster's own top-contact residues, frame-0-aligned); ``frame_weights``
    the per-frame SUM of the assigned copy weights (w_sel[frame] per copy
    assigned to this cluster — instances of the same frame collapse to one
    weighted sample, never one per copy); ``frame_ids`` the identifying
    SUBSET frame indices.

    sklearn fit with ``sample_weight=frame_weights`` (26.1.4 conventions:
    k-means++ init, n_init=10, random_state=42 — the sole RNG consumer;
    provenance: code/pocketrmsd_kmeans_lanes.py:274-278) so every subcluster
    center is the WEIGHTED mean of its member frames.

    k_eff = min(n_reps, n_frames) — the caller logs the clamp when it
    fires.

    Per subcluster the representative is the REAL frame minimizing the
    Euclidean distance to the subcluster center; ties (within
    ENSEMBLE_REP_TIE_TOL, the select_medoid distance-tie discipline) prefer
    the HIGHER frame weight, then the LOWER frame id (deterministic,
    plan-03 select_medoid mirror).

    Subclusters are numbered rep_id 1..k_eff by subcluster weight SUM
    DESCENDING, ties broken by the lower rep frame id then the lowest
    member frame id — so the rep ORDERING is stable even if sklearn
    permutes its internal labels across versions.

    Returns a dict {'k_eff', 'subclusters'} with, per subcluster: rep_id,
    center (np (n_features,)), member_indices (positions in the FULL
    frame_ids array, ascending), member_frame_ids, weight_sum, member_mean
    (the exact weighted member mean — the honest centers-vs-member-means
    cross-check of the 26.1.4-07 disclosure), rep_local (the rep's position
    in the FULL frame_ids array — the caller's subset-frame row), rep_frame_id,
    rep_weight, rep_dist (distance of the rep frame to the center).
    """
    X = np.asarray(X, dtype=np.float64)
    frame_weights = np.asarray(frame_weights, dtype=np.float64)
    frame_ids = np.asarray(frame_ids, dtype=np.int64)
    if X.ndim != 2:
        raise ValueError(f'X must be (n_frames, n_features) (got {X.shape})')
    n = int(X.shape[0])
    if frame_weights.shape != (n,) or frame_ids.shape != (n,):
        raise ValueError(f'frame_weights/frame_ids must be length {n}')
    if n == 0:
        raise ValueError('no frames assigned: the ensemble is undefined')
    if n_reps is None or int(n_reps) < 1:
        raise ValueError(f'n_reps must be >= 1 (got {n_reps})')
    if not np.all(np.isfinite(X)):
        raise ValueError('feature matrix contains non-finite values')
    if np.any(frame_weights < 0.0) or float(frame_weights.sum()) <= 0.0:
        raise ValueError('frame weights must be >= 0 with a positive sum')
    k_eff = min(int(n_reps), n)
    km = KMeans(n_clusters=k_eff, init=ENSEMBLE_KMEANS_INIT,
                n_init=ENSEMBLE_KMEANS_N_INIT,
                random_state=ENSEMBLE_KMEANS_RANDOM_STATE)
    labels = km.fit_predict(X, sample_weight=frame_weights)
    centers = km.cluster_centers_
    if labels.shape != (n,):
        raise ValueError(f'k-means returned {labels.shape} labels for {n} '
                         'frames (indexing bug)')
    subs = []
    for lbl0 in range(k_eff):
        members = np.flatnonzero(labels == lbl0)   # ascending local idx
        if members.size == 0:
            # Unreachable for a fitted k-means (sklearn relocates empty
            # centers); guarded anyway so bookkeeping can never go silent.
            logging.warning('Ensemble subcluster %d is EMPTY (skipped)',
                            lbl0)
            continue
        w_m = frame_weights[members]
        center = np.asarray(centers[lbl0], dtype=np.float64)
        d = np.linalg.norm(X[members] - center[np.newaxis, :], axis=1)
        d_min = float(d.min())
        cand = np.flatnonzero(d <= d_min + ENSEMBLE_REP_TIE_TOL)
        w_cand = w_m[cand]
        cand = cand[w_cand >= float(w_cand.max()) - 1e-12]
        ids_c = frame_ids[members[cand]]      # frame ids of the candidates
        order = np.lexsort((ids_c,))           # lowest frame id last-key-first
        pick = int(cand[order[0]])             # position WITHIN members
        rep_local = int(members[pick])          # position in the FULL arrays
        weight_sum = float(w_m.sum())
        member_mean = ((w_m[:, np.newaxis] * X[members]).sum(axis=0)
                       / weight_sum)
        subs.append({
            'label0': int(lbl0),
            'center': center,
            'member_indices': members,
            'member_frame_ids': frame_ids[members],
            'weight_sum': weight_sum,
            'member_mean': member_mean,
            'rep_local': rep_local,
            'rep_frame_id': int(frame_ids[rep_local]),
            'rep_weight': float(frame_weights[rep_local]),
            'rep_dist': float(d[pick]),
        })
    if not subs:
        raise ValueError('k-means produced no non-empty subclusters '
                          '(report as a bug)')
    subs.sort(key=lambda s: (-s['weight_sum'], s['rep_frame_id'],
                             int(s['member_frame_ids'][0])))
    for j, s in enumerate(subs, start=1):
        s['rep_id'] = j
    return {'k_eff': k_eff, 'subclusters': subs}


def select_rep_ligand_copy(coms_frame, cluster_com, box, copies_assigned):
    """Pick the ligand copy shown in a rep PDB (pure; plan 28-08 Task 2).

    Among the copies assigned to this cluster AT THE REP FRAME, the one
    whose stored heavy-atom COM is closest to the CLUSTER COM under the
    PBC-safe minimum-image convention on ``box`` (the AVERAGE box, the same
    convention as the select_medoid distances); ties at
    ENSEMBLE_REP_TIE_TOL resolve to the LOWER copy index (deterministic).

    ``coms_frame``: (n_copies, 3) stored COMs of the rep frame's copies;
    ``copies_assigned``: the assigned copy indices (0-based, ascending).

    Returns (copy_index, distance) with copy_index 0-BASED.
    """
    coms_frame = np.asarray(coms_frame, dtype=np.float64)
    cluster_com = np.asarray(cluster_com, dtype=np.float64)
    box = np.asarray(box, dtype=np.float64)
    copies = np.asarray(copies_assigned, dtype=np.int64)
    if coms_frame.ndim != 2 or coms_frame.shape[-1] != 3:
        raise ValueError(f'coms_frame must be (n_copies, 3) (got '
                         f'{coms_frame.shape})')
    if cluster_com.shape != (3,) or box.shape != (3,):
        raise ValueError('cluster_com and box must be 3-vectors')
    if np.any(box <= 0.0):
        raise ValueError(f'box lengths must be positive (got {box.tolist()})')
    if copies.ndim != 1 or copies.size == 0:
        raise ValueError('no ligand copies assigned at the rep frame')
    d = coms_frame[copies] - cluster_com[np.newaxis, :]
    d -= box[np.newaxis, :] * np.round(d / box[np.newaxis, :])
    dists = np.linalg.norm(d, axis=1)
    d_min = float(dists.min())
    cand = np.flatnonzero(dists <= d_min + ENSEMBLE_REP_TIE_TOL)
    # copies arrive ascending: the first tied candidate IS the lowest copy
    return int(copies[cand[0]]), float(dists[cand[0]])


def write_receptor_cluster_reps_csv(path, rep_records):
    """Write receptor_cluster{C}_reps.csv (plan 28-08 Task 2 item 3).

    One row per ensemble rep, in the rep_id order (subcluster weight desc,
    deterministic ties — see weighted_kmeans_subclusters). Column
    conventions (pinned header, contract for plans 28-09/28-10):

    - ``rep_id``: 1..k_eff in subcluster-weight-descending order;
    - ``rep_frame``: 0-BASED ORIGINAL trajectory frame of the rep (the
      ``u.trajectory[frame]`` value — same convention as ligand_clusters
      .csv medoid_frame);
    - ``rep_ligand_copy``: 1-BASED ligand copy in the rep PDB (fp.py
      mode-PDB LIGAND_ID convention, like ligand_clusters.csv
      medoid_ligand_copy);
    - ``subcluster_weight``: the subcluster frame-weight sum (Σ of its
      member per-unique-frame assigned-copy weight sums, w_sel units);
    - ``subcluster_weighted_occupancy``: that sum divided by
      w_sel.sum()*n_copies — the fp.py-consistent 0-1 instance-based
      fraction (WHAM-weighted for HREX, plain count fraction for uniform
      cMD weights); Σ_j over the file == the cluster's weighted occupancy
      in ligand_clusters.csv (exact partition);
    - ``n_frames_in_subcluster``: number of unique frames in the
      subcluster.

    Overwrites in place; never deletes.
    """
    with open(path, 'w') as f:
        f.write(RECEPTOR_CLUSTER_REPS_CSV_HEADER + '\n')
        for r in rep_records:
            f.write(f"{int(r['rep_id'])},"
                    f"{int(r['rep_frame'])},"
                    f"{int(r['rep_ligand_copy'])},"
                    f"{float(r['subcluster_weight']):.6f},"
                    f"{float(r['subcluster_weighted_occupancy']):.6f},"
                    f"{int(r['n_frames_in_subcluster'])}\n")
    logging.info('Wrote %s (%d ensemble reps)', path, len(rep_records))
    return path


def build_rep_remark_block(rep_entry, rec_resids, frac_row, cluster_id,
                           F_bulk_kJmol, rep_id, k_eff, subcluster_weight,
                           subcluster_weighted_occupancy,
                           n_frames_in_subcluster):
    """REMARK 265 stats block for one ensemble rep PDB (plan 28-08).

    Same REMARK 265 family and column semantics as the plan-28-04 cluster
    block (build_cluster_remark_block), emitting REP_* identities instead
    of MEDOID_*: this PDB shows the SUBCLUSTER representative real frame,
    not the whole-cluster density medoid (that one lives in
    receptor_cluster{C}.pdb). ``rep_entry`` carries the rep frame/copy in
    its medoid_* fields (the whole-cluster stats: occ, n_voxels, volume,
    Fmin, com_A, n_instances) so both the cluster context and the rep
    identity are machine-greppable; FULL-PRECISION fractions live in
    cluster{C}_residues.csv and the per-rep index in
    receptor_cluster{C}_reps.csv.
    """
    top_idx = top_contact_resid_indices(frac_row)
    tops = ' '.join(str(int(rec_resids[j])) for j in top_idx)
    remarks = [
        'REMARK 265 SDF-RECEPTORS WITHIN-CLUSTER ENSEMBLE REP PDB (PLAN '
        '28-08; GATE 28-07 ITEM C)',
        f'REMARK 265 ENSEMBLE REP: {int(rep_id)} OF {int(k_eff)} (CLUSTER '
        f'{int(cluster_id)}; K-EFF = MIN(--N_REPS, UNIQUE ASSIGNED FRAMES))',
        f"REMARK 265 REP_FRAME: {int(rep_entry['medoid_true_frame'])} "
        '(0-BASED ORIGINAL TRAJECTORY FRAME)',
        f"REMARK 265 REP_LIGAND_COPY: {int(rep_entry['medoid_copy']) + 1} "
        '(1-BASED)',
        f"REMARK 265 REP_LIGAND_COM_DIST_A: "
        f"{float(rep_entry['medoid_dist_A']):.6f}",
        f'REMARK 265 SUBCLUSTER_WEIGHT: {float(subcluster_weight):.6f}',
        'REMARK 265 SUBCLUSTER_WEIGHTED_OCCUPANCY: '
        f'{float(subcluster_weighted_occupancy):.6f}',
        f'REMARK 265 N_FRAMES_IN_SUBCLUSTER: {int(n_frames_in_subcluster)}',
        f'REMARK 265 CLUSTER_ID: {int(cluster_id)}',
        f"REMARK 265 CLUSTER_WEIGHTED_OCCUPANCY: "
        f"{float(rep_entry['occ']):.6f}",
        f"REMARK 265 N_VOXELS: {int(rep_entry['n_voxels'])}",
        f"REMARK 265 VOLUME_NM3: {float(rep_entry['volume_nm3']):.6f}",
        f"REMARK 265 FMIN_KJMOL: {float(rep_entry['Fmin']):.6f}",
    ]
    if F_bulk_kJmol is not None:
        remarks.append(f'REMARK 265 FBULK_KJMOL: {float(F_bulk_kJmol):.6f}')
    remarks.extend([
        f"REMARK 265 CLUSTER_COM_X_A: {float(rep_entry['com_A'][0]):.3f}",
        f"REMARK 265 CLUSTER_COM_Y_A: {float(rep_entry['com_A'][1]):.3f}",
        f"REMARK 265 CLUSTER_COM_Z_A: {float(rep_entry['com_A'][2]):.3f}",
        f"REMARK 265 N_INSTANCES: {int(rep_entry['n_instances'])}",
        f'REMARK 265 TOP_CONTACT_RESIDUES ({len(top_idx)}): {tops}',
        'REMARK 265 B-FACTOR COLUMN: PER-RESIDUE WEIGHTED CONTACT '
        'FRACTION OF THE CLUSTER (ALL ATOMS OF RESIDUE r SHARE THE VALUE; '
        'LIGAND COPY ATOMS 0.0)',
        'REMARK 265 OCCUPANCY COLUMN: CLUSTER WEIGHTED OCCUPANCY '
        '(FRACTION 0-1) FOR ALL ATOMS',
        'REMARK 265 FEATURE SPACE: CA COORDINATES OF THE CLUSTER TOP '
        'CONTACT RESIDUES (FRAC>0, FRAME-0-ALIGNED), WEIGHTED K-MEANS '
        '(KMEANS++/N_INIT=10/RANDOM_STATE=42)',
        'REMARK 265 FULL-PRECISION FRACTIONS: '
        f'cluster{int(cluster_id)}_residues.csv; REP INDEX: '
        f'receptor_cluster{int(cluster_id)}_reps.csv',
    ])
    return remarks


# ============================================================================
# MAIN (pass-1 pipeline = plan 28-02)
# ============================================================================
def _validate_selections(u, args, receptor_sel, ligand_sel, ligand_range):
    """Build and validate receptor/ligand AtomGroups against the topology.

    Validations (plan 28-01 Task 2 contract):
    - receptor selection is non-empty;
    - ligand copy (residue) count == --num_ligands (one resid per copy);
    - every ligand copy has the same atom count (warn + proceed if not);
    - receptor has usable masses (hard error if all zero/absent — pass-1
      alignment uses weights='mass').

    Returns (receptor, ligands) AtomGroups; raises ValueError on failure.
    """
    receptor = u.select_atoms(receptor_sel)
    if receptor.n_atoms == 0:
        raise ValueError(f'Receptor selection {receptor_sel!r} selected 0 '
                         f'atoms')
    ligands = u.select_atoms(ligand_sel)
    if ligands.n_atoms == 0:
        raise ValueError(f'Ligand selection {ligand_sel!r} selected 0 atoms')

    ligand_residues = ligands.residues
    if len(ligand_residues) != args.num_ligands:
        raise ValueError(f'Number of ligand copy residues '
                         f'({len(ligand_residues)}) does not match '
                         f'--num_ligands ({args.num_ligands})')
    copy_sizes = np.array([res.atoms.n_atoms for res in ligand_residues],
                          dtype=np.int64)
    atoms_per_copy = int(copy_sizes[0]) if copy_sizes.size else 0
    if np.unique(copy_sizes).size > 1:
        # Not fatal: proceed, but the density bookkeeping assumes equal copies
        logging.warning('Ligand copies have DIFFERING atom counts %s '
                        '(proceeding)', np.unique(copy_sizes).tolist())

    # Masses: needed by pass-1 per-frame alignto(..., weights='mass')
    # (w_sdf.py:282). Hard error with a clear message if all-zero/absent.
    try:
        receptor_masses = np.asarray(receptor.masses, dtype=np.float64)
    except Exception as exc:  # NoDataError/AttributeError -> clear message
        raise ValueError(f'Receptor masses are unavailable ({exc}); '
                         f'mass-weighted alignment in pass 1 requires them')
    if receptor_masses.size == 0 or not np.any(receptor_masses > 0.0):
        raise ValueError('Receptor masses are all zero/absent; pass-1 '
                         'weights="mass" alignment requires non-zero masses '
                         '(use a topology with elements/mass guessing)')

    ligand_first, ligand_last = ligand_range
    logging.info('Receptor: %d atoms in %d residues (selection %r)',
                 receptor.n_atoms, len(receptor.residues), receptor_sel)
    logging.info('Ligands: %d copies x %d atoms/copy (selection %r, resids '
                 '%d-%d)', len(ligand_residues), atoms_per_copy, ligand_sel,
                 ligand_first, ligand_last)
    return receptor, ligands


def main():
    """Entry point. Pass-1 pipeline (plans 28-01/02/03) + pass-2 streaming
    contacts and ALL cluster output writers (plan 28-04).

    Skeleton (plan 28-01): CLI/defaults/loader/selections validation with
    weights + subset indices prepared before anything heavy. Plan 28-02
    adds pass 1 on top: average-box pre-scan (subset), grid + memory guard,
    frame-0 alignment reference, aligned_receptor.pdb, then (Task 2) the
    WHAM-weighted histogram streaming loop, density/free-energy grids, DX
    writers, per-(frame,copy) COM storage and the params JSON. Plan 28-03
    wires the between-passes science core: segmentation (section 8) and
    instance assignment + occupancies + filters + medoids (section 9),
    logging the final cluster table. Plan 28-04 completes the tool in
    sections 10-11: pass-2 streaming contacts for the ASSIGNED instances
    (second read of the SAME subset with the SAME transform), per-residue
    INDICATOR-weighted contact contributions, ligand_clusters.csv, the
    per-cluster residue CSVs, the per-cluster receptor PDBs with B-factor
    residue contributions, the HETATM centroid marker PDBs and the finalized
    params JSON (written LAST). Plan 28-08 adds section 11.5 (the
    --combined_receptor visualization PDB, gate 28-07 item b) and section
    12 (the --n_reps within-site weighted k-means ensemble: rep PDBs +
    reps CSV + ensemble provenance, gate item c).
    """
    args = parse_args()
    try:
        # -- 1. Output dir + logging ------------------------------------
        # ALL outputs under -o (mkdir -p; never delete anything; overwrite
        # in place on re-runs). Fixes w_sdf.py CWD-only output quirk
        # (28-RESEARCH.md Pitfall 11).
        os.makedirs(args.output_dir, exist_ok=True)
        log_path = resolve_log_path(args.log_file, args.output_dir)
        setup_logging(log_path, args.quiet)
        logging.info('Tool: %s', TOOL_VERSION_STRING)
        logging.info('Output directory: %s', os.path.abspath(args.output_dir))
        logging.info('Log file: %s', os.path.abspath(log_path))
        for name, value in sorted(vars(args).items()):
            logging.info('arg %-22s = %s', name, value)

        # -- 2. Selections + Universe + topology validation --------------
        receptor_start, receptor_end = parse_residue_range(args.receptor_range)
        receptor_sel, ligand_sel, ligand_range = build_selection_strings(
            receptor_start, receptor_end, args.num_ligands)
        logging.info('Receptor range: resid %d-%d -> selection %r',
                     receptor_start, receptor_end, receptor_sel)
        logging.info('Ligand copies: %d contiguous resids %d-%d (one resid '
                     'per copy)', args.num_ligands, ligand_range[0],
                     ligand_range[1])

        logging.info('Loading Universe: topology=%s trajectory=%s',
                     args.topology, args.trajectory)
        u = mda.Universe(args.topology, args.trajectory)

        # Frame count + frame-0 box logging ONLY here (the full average-box
        # pre-scan belongs to pass 1 in plan 28-02; w_sdf.py:260-265 pattern
        # deferred, not dropped).
        n_frames = len(u.trajectory)
        logging.info('Trajectory: %d frames', n_frames)
        frame0_dims = u.trajectory[0].dimensions
        if frame0_dims is None:
            logging.warning('Frame 0 has no box dimensions')
        else:
            logging.info('Frame-0 box dimensions: %s (lengths %s A)',
                         np.asarray(frame0_dims).tolist(),
                         np.asarray(frame0_dims)[:3].tolist())

        receptor, ligands = _validate_selections(u, args, receptor_sel,
                                                  ligand_sel, ligand_range)

        # -- 3. Weights (validated BEFORE anything heavy; Pitfall 5) -----
        # Length contract is against the FULL trajectory frame count;
        # MDAnalysis loads n_frames from the XTC index without iterating.
        weights = load_weights(args.weights, n_frames)

        # Frame subsetting (wrapper-friendly). Pass 1 (plan 28-02) consumes
        # the SAME indices + w_sel prepared here. The concrete bounds below
        # are ALSO the pass-1 iteration slice: MDAnalysis 2.7 slicing
        # u.trajectory[start:stop:stride] yields exactly `indices` in order,
        # so the streaming pass stays in lockstep with w_sel.
        have_subset = (args.start is not None or args.stop is not None
                       or args.stride is not None)
        # Well-defined-slice guards (plan 28-02 Rule 2): MDAnalysis slicing
        # needs explicit non-negative bounds; a negative --start would
        # silently wrap w_sel indices (Python negative indexing) instead of
        # failing, and --stop beyond n_frames would enumerate absent frames.
        if args.start is not None and args.start < 0:
            raise ValueError(f'--start ({args.start}) must be >= 0')
        if args.stop is not None and args.stop < 0:
            raise ValueError(f'--stop ({args.stop}) must be >= 0')
        if args.stride is not None and args.stride < 1:
            raise ValueError(f'--stride ({args.stride}) must be >= 1')
        start_eff = args.start if args.start else 0
        stop_eff = (args.stop if args.stop is not None else n_frames)
        stride_eff = args.stride if args.stride else 1
        if stop_eff > n_frames:
            logging.info('--stop %s exceeds n_frames %d: clamping the '
                         'selection to %d', args.stop, n_frames, n_frames)
            stop_eff = n_frames
        indices = list(range(start_eff, stop_eff, stride_eff))
        if have_subset:
            if not indices:
                raise ValueError(f'Frame selection (start={args.start}, '
                                 f'stop={args.stop}, stride={args.stride}) '
                                 f'is empty for {n_frames} frames')
            w_sel = weights[indices]
            if w_sel.sum() <= 0.0:
                raise ValueError('Weights of the selected frames sum to '
                                 'zero/negative; cannot renormalize')
            # Renormalize over the SELECTION (log this explicitly)
            w_sel = w_sel / w_sel.sum()
            logging.info('Frame subsetting: %d frames selected '
                         '(start=%s stop=%s stride=%s); weights RENORMALIZED '
                         'over the selection: sum=%.6f', len(indices),
                         args.start, args.stop, args.stride,
                         float(w_sel.sum()))
        else:
            if not indices:
                raise ValueError(f'Empty trajectory: {n_frames} frames')
            w_sel = weights
            logging.info('No frame subsetting: using all %d frames '
                         '(w_sel == full-trajectory weights)', n_frames)
        n_subset = len(indices)

        # -- 4. Pass 1 front half (plan 28-02 Task 1) --------------------
        # Subset iteration: MDAnalysis 2.7 slicing of the prepared subset
        # (plan-01 indices -> start_eff/stop_eff/stride_eff slice); the
        # average box, grid, memory guard and frame-0 reference are all
        # settled BEFORE the heavy per-frame streaming loop.
        logging.info('Pass 1 will iterate %d subset frames '
                     '(trajectory slice %d:%d:%d of %d frames)', n_subset,
                     start_eff, stop_eff, stride_eff, n_frames)

        # Average-box pre-scan (w_sdf.py:260-265 adapted to the SUBSET and
        # extended with a box-variability diagnostic).
        t_prescan = time.perf_counter()
        box_sum = np.zeros(3, dtype=np.float64)      # w_sdf.py:261
        box_min = np.full(3, np.inf, dtype=np.float64)
        box_max = np.full(3, -np.inf, dtype=np.float64)
        n_prescan = 0
        for _ts in u.trajectory[start_eff:stop_eff:stride_eff]:
            dims = _ts.dimensions
            if dims is None:
                raise ValueError(f'Frame {_ts.frame} has no box dimensions; '
                                 'the density grid requires a boxed '
                                 '(orthorhombic) trajectory')
            box = np.asarray(dims, dtype=np.float64)[:3]
            if not np.all(box > 0.0):
                raise ValueError(f'Frame {_ts.frame} has non-positive box '
                                 f'lengths {box.tolist()}')
            box_sum += box                            # w_sdf.py:263
            np.minimum(box_min, box, out=box_min)
            np.maximum(box_max, box, out=box_max)
            n_prescan += 1
        if n_prescan != n_subset:
            raise ValueError(f'Pre-scan iterated {n_prescan} frames but '
                             f'{n_subset} were selected (slice/bounds '
                             f'mismatch)')
        avg_box = box_sum / n_prescan                 # w_sdf.py:264
        t_prescan_s = time.perf_counter() - t_prescan
        logging.info('Pre-scan of %d subset frames: avg box %.3f x %.3f x '
                     '%.3f A (min %s, max %s; %.2f s)', n_prescan,
                     float(avg_box[0]), float(avg_box[1]), float(avg_box[2]),
                     np.round(box_min, 3).tolist(),
                     np.round(box_max, 3).tolist(), t_prescan_s)
        rel_dev = np.maximum((avg_box - box_min) / avg_box,
                             (box_max - avg_box) / avg_box)
        max_dev = float(rel_dev.max())
        if max_dev > 0.01:
            logging.warning('Box lengths deviate up to %.2f%% from the '
                            'average across the subset (> 1%%): fractional '
                            'binning uses per-frame boxes while the grid '
                            'spans the average box — far-field voxels near '
                            'faces carry an inherited approximation '
                            '(28-RESEARCH.md Pitfall 4)', 100.0 * max_dev)
        else:
            logging.info('Box variability across subset: max %.3f%% from '
                         'average (within the 1%% diagnostic threshold)',
                         100.0 * max_dev)

        # Grid setup (w_sdf.py:268-269): spacing nm -> Angstrom, then
        # ceil(avg_box / spacing). Memory guard runs BEFORE the streaming
        # loop (plan-01 check_grid_memory; 28-RESEARCH.md Pitfall 8).
        spacing_A = args.grid_spacing * 10.0          # nm -> A (w_sdf.py:268)
        grid_counts = np.ceil(avg_box / spacing_A).astype(int)  # w_sdf.py:269
        logging.info('Grid setup: %d x %d x %d voxels '
                     '(ceil(avg_box / %.3f A); w_sdf.py:268-269)',
                     int(grid_counts[0]), int(grid_counts[1]),
                     int(grid_counts[2]), spacing_A)
        check_grid_memory(*grid_counts)

        # Frame-0 alignment reference (w_sdf.py:250-254): ref = u.copy() with
        # the frame-0 receptor alignment positions copied in (user answer 4:
        # frame-0 reference; 26.1.4-proven behavior; memory trivial for
        # these dried systems). alignto reads only the select atoms of the
        # reference, so setting exactly the alignment selection is
        # equivalent to w_sdf.py:253 (which copies the whole receptor).
        u.trajectory[0]
        ref = u.copy()
        align_sel_str = (f'resid {receptor_start}-{receptor_end} and '
                         f'{args.align_select}')
        ref.select_atoms(align_sel_str).positions = \
            u.select_atoms(align_sel_str).positions
        n_align_ref = ref.select_atoms(align_sel_str).n_atoms
        logging.info('Set up frame-0 alignment reference (u.copy(); '
                     'selection %r = %d atoms)', align_sel_str, n_align_ref)

        # Write aligned_receptor.pdb: mass-weighted alignto of the frame-0
        # coordinates to the frame-0 reference, then write the receptor
        # AtomGroup (w_sdf.py:96-101 write_pdb + w_sdf.py:257-258
        # convention).
        align.alignto(u, ref, select=align_sel_str, weights='mass')
        aligned_receptor_pdb = os.path.join(args.output_dir,
                                            'aligned_receptor.pdb')
        with mda.Writer(aligned_receptor_pdb, receptor.n_atoms) as w:
            w.write(receptor)
        logging.info('Wrote %s (%d receptor atoms; frame 0; mass-weighted '
                     'alignment %r)', aligned_receptor_pdb, receptor.n_atoms,
                     align_sel_str)

        # Pass-1 accumulators (plan 28-02 Task 1 item 6):
        # - weighted 3D histogram on avg-box grid (w_sdf.py:270)
        # - per-(frame,copy) heavy-atom ligand COMs for the plan 03/04
        #   cluster assignment substrate (research Pattern 1: 30,008 x 20 x 3
        #   float64 ~= 14.4 MB — trivial)
        # - unweighted receptor coordinate accumulator for --avg_pdb
        histogram = np.zeros(tuple(int(c) for c in grid_counts),
                             dtype=np.float64)
        coms = np.zeros((n_subset, args.num_ligands, 3), dtype=np.float64)
        # Per-frame boxes (plan 28-03): pass 1 bins with the CURRENT frame's
        # box (w_sdf.py:298 fractional convention), so the plan-03 instance
        # assignment must re-bin the stored COMs with the SAME box — store
        # the per-subset-frame box lengths alongside the COMs (tiny array).
        boxes = np.zeros((n_subset, 3), dtype=np.float64)
        receptor_coord_sum = (np.zeros((receptor.n_atoms, 3),
                                        dtype=np.float64)
                               if args.avg_pdb else None)
        # Per-copy residue AtomGroups + heavy-atom sub-selections for COM
        # computation AFTER wrap (utils.py:168-201 compute_ligand_com
        # 'not name H*' precedent; heavy-atom COM matches the plan-03
        # assignment convention).
        copy_groups = [res.atoms for res in ligands.residues]
        copy_heavy = []
        for grp in copy_groups:
            heavy = grp.select_atoms('not name H*')
            if heavy.n_atoms == 0:
                logging.warning('Ligand copy resid %d has no heavy atoms '
                                '("not name H*" filter empty); falling back '
                                'to ALL atoms for its COM',
                                int(grp.resids[0]))
                heavy = grp
            copy_heavy.append(heavy)
        logging.info('Pre-extracted %d per-copy AtomGroups (%d ligand atoms '
                     'total); heavy atoms per copy: %d..%d',
                     len(copy_heavy), ligands.n_atoms,
                     min(g.n_atoms for g in copy_heavy),
                     max(g.n_atoms for g in copy_heavy))

        # -- 5. Pass-1 streaming loop (plan 28-02 Task 2) ---------------
        # w_sdf.py:276-306 adapted with the 28-RESEARCH.md fixes:
        # per-residue wrap replaces the per-atom PBC wrap (Pitfall 2);
        # np.bincount replaces the slow scatter-add accumulation
        # ("Don't Hand-Roll"); face-clip diagnostics quantify the inherited
        # average-box approximation (Pitfall 4); weights are the
        # renormalized subset weights w_sel (Pitfall 5).
        logging.info('Starting pass-1 weighted histogram loop over %d '
                     'subset frames (grid %d x %d x %d, %d ligand atoms)',
                     n_subset, int(grid_counts[0]), int(grid_counts[1]),
                     int(grid_counts[2]), ligands.n_atoms)
        if not args.pbc:
            logging.info('PBC treatment disabled (--no-pbc): raw aligned '
                         'ligand positions are histogrammed WITHOUT '
                         'per-residue wrapping (w_sdf.py:247-248 '
                         'convention)')
        # C-contiguous flat VIEW of the histogram: bincount adds into the
        # view in place, so `histogram` accumulates without a reshaping copy.
        hist_flat = histogram.reshape(-1)
        clipped_weight_sum = 0.0   # Pitfall-4 weighted face-clip accumulator
        total_volume = 0.0         # w_sdf.py:277
        i = 0                      # subset position (lockstep with w_sel)
        t_loop = time.perf_counter()
        for _ts in u.trajectory[start_eff:stop_eff:stride_eff]:
            # Align the receptor to the frame-0 reference (w_sdf.py:282);
            # mass weighting as pinned by plan 28-01.
            align.alignto(u, ref, select=align_sel_str, weights='mass')
            # PBC handling (28-RESEARCH.md Pitfall 2 fix, replaces
            # w_sdf.py:287): wrap each ligand COPY (residue) as a RIGID
            # unit into the box — a copy straddling a face is never torn
            # into mirrored fragments.
            if args.pbc:
                ligands.wrap(compound='residues', center='com',
                             box=u.dimensions)
            pos = ligands.positions    # (n_lig_atoms, 3) Angstrom
            box = np.asarray(u.dimensions, dtype=np.float64)[:3]
            # Face-clip diagnostic (Pitfall 4): atoms whose raw post-
            # alignment (post-wrap), pre-clip coordinates fall outside
            # [0, box) on any axis are clipped into edge voxels by the
            # binning below (inherited w_sdf approximation — documented
            # diagnostic, not a gate).
            n_outside = int(np.any((pos < 0.0) | (pos >= box),
                                   axis=1).sum())
            if n_outside:
                clipped_weight_sum += (w_sel[i] * n_outside /
                                        ligands.n_atoms)
            # Store this frame's box for the plan-03 assignment (the SAME
            # box the atoms below were binned with; see
            # bin_positions_to_voxel).
            boxes[i] = box
            # Fractional binning on the per-frame box (w_sdf.py:295-302)
            # and weighted bincount accumulation (research "Don't
            # Hand-Roll" — replaces the w_sdf.py:302 scatter-add; w_sel
            # is pre-normalized by the loader/subset renormalization).
            # Plan 28-03: binning moved into the SHARED helper
            # bin_positions_to_voxel so the pass-03 COM assignment uses
            # the verbatim same clip/floor convention (deterministic
            # assignments; Pitfall-4 clip inherited).
            bins = bin_positions_to_voxel(pos, box, grid_counts)
            flat = np.ravel_multi_index((bins[:, 0], bins[:, 1],
                                         bins[:, 2]),
                                        tuple(int(c) for c in grid_counts))
            hist_flat += (np.bincount(flat, minlength=int(hist_flat.size))
                          * w_sel[i])
            # Per-copy heavy-atom COMs AFTER wrap (each copy whole) — the
            # plan 03/04 cluster-assignment substrate (research Pattern 1:
            # 30,008 x 20 x 3 float64 ~= 14.4 MB, trivial).
            for k, heavy in enumerate(copy_heavy):
                coms[i, k] = heavy.center_of_mass()
            # Unweighted receptor coordinate accumulator (--avg_pdb only).
            if receptor_coord_sum is not None:
                receptor_coord_sum += receptor.positions
            total_volume += float(box.prod()) * w_sel[i]   # w_sdf.py:304
            i += 1
            if n_subset >= 1000 and i % 1000 == 0:
                logging.info('  pass-1 progress: %d / %d subset frames',
                             i, n_subset)
        if i != n_subset:
            raise ValueError(f'Pass-1 loop iterated {i} frames but '
                             f'{n_subset} were selected (slice/bounds '
                             f'mismatch)')
        t_loop_s = time.perf_counter() - t_loop
        total_volume /= w_sel.sum()   # weighted average volume, A^3 (w_sdf.py:305)
        logging.info('Pass-1 streaming loop done: %d frames in %.2f s; '
                     'weighted average box volume %.2f A^3', i, t_loop_s,
                     total_volume)

        # Face-clip diagnostics at pass end (Pitfall 4): weighted atom
        # fraction clipped into face voxels + whole-copy COM instances
        # falling outside the average-box grid volume (compared against the
        # grid the density is defined on; with --no-pbc this captures
        # far-field alignment shift).
        face_clip_atom_fraction = clipped_weight_sum / w_sel.sum()
        com_outside = np.any((coms < 0.0) | (coms >= avg_box), axis=2)
        n_com_outside = int(com_outside.sum())
        n_com_total = int(com_outside.size)
        com_outside_fraction = (n_com_outside / n_com_total
                                if n_com_total else 0.0)
        logging.info('Face-clip weight fraction (Pitfall 4 diagnostic): '
                     '%.6e of ligand-atom weight lies outside [0, per-frame '
                     'box) pre-clip; heavy-atom COMs outside the avg-box '
                     'grid volume: %d of %d instances (%.6e)',
                     float(face_clip_atom_fraction), n_com_outside,
                     n_com_total, com_outside_fraction)

        # -- 6. Density normalization + single smoothing + free energy ----
        # Density normalization (w_sdf.py:308-315 verbatim adaptation):
        # density = histogram / (total instance weight * voxel volume) so
        # that sum(density) * bin_volume == 1 (probability density, A^-3).
        bin_volume = total_volume / float(np.prod(grid_counts))
        density = histogram / (w_sel.sum() * ligands.n_atoms * bin_volume)
        density_integral = float(density.sum() * bin_volume)
        logging.info('Voxel volume %.4f A^3 (%d voxels); density integral '
                     'check: %.10f', bin_volume, int(histogram.size),
                     density_integral)
        if abs(density_integral - 1.0) < 1e-6:
            logging.info('Density normalized successfully')
        else:
            logging.error('Density normalization failed: integral %.10f '
                          '!= 1.0', density_integral)
            raise ValueError(f'Density normalization failed: integral '
                             f'{density_integral:.10f} != 1.0')

        # Gaussian smoothing ONCE, of the DENSITY only (w_sdf.py:318-322).
        # The second smoothing of the free-energy grid (w_sdf.py:336-338) is
        # deliberately NOT ported: re-smoothing the nonlinear -kT ln map is
        # not equivalent to any single physical sigma (28-RESEARCH.md
        # Pitfall 3). sigma is converted to GRID units (w_sdf.py:319).
        sigma_grid = None
        if args.gaussian_sigma > 0:
            sigma_grid = args.gaussian_sigma * 10.0 / spacing_A
            density = gaussian_filter(density, sigma=sigma_grid,
                                      mode='wrap')
            density /= density.sum() * bin_volume       # w_sdf.py:321
            logging.info('Applied Gaussian smoothing ONCE to the density: '
                         'sigma_grid = %.4f voxels (sigma %.3f nm / spacing '
                         '%.3f A, mode=wrap); renormalized integral %.10f',
                         float(sigma_grid), args.gaussian_sigma, spacing_A,
                         float(density.sum() * bin_volume))
        else:
            logging.info('Gaussian smoothing disabled (sigma = 0): density '
                         'written unsmoothed')

        # Grid free energy (w_sdf.py:328-344 with the single-smoothing fix):
        # F = -kT ln(density), kJ/mol, NaN where density == 0 (comparison-
        # safe for the plan-03 thresholding: NaN fails any <= threshold),
        # minimum shifted to EXACTLY 0.
        if args.temperature <= 0:
            raise ValueError(f'Temperature must be positive (got '
                             f'{args.temperature} K)')
        kT = R_GAS * args.temperature
        with np.errstate(divide='ignore', invalid='ignore'):
            free_energy = -kT * np.log(density)   # density==0 -> +inf
        free_energy[density == 0.0] = np.nan      # w_sdf.py:335
        if not np.any(np.isfinite(free_energy)):
            raise ValueError('Free-energy grid is all-NaN (density is zero '
                             'everywhere): cannot min-shift')
        n_nan_F = int(np.isnan(free_energy).sum())
        min_free_energy = float(np.nanmin(free_energy))  # w_sdf.py:340
        free_energy -= min_free_energy            # minimum now exactly 0
        logging.info('Grid free energy: F = -kT ln(density), kT = %.6f '
                     'kJ/mol at %.1f K; %d NaN voxels (empty density); '
                     'minimum shifted by %.6f kJ/mol to exactly 0',
                     float(kT), args.temperature, n_nan_F, min_free_energy)

        # -- 7. Pass-1 outputs ---------------------------------------------
        density_dx_path = os.path.join(args.output_dir, 'density.dx')
        write_dx_file(density_dx_path, density, avg_box, grid_counts)
        if args.calc_grid_free_energy:
            free_energy_dx_path = os.path.join(args.output_dir,
                                               'free_energy.dx')
            write_dx_file(free_energy_dx_path, free_energy, avg_box,
                          grid_counts)
            logging.info('free_energy.dx written (normalized comparison '
                         'scale, kJ/mol, min = 0 — user answer 10)')
        else:
            free_energy_dx_path = None
            logging.info('free_energy.dx not requested '
                         '(--no_grid_free_energy)')

        # Optional averaged receptor PDB (w_sdf.py:103-109 compute_avg_coords
        # + w_sdf.py:359-363 port): UNWEIGHTED mean of the aligned receptor
        # positions over the analyzed subset frames, with a REMARK
        # documenting the averaging.
        avg_pdb_path = None
        if args.avg_pdb:
            avg_coords = receptor_coord_sum / n_subset
            avg_pdb_path = os.path.join(args.output_dir,
                                        'avg_receptor.pdb')
            # Write through an AtomGroup.copy() so the live Universe frame
            # coordinates are never mutated (pass 2 re-streams raw frames).
            rec_for_avg = receptor.copy()
            rec_for_avg.positions = avg_coords
            with mda.Writer(avg_pdb_path, rec_for_avg.n_atoms) as w:
                w.write(rec_for_avg)
            # Prepend the REMARK by overwriting the file in place (read +
            # rewrite; no temp files, nothing deleted).
            with open(avg_pdb_path, 'r') as f:
                pdb_body = f.read()
            remark = (f'REMARK 100 unweighted mean of aligned receptor '
                      f'positions ({n_subset} subset frames, post-alignto; '
                      f'sdf_receptors pass 1)\n')
            with open(avg_pdb_path, 'w') as f:
                f.write(remark)
                f.write(pdb_body)
            logging.info('Wrote %s (unweighted mean of %d aligned subset '
                         'frames; REMARK documents provenance)',
                         avg_pdb_path, n_subset)

        # Params/provenance JSON: extend the plan-01 scaffold with the
        # pass-1 facts (plan 28-02). density/F/coms are NOT serialized —
        # plans 28-03/28-04 consume them in memory between passes (same
        # invocation, by design).
        t_pass1_total = time.perf_counter() - t_prescan
        extra = {
            'pass1': {
                'n_subset_frames': n_subset,
                'subset': {
                    'requested_start': args.start,
                    'requested_stop': args.stop,
                    'requested_stride': args.stride,
                    'effective_start': start_eff,
                    'effective_stop': stop_eff,
                    'effective_stride': stride_eff,
                    'n_frames_total': n_frames,
                    'has_subset': bool(have_subset),
                    'weights_renormalized_over_selection': bool(have_subset),
                    'w_sel_sum': float(w_sel.sum()),
                },
                'weights_source': (os.path.abspath(args.weights)
                                   if args.weights else 'uniform'),
                'avg_box_A': [float(v) for v in avg_box],
                'box_min_A': [float(v) for v in box_min],
                'box_max_A': [float(v) for v in box_max],
                'grid_counts': [int(c) for c in grid_counts],
                'grid_spacing_A': float(spacing_A),
                'bin_volume_A3': float(bin_volume),
                'weighted_avg_box_volume_A3': float(total_volume),
                'sigma_grid_voxels': (float(sigma_grid)
                                      if sigma_grid is not None else None),
                'kT_kJmol': float(kT),
                'density_integral': float(density.sum() * bin_volume),
                'density_min_per_A3': float(density.min()),
                'density_max_per_A3': float(density.max()),
                'free_energy_nan_count': n_nan_F,
                'free_energy_shift_kJmol': min_free_energy,
                'face_clip_diagnostics': {
                    'weighted_atom_fraction':
                        float(face_clip_atom_fraction),
                    'com_instances_outside_avg_box': n_com_outside,
                    'n_com_instances_total': n_com_total,
                    'com_instance_fraction': float(com_outside_fraction),
                },
                'timings_s': {
                    'prescan': round(t_prescan_s, 3),
                    'pass1_loop': round(t_loop_s, 3),
                    'pass1_total': round(t_pass1_total, 3),
                },
            },
        }
        # The params/provenance JSON is written LAST (plan 28-04 Task 2 item
        # 3): the base scaffold + pass1 block stay in memory here and get
        # EXTENDED with the segmentation/pass-2/cluster sections in main
        # section 11, after every output file has been written.

        # -- 8. Between-passes segmentation (plan 28-03) -------------------
        # Threshold the free-energy grid, label 26-connected voxel clusters
        # and compute per-cluster stats + diagnostics (research Pattern 1:
        # segmentation runs BETWEEN the passes, in memory, in the SAME
        # invocation — density/free_energy/coms/w_sel/indices all stay in
        # scope; no .npy serialization by design). segment_density is PURE
        # (no I/O): every log line below comes from main().
        t_seg = time.perf_counter()
        seg = segment_density(density, free_energy, spacing_A,
                              args.threshold_mode, args.fkbt, kT,
                              args.min_voxels, max_clusters=args.max_clusters)
        t_seg_s = time.perf_counter() - t_seg
        logging.info('Segmentation: F_bulk = nanmedian(F) = %.6f kJ/mol; '
                    'F_min = %.6f kJ/mol', seg['F_bulk'], seg['F_min'])
        logging.info('Segmentation: mask = F <= %.6f kJ/mol (mode %r, '
                    'fkbt=%.3f, kT=%.6f) -> %d of %d voxels above threshold '
                    '(mask fraction %.6f)', seg['threshold_kJmol'],
                    args.threshold_mode, args.fkbt, float(kT),
                    seg['mask_count'], int(free_energy.size),
                    seg['mask_fraction'])
        logging.info('Segmentation: 26-connectivity ndimage.label -> n_raw '
                    '= %d raw clusters; %d pass min_voxels=%d (%.2f s)',
                    seg['n_raw'], seg['n_pass_min_voxels'], args.min_voxels,
                    t_seg_s)
        for warn_msg in seg['warnings']:
            logging.warning('Segmentation warning: %s', warn_msg)
        if seg['n_raw'] == 0:
            logging.warning('Segmentation: NO voxels above the threshold — '
                            'no clusters at all (all sampled density lies '
                            'within N*kBT of the bulk level)')

        # -- 9. Assignment + occupancies + filters + medoids (plan 28-03) --
        # Research Pattern 2 + 3 + Open Question 2 wiring: every per-cluster
        # instance record below comes from the PURE functions
        # (assign_instances / compute_occupancies / select_medoid); all
        # logging lives here in main().
        # Pitfall 9, pre/post counts: n_raw -> voxel-passing -> occ-
        # passing -> (optional) max_clusters-capped, logged at each stage.
        records = seg['records']
        voxel_pass = [r for r in records if r['passes_min_voxels']]
        n_drop_vox = len(records) - len(voxel_pass)
        logging.info('Cluster voxel filter (min_voxels=%d): %d of %d raw '
                     'clusters retained, %d speckle clusters DROPPED '
                     '(pre-filter n_raw=%d -> %d)',
                     args.min_voxels, len(voxel_pass), len(records),
                     n_drop_vox, seg['n_raw'], len(voxel_pass))
        if not voxel_pass:
            logging.warning('All %d raw clusters were dropped by the '
                            'min_voxels=%d filter — nothing to assign',
                            seg['n_raw'], args.min_voxels)
        if seg['n_raw'] and not voxel_pass:
            drop_sizes = sorted(r['n_voxels'] for r in records)
            logging.info('Dropped voxel counts (min..max): %d..%d',
                         drop_sizes[0], drop_sizes[-1])

        retained_labels = [r['label'] for r in voxel_pass]
        assignment, inst_counts = assign_instances(
            coms, boxes, seg['labels'], retained_labels)
        logging.info('Instance assignment: %d COM instances binned with '
                     'their pass-1 per-frame boxes; %d of %d assigned into '
                     'the %d voxel-passing clusters (rest = bulk/'
                     'unassigned)',
                     assignment.size,
                     int(np.count_nonzero(assignment)), assignment.size,
                     len(retained_labels))
        occ, n_instances, occ_total = compute_occupancies(
            assignment, w_sel, args.num_ligands)
        logging.info('Weighted occupancies (fp.py instance-based '
                     'normalization): sum_c occ_c = %.6f -> remainder '
                     '%.6f = bulk/unassigned instances', occ_total,
                     1.0 - occ_total)
        if occ_total > 1.0 + 1e-9:
            # Structurally impossible (each instance counted once) — if it
            # ever fires there is a bookkeeping bug upstream.
            logging.warning('sum_c occ_c = %.9f exceeds 1 (report as a '
                            'bug)', occ_total)

        # Occupancy filter (min_occ, fp.py:81 DEFAULT_MIN_OCC value for
        # cross-tool consistency): drop occ < min_occ, log each dropped
        # cluster's id/n_voxels/occ.
        occ_pass = []
        for r in voxel_pass:
            occ_r = occ.get(r['label'], 0.0)
            if occ_r >= args.min_occ:
                occ_pass.append(r)
            else:
                logging.info('Cluster %d DROPPED by occupancy filter: '
                             'occ=%.6e < min_occ=%.6e (n_voxels=%d)',
                             r['label'], occ_r, args.min_occ, r['n_voxels'])
        logging.info('Occupancy filter (min_occ=%e): %d of %d voxel-'
                     'passing clusters retained (counts %d -> %d -> %d)',
                     args.min_occ, len(occ_pass), len(voxel_pass),
                     seg['n_raw'], len(voxel_pass), len(occ_pass))
        if voxel_pass and not occ_pass:
            logging.warning('All %d voxel-passing clusters were dropped by '
                            'the min_occ=%e filter — no retained pockets '
                            '(raise --fkbt to deepen the threshold or lower '
                            '--min_occ)', len(voxel_pass), args.min_occ)

        # Optional cap (occupancy desc), then renumber retained clusters
        # 1..K by occupancy desc (deterministic tie-break: raw label asc).
        if args.max_clusters is not None and args.max_clusters < 1:
            raise ValueError(f'--max_clusters must be >= 1 (got '
                             f'{args.max_clusters})')
        occ_pass.sort(key=lambda r: (-occ[r['label']], r['label']))
        if args.max_clusters is not None and len(occ_pass) > args.max_clusters:
            for r in occ_pass[args.max_clusters:]:
                logging.info('Cluster %d DROPPED by max_clusters cap (%d '
                             'kept): occ=%.6e n_voxels=%d', r['label'],
                             args.max_clusters, occ[r['label']],
                             r['n_voxels'])
            occ_pass = occ_pass[:args.max_clusters]

        # In-memory final cluster records (renumbered 1..K by occupancy
        # desc, raw_label kept) — THE plan-28-04 WRITER substrate: the
        # CSV/PDB writers will consume exactly this list (nothing is
        # serialized to disk in this plan, by design).
        bin_volume_nm3 = bin_volume / 1000.0
        cluster_records = []
        for new_id, r in enumerate(occ_pass, start=1):
            cluster_records.append({
                'id': new_id,
                'raw_label': r['label'],
                'occ': occ[r['label']],
                'n_voxels': r['n_voxels'],
                'volume_nm3': r['n_voxels'] * bin_volume_nm3,
                'mass': r['mass'],
                'com_A': r['com_A'],
                'geo_centroid_A': r['geo_centroid_A'],
                'Fmin': r['Fmin'],
                'n_instances': n_instances.get(r['label'], 0),
            })

        # Medoids per retained cluster (rep_selection, deterministic,
        # PBC-safe min-image on the AVERAGE box; low-weight medoid warning
        # logged inside select_medoid, non-gating).
        if cluster_records:
            logging.info('Final cluster table (%d retained clusters, '
                         'renumbered by occupancy desc; volume_nm3 = '
                         'n_voxels * bin_volume / 1000):',
                         len(cluster_records))
            t_med = time.perf_counter()
            for entry in cluster_records:
                lab = entry['raw_label']
                inst = np.argwhere(assignment == lab)   # sorted (i, k)
                coms_i = coms[inst[:, 0], inst[:, 1]]
                w_i = w_sel[inst[:, 0]]
                med_sub, med_copy, med_dist, med_w = select_medoid(
                    coms_i, w_i, entry['com_A'], avg_box,
                    rep_selection=args.rep_selection,
                    frames_i=inst[:, 0], copies_i=inst[:, 1])
                med_true_frame = indices[med_sub]
                entry['medoid_frame_subset_idx'] = med_sub
                entry['medoid_true_frame'] = med_true_frame
                entry['medoid_copy'] = med_copy
                entry['medoid_dist_A'] = med_dist
                entry['medoid_weight'] = med_w
                logging.info('Cluster %2d: occ=%.6e n_voxels=%6d '
                             'volume_nm3=%.4f com_A=[%7.3f, %7.3f, %7.3f] '
                             'Fmin=%.4f kJ/mol medoid frame=%d (subset %d) '
                             'copy=%d dist=%.3f A weight=%.6e '
                             'n_instances=%d (raw_label=%d)',
                             entry['id'], entry['occ'], entry['n_voxels'],
                             entry['volume_nm3'], entry['com_A'][0],
                             entry['com_A'][1], entry['com_A'][2],
                             entry['Fmin'], med_true_frame, med_sub,
                             med_copy, med_dist, med_w,
                             entry['n_instances'], lab)
            logging.info('Medoid selection done for %d clusters in %.2f s '
                         '(rep_selection=%r)', len(cluster_records),
                         time.perf_counter() - t_med,
                         args.rep_selection)
        else:
            logging.warning('FINAL RESULT: 0 retained clusters (see the '
                            'filter lines above for exactly which filter '
                            'dropped each candidate)')

        # -- 10. Pass-2 streaming contacts + cluster CSV writers (28-04) ----
        # Second read of the SAME subset with the SAME per-frame transform
        # (28-RESEARCH.md Pattern 1; fp.py:2818 streaming contact-loop
        # precedent): per-residue weighted contact contributions are
        # accumulated ONLY for (frame, copy) instances assigned to a
        # retained cluster — unassigned bulk copies skip capped_distance
        # entirely (bounded pass-2 cost; plan success criterion).
        t_pass2 = time.perf_counter()
        n_rec_res = len(receptor.residues)
        rec_resids = np.array([int(res.resid) for res in receptor.residues],
                              dtype=np.int64)
        rec_resnames = [str(res.resname) for res in receptor.residues]
        # Receptor heavy-atom group (the plan-28-04 pinned selection is
        # 'resid r0-r1 and not name H*'; `receptor` is ALREADY resid
        # r0-r1, so sub-selecting within it is the identical selection).
        receptor_heavy = receptor.select_atoms('not name H*')
        if receptor_heavy.n_atoms == 0:
            raise ValueError('Receptor selection has no heavy atoms '
                              '("not name H*"): contact contributions '
                              'cannot be computed')
        # Per-atom receptor residue-index map aligned with
        # receptor_heavy.positions ordering (fp.py:2735
        # receptor_atom_to_res pattern).
        resid_to_index = {int(res.resid): j
                          for j, res in enumerate(receptor.residues)}
        receptor_heavy_residx = np.array(
            [resid_to_index[int(r)] for r in receptor_heavy.resids],
            dtype=np.int64)
        logging.info('Pass-2 contact setup: %d receptor heavy atoms -> %d '
                     'receptor residues (fp.py:2735 atom->residue map '
                     'pattern)', receptor_heavy.n_atoms, n_rec_res)
        K = len(cluster_records)
        # contrib[c, r]: accumulated INDICATOR weight (28-RESEARCH.md Q4:
        # NEVER pair counts — pair-counts bias long/many-atom ligands) that
        # receptor residue r is within --cutoff of an assigned instance of
        # cluster c. Row 0 unused (cluster ids are 1..K).
        contrib = np.zeros((K + 1, n_rec_res), dtype=np.float64)
        # Per-cluster TOTAL ASSIGNED WEIGHT (denominator of the contact
        # fractions: every assigned instance counts, contacted or not).
        cluster_total_weight = np.zeros(K + 1, dtype=np.float64)
        n_assigned_instances = 0
        if K:
            # raw-label -> renumbered-id lookup: instances assigned to
            # labels dropped by the occupancy filter or cap map to 0 and
            # are (correctly) skipped below.
            raw_to_id = np.zeros(int(seg['n_raw']) + 1, dtype=np.int64)
            for entry in cluster_records:
                raw_to_id[entry['raw_label']] = entry['id']
            assignment_id = raw_to_id[assignment]
            n_assigned_instances = int(np.count_nonzero(assignment_id))
            logging.info('Pass 2: %d of %d (frame, copy) instances are '
                         'assigned to the %d retained clusters (%.2f%%); '
                         'capped_distance is computed for ASSIGNED '
                         'instances only', n_assigned_instances,
                         assignment_id.size, K,
                         100.0 * n_assigned_instances / assignment_id.size)
            i = 0
            for _ts in u.trajectory[start_eff:stop_eff:stride_eff]:
                if np.any(assignment_id[i]):
                    # SAME per-frame transform as pass 1 (plan 28-04 Task 1
                    # item 2): identical alignto select + weights, then the
                    # identical per-residue wrap so the copy is whole and
                    # in-box exactly as its density was binned.
                    align.alignto(u, ref, select=align_sel_str,
                                  weights='mass')
                    if args.pbc:
                        ligands.wrap(compound='residues', center='com',
                                     box=u.dimensions)
                    for k in range(args.num_ligands):
                        c = int(assignment_id[i, k])
                        if c == 0:
                            continue   # bulk/unassigned copy: no contacts
                        # fp.py:2834-2835 VERBATIM pattern (PBC-aware
                        # capped contacts at --cutoff, default 4.5 A).
                        pairs, _ = capped_distance(
                            receptor_heavy.positions,
                            copy_heavy[k].positions,
                            args.cutoff, box=u.dimensions)
                        if len(pairs) > 0:
                            # INDICATOR weighting (research Q4): the residue
                            # set (unique) contributes w_sel[i] ONCE per
                            # assigned instance, not once per atom pair.
                            contacted = np.unique(
                                receptor_heavy_residx[pairs[:, 0]])
                            contrib[c, contacted] += w_sel[i]
                        # Every assigned instance counts toward the
                        # cluster's total weight (contacted or not):
                        # frac[c, r] = P(residue r contacts the ligand |
                        # ligand in cluster c) (research Q4).
                        cluster_total_weight[c] += w_sel[i]
                i += 1
                if n_subset >= 1000 and i % 1000 == 0:
                    logging.info('  pass-2 progress: %d / %d subset frames',
                                 i, n_subset)
            if i != n_subset:
                raise ValueError(f'Pass-2 loop iterated {i} frames but '
                                 f'{n_subset} were selected (slice/bounds '
                                 f'mismatch)')
        t_pass2_s = time.perf_counter() - t_pass2
        logging.info('Pass-2 streaming contact loop done in %.2f s (%d '
                     'assigned instances; indicator weighting at %.2f A)',
                     t_pass2_s, n_assigned_instances, args.cutoff)

        # Per-residue weighted contact fractions in [0,1] (research Q4):
        # frac[c, r] = contrib[c, r] / cluster_total_weight[c].
        fracs = np.zeros_like(contrib)
        for entry in cluster_records:
            c = entry['id']
            total_weight_c = float(cluster_total_weight[c])
            if total_weight_c <= 0.0:
                # Defensive (plan 28-04 Task 1 item 3): cannot happen for
                # clusters retained under min_occ > 0 (occ_c > 0 requires at
                # least one positively-weighted assigned instance) — a
                # clear error beats silent NaN fractions.
                raise ValueError(f'Cluster {c} has zero total assigned '
                                 f'weight: contact fractions are undefined '
                                 f'(unreachable for retained clusters — '
                                 f'report as a bug)')
            fracs[c] = contrib[c] / total_weight_c
        if cluster_records:
            # Machine-greppable top-residue lines (plan-28-07/08 anchors)
            for entry in cluster_records:
                c = entry['id']
                top_idx = top_contact_resid_indices(fracs[c])
                tops = ' '.join(str(int(rec_resids[j])) for j in top_idx)
                logging.info('Cluster %d top-%d contact residues (fraction '
                             'desc): %s', c, len(top_idx), tops)

        # ligand_clusters.csv — the pinned 18-column cluster-statistics
        # datafile (user verbatim contract output #2). Density-mass
        # fraction denominator: the density grid mass that segmentation
        # consumed (post-smoothing, integral-1 density).
        clusters_csv_path = os.path.join(args.output_dir,
                                         'ligand_clusters.csv')
        total_density_mass = float(density.sum())
        write_ligand_clusters_csv(clusters_csv_path, cluster_records,
                                  seg['F_bulk'], total_density_mass,
                                  rec_resids, fracs)

        # Per-cluster full-precision residue contribution side files
        # (ALL receptor residues; Pitfall-6 quantization fix).
        for entry in cluster_records:
            res_csv_path = os.path.join(
                args.output_dir, f'cluster{entry["id"]}_residues.csv')
            write_cluster_residues_csv(res_csv_path, rec_resids,
                                       rec_resnames, fracs[entry['id']])
            logging.info('Wrote %s (%d receptor residues; full list, '
                         'fraction desc)', res_csv_path, n_rec_res)

        # -- 11. Cluster PDB writers + params finalization (plan 28-04) ------
        # PDB outputs are written AFTER the pass-2 loop by REVISITING the
        # medoid frames via random access (no streaming-write complexity;
        # plan 28-04 Task 2 item 1): per-cluster receptor_cluster{C}.pdb,
        # per-cluster HETATM centroid markers and the combined overview
        # markers; the params/provenance JSON is finalized LAST (after all
        # outputs; plan 28-04 Task 2 item 3).
        centroid_coords = []
        centroid_occs = []
        centroid_resids = []
        for entry in cluster_records:
            c = entry['id']
            remarks = build_cluster_remark_block(entry, rec_resids,
                                                 fracs[c], c,
                                                 F_bulk_kJmol=seg['F_bulk'])
            rec_pdb_path = os.path.join(args.output_dir,
                                        f'receptor_cluster{c}.pdb')
            write_receptor_cluster_pdb(rec_pdb_path, c, u, ref, align_sel_str,
                                       receptor, copy_groups, entry,
                                       fracs[c], remarks,
                                       ligands=ligands, pbc=args.pbc)
            # Centroid marker resid: the 90+c collision-avoidance rule
            # (research Q5) — 90+c stays clear of the ascending resid
            # sequence for realistic K; warn when it would enter the local
            # LIGAND-COPY resid space (receptor_end+1 .. +num_ligands),
            # where a merged/visualization view could alias it.
            if 90 + c > receptor_end:
                logging.warning('Centroid marker resid %d (= 90 + cluster '
                                '%d) is beyond the receptor resid range end '
                                '%d: it may collide with the local ligand-'
                                'copy resids (%d-%d) when files are merged '
                                'for visualization (non-gating)',
                                90 + c, c, receptor_end, ligand_range[0],
                                ligand_range[1])
            cen_path = os.path.join(args.output_dir,
                                    f'cluster{c}_centroid.pdb')
            write_centroid_pdb(cen_path, entry['com_A'], entry['occ'],
                               90 + c)
            centroid_coords.append(np.asarray(entry['com_A'],
                                               dtype=np.float64))
            centroid_occs.append(float(entry['occ']))
            centroid_resids.append(90 + c)

        if cluster_records:
            # Combined overview: one HETATM marker per retained cluster,
            # cluster id + occupancy in prepended REMARK lines.
            combined_remarks = [
                'REMARK 265 SDF-RECEPTORS CLUSTER CENTROID MARKERS: ONE '
                'HETATM PER RETAINED CLUSTER (OCCUPANCY COLUMN = CLUSTER '
                'WEIGHTED OCCUPANCY)',
            ]
            for entry in cluster_records:
                combined_remarks.append(
                    f"REMARK 265 CLUSTER {entry['id']}: "
                    f"OCCUPANCY {entry['occ']:.6f} RESID "
                    f"{90 + entry['id']} COM_A "
                    f"{float(entry['com_A'][0]):.3f} "
                    f"{float(entry['com_A'][1]):.3f} "
                    f"{float(entry['com_A'][2]):.3f}")
            centroids_path = os.path.join(args.output_dir,
                                          'cluster_centroids.pdb')
            write_centroids_pdb(centroids_path,
                                np.array(centroid_coords, dtype=np.float64),
                                centroid_occs, centroid_resids,
                                combined_remarks)

        # Combined visualization PDB (plan 28-08; gate 28-07 item b): full
        # receptor at the DOMINANT cluster's medoid frame + the dominant
        # cluster's medoid ligand copy + one HETATM CLU centroid marker per
        # retained cluster. VISUALIZATION ONLY — not a docking input.
        combined_pdb_path = None
        if args.combined_receptor:
            if cluster_records:
                # occupancy-desc renumbering guarantees cluster_records[0]
                # IS the dominant (most-occupied) cluster
                dominant_entry = cluster_records[0]
                combined_pdb_path = os.path.join(args.output_dir,
                                                 'receptor_all_clusters.pdb')
                combined_rec_remarks = build_combined_receptor_remarks(
                    cluster_records, dominant_entry)
                write_combined_receptor_pdb(
                    combined_pdb_path, u, ref, align_sel_str, receptor,
                    copy_groups, dominant_entry, cluster_records, fracs,
                    combined_rec_remarks, ligands=ligands, pbc=args.pbc)
            else:
                logging.warning('--combined_receptor given but 0 retained '
                                'clusters: receptor_all_clusters.pdb NOT '
                                'written')

        # -- 12. Within-site conformational ensemble (plan 28-08; gate c) --
        # Per retained cluster: weighted k-means (method A, WEIGHTED) on the
        # pocket-region CA coordinates of the cluster's OWN top contact
        # residues at its UNIQUE ASSIGNED FRAMES (union over copies; frame
        # weight = the sum of that frame's assigned-copy weights), in the
        # frame-0-aligned frame via the SAME alignto(weights='mass') as
        # passes 1/2 (random-access revisits). Reuses the stored
        # per-cluster assignment in memory. --n_reps 0 disables (the
        # single-medoid receptor_cluster{C}.pdb behavior only).
        ensemble_by_cluster = {}
        if args.n_reps:
            if args.n_reps < 0:
                raise ValueError(f'--n_reps must be >= 0 (got '
                                 f'{args.n_reps})')
            if cluster_records:
                t_ens = time.perf_counter()
                denom_inst = float(w_sel.sum()) * int(args.num_ligands)
                logging.info('Within-site ensemble extraction (--n_reps '
                             '%d) over %d retained clusters (weighted '
                             'k-means: %s init, n_init=%d, '
                             'random_state=%d, sample_weight = per-unique-'
                             'frame assigned-copy weight sums)', args.n_reps,
                             len(cluster_records), ENSEMBLE_KMEANS_INIT,
                             ENSEMBLE_KMEANS_N_INIT,
                             ENSEMBLE_KMEANS_RANDOM_STATE)
                for entry in cluster_records:
                    lab = entry['raw_label']
                    c = entry['id']
                    inst = np.argwhere(assignment == lab)  # (M, 2) sorted
                    # Unique assigned frames (union over copies) + their
                    # frame weights (Σ w_sel[i] over assigned copies).
                    frame_ids = np.unique(inst[:, 0])
                    frame_weights = np.bincount(
                        inst[:, 0], weights=w_sel[inst[:, 0]],
                        minlength=n_subset)[frame_ids]
                    n_uniq = int(frame_ids.size)
                    k_eff = min(int(args.n_reps), n_uniq)
                    if k_eff < args.n_reps:
                        logging.warning('Ensemble clamp for cluster %d: '
                                        'only %d unique assigned frames < '
                                        'n_reps=%d -> k_eff=%d', c, n_uniq,
                                        args.n_reps, k_eff)
                    # Feature residues: the cluster's OWN top-10 contact
                    # residues restricted to frac > 0 (documented in
                    # ensemble_feature_residue_indices).
                    feature_res_idx = ensemble_feature_residue_indices(
                        fracs[c])
                    if feature_res_idx.size == 0:
                        # Non-gating edge case (a retained cluster with
                        # zero contacted residues has no pocket-region
                        # feature space): skip loudly, record in params.
                        logging.warning('Ensemble SKIPPED for cluster %d: '
                                        'no positive-contact residues -> '
                                        'no feature space', c)
                        continue
                    # CA feature AtomGroup in the FIXED feature order.
                    ca_atom_ix = []
                    for j in feature_res_idx:
                        ca = receptor.residues[int(j)].atoms.select_atoms(
                            'name CA')
                        if ca.n_atoms != 1:
                            raise ValueError(
                                f'receptor residue {rec_resids[int(j)]} '
                                f'has {ca.n_atoms} CA atoms (feature '
                                'space requires exactly one CA per '
                                'residue)')
                        ca_atom_ix.append(int(ca.atoms.ix[0]))
                    feature_ag = u.atoms[np.array(ca_atom_ix,
                                                  dtype=np.int64)]
                    # Feature matrix: one aligned row per unique frame
                    # (random access + the SAME alignto as pass 1).
                    X = np.empty((n_uniq, feature_ag.n_atoms * 3),
                                 dtype=np.float64)
                    t_feat = time.perf_counter()
                    for row, i in enumerate(frame_ids):
                        u.trajectory[int(indices[int(i)])]
                        align.alignto(u, ref, select=align_sel_str,
                                      weights='mass')
                        X[row] = feature_ag.positions.ravel()
                    t_feat_s = time.perf_counter() - t_feat
                    # Weighted k-means subclusters (pure function).
                    ens = weighted_kmeans_subclusters(X, frame_weights,
                                                      frame_ids, k_eff)
                    # Per subcluster: rep-frame copy + rep PDB + index row.
                    rep_rows = []
                    for sc in ens['subclusters']:
                        # sc['rep_local'] is the rep's POSITION within the
                        # frame_ids array (weighted_kmeans_subclusters
                        # contract) — it is NOT itself a subset frame id.
                        # Dereference through frame_ids before indexing the
                        # subset-frame-keyed arrays (coms/assignment/
                        # indices). Using the position directly maps the
                        # rep to some EARLIER trajectory frame whenever the
                        # cluster's unique assigned frames are not the
                        # first n_uniq contiguous subset frames, which bit
                        # the full 10-system demo as 'no ligand copies
                        # assigned at the rep frame' (lig4 alone escaped:
                        # its dominant cluster covers EVERY subset frame,
                        # so position == subset id there).
                        i_rep = int(frame_ids[int(sc['rep_local'])])
                        rep_true_frame = int(indices[i_rep])
                        rep_copy, rep_copy_dist = select_rep_ligand_copy(
                            coms[i_rep], entry['com_A'], avg_box,
                            np.flatnonzero(assignment[i_rep] == lab))
                        rep_entry = dict(entry)
                        rep_entry['medoid_true_frame'] = rep_true_frame
                        rep_entry['medoid_copy'] = int(rep_copy)
                        rep_entry['medoid_dist_A'] = float(rep_copy_dist)
                        sub_occ = float(sc['weight_sum']) / denom_inst
                        rep_id = int(sc['rep_id'])
                        rep_rows.append({
                            'rep_id': rep_id,
                            'rep_frame': rep_true_frame,
                            'rep_ligand_copy': int(rep_copy) + 1,
                            'subcluster_weight': float(sc['weight_sum']),
                            'subcluster_weighted_occupancy': sub_occ,
                            'n_frames_in_subcluster':
                                int(sc['member_frame_ids'].size),
                        })
                        rep_remarks = build_rep_remark_block(
                            rep_entry, rec_resids, fracs[c], c,
                            F_bulk_kJmol=seg['F_bulk'], rep_id=rep_id,
                            k_eff=ens['k_eff'],
                            subcluster_weight=sc['weight_sum'],
                            subcluster_weighted_occupancy=sub_occ,
                            n_frames_in_subcluster=int(
                                sc['member_frame_ids'].size))
                        rep_pdb_path = os.path.join(
                            args.output_dir,
                            f'receptor_cluster{c}_rep{rep_id}.pdb')
                        write_receptor_cluster_pdb(
                            rep_pdb_path, c, u, ref, align_sel_str, receptor,
                            copy_groups, rep_entry, fracs[c], rep_remarks,
                            ligands=ligands, pbc=args.pbc)
                    reps_csv_path = os.path.join(
                        args.output_dir, f'receptor_cluster{c}_reps.csv')
                    write_receptor_cluster_reps_csv(reps_csv_path, rep_rows)
                    # Occupancy partition guard: Σ subcluster weighted
                    # occupancies == the cluster occupancy by construction
                    # (the subclusters partition the assigned frames); a
                    # violation means a bookkeeping bug upstream.
                    sub_occ_sum = float(sum(
                        r['subcluster_weighted_occupancy']
                        for r in rep_rows))
                    if abs(sub_occ_sum - float(entry['occ'])) > 1e-9:
                        raise ValueError(
                            f'cluster {c}: Σ subcluster weighted '
                            f'occupancies {sub_occ_sum:.12f} != cluster '
                            f'occupancy {entry["occ"]:.12f} (ensemble '
                            'partition bug — report as a bug)')
                    logging.info('Ensemble cluster %d: %d unique frames, '
                                 '%d feature residues (CA), k_eff=%d '
                                 '(n_reps=%d), features %.1f s; reps '
                                 '(rep_id/frames/occ): %s; Σ subcluster occ '
                                 '%.9f == occ %.9f', c, n_uniq,
                                 int(feature_res_idx.size), ens['k_eff'],
                                 args.n_reps, t_feat_s,
                                 ', '.join(
                                     f"{r['rep_id']}/"
                                     f"{r['n_frames_in_subcluster']}/"
                                     f"{r['subcluster_weighted_occupancy']:.4f}"
                                     for r in rep_rows),
                                 sub_occ_sum, float(entry['occ']))
                    ensemble_by_cluster[c] = {
                        'n_reps_requested': int(args.n_reps),
                        'k_eff': int(ens['k_eff']),
                        'n_unique_assigned_frames': n_uniq,
                        'feature_residues': [int(rec_resids[j])
                                             for j in feature_res_idx],
                        'subcluster_weighted_occupancy_sum': sub_occ_sum,
                        'reps': [dict(r) for r in rep_rows],
                    }
                missing = ([entry['id'] for entry in cluster_records
                           if entry['id'] not in ensemble_by_cluster])
                if missing:
                    logging.warning('Ensemble skipped for clusters %s '
                                    '(no positive-contact residues)', missing)
                logging.info('Within-site ensemble extraction done in '
                             '%.2f s', time.perf_counter() - t_ens)
            else:
                logging.warning('--n_reps %d given but 0 retained clusters: '
                               'ensemble stage skipped', args.n_reps)

        # Params/provenance JSON, finalized and written LAST (after ALL
        # outputs): plans 01-03 content (base scaffold + pass1 block) plus
        # the plan-28-04 segmentation/pass-2/cluster sections. Cutoff,
        # rep_selection and the tool version are carried by the base
        # scaffold (params.params.cutoff_A, params.params.rep_selection,
        # tool.version_string).
        extra['segmentation'] = {
            'threshold_mode': args.threshold_mode,
            'fkbt': args.fkbt,
            'threshold_kJmol': float(seg['threshold_kJmol']),
            'F_bulk_kJmol': float(seg['F_bulk']),
            'F_min_kJmol': float(seg['F_min']),
            'mask_count': int(seg['mask_count']),
            'mask_fraction': float(seg['mask_fraction']),
            'bulk_merge_warning': bool(seg['bulk_merge_warning']),
            'warnings': list(seg['warnings']),
        }
        extra['pass2'] = {
            'n_assigned_instances': int(n_assigned_instances),
            'n_instances_total': int(assignment.size),
            'total_assigned_weight':
                float(cluster_total_weight[1:].sum()) if K else 0.0,
            'n_receptor_residues': int(n_rec_res),
            'n_receptor_heavy_atoms': int(receptor_heavy.n_atoms),
            'contact_cutoff_A': float(args.cutoff),
            'indicator_weighting': True,
            'elapsed_s': round(t_pass2_s, 3),
        }
        extra['n_clusters'] = {
            'raw': int(seg['n_raw']),
            'pass_min_voxels': int(seg['n_pass_min_voxels']),
            'retained': int(K),
            'dropped_by_filter': int(seg['n_raw']) - int(K),
        }
        extra['clusters'] = [
            {
                'id': entry['id'],
                'raw_label': int(entry['raw_label']),
                'occ': float(entry['occ']),
                'n_voxels': int(entry['n_voxels']),
                'volume_nm3': float(entry['volume_nm3']),
                'density_mass': float(entry['mass']),
                'com_A': [float(v) for v in entry['com_A']],
                'geo_centroid_A': [float(v) for v in entry['geo_centroid_A']],
                'Fmin_kJmol': float(entry['Fmin']),
                'n_instances': int(entry['n_instances']),
                'medoid_frame': int(entry['medoid_true_frame']),
                'medoid_frame_subset_idx': int(entry['medoid_frame_subset_idx']),
                'medoid_ligand_copy': int(entry['medoid_copy']) + 1,
                'medoid_com_dist_A': float(entry['medoid_dist_A']),
                'medoid_weight': float(entry['medoid_weight']),
                'centroid_marker_resid': 90 + entry['id'],
                'ensemble': ensemble_by_cluster.get(entry['id']),
                'output_files': {
                    'receptor_pdb': f'receptor_cluster{entry["id"]}.pdb',
                    'centroid_pdb': f'cluster{entry["id"]}_centroid.pdb',
                    'residues_csv': f'cluster{entry["id"]}_residues.csv',
                },
            }
            for entry in cluster_records
        ]
        # Plan 28-08 provenance: the ensemble conventions + per-cluster
        # results (k_eff, feature residues, rep index) and the combined
        # visualization PDB record.
        extra['ensemble'] = {
            'enabled': bool(args.n_reps),
            'n_reps': int(args.n_reps),
            'k_means': {
                'library': 'sklearn',
                'init': ENSEMBLE_KMEANS_INIT,
                'n_init': ENSEMBLE_KMEANS_N_INIT,
                'random_state': ENSEMBLE_KMEANS_RANDOM_STATE,
                'sample_weight': ('per-unique-frame sums of the assigned '
                                  'copy weights (w_sel)'),
            },
            'feature_space': ('CA coordinates of the cluster top-contact '
                              'residues (frac > 0, up to 10), '
                              'frame-0-aligned (alignto weights=mass)'),
            'rep_selection': ('real frame minimizing the distance to the '
                             'subcluster center; ties: higher frame '
                             'weight, then lower frame id'),
            'per_cluster': ensemble_by_cluster,
        }
        extra['combined_receptor'] = {
            'enabled': bool(args.combined_receptor),
            'file': (os.path.basename(combined_pdb_path)
                     if combined_pdb_path else None),
            'receptor_bfactor_column':
                'sum_c occ_c*frac_c(r) / sum_c occ_c',
            'occupancy_column': 'sum_c occ_c',
            'clu_marker_occupancy': 'occ_c',
        }
        params = build_params_dict(args, extra=extra)
        params_json_path = os.path.join(args.output_dir,
                                        'sdf_receptors_params.json')
        write_params_json(params_json_path, params)

        logging.info('sdf_receptors complete: %d clusters, outputs in %s', K,
                     os.path.abspath(args.output_dir))
        print(f'sdf_receptors complete: {K} clusters, outputs in '
              f'{args.output_dir}')
        return 0
    except Exception as exc:
        logging.error('Error occurred: %s', exc)
        print(f'Error: {exc}', file=sys.stderr)
        sys.exit(1)


if __name__ == '__main__':
    sys.exit(main())
