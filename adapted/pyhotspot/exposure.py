"""Solvent-exposure approximation: textbook Shrake-Rupley SASA (M1 Task 3).

The original cosmdanalyzer decides exposure with an analytic
sphere-surface test per frame (all protein atoms, vdW radius + solvent
radius, ``resolution=256``).  We implement a documented APPROXIMATION:

* textbook Shrake-Rupley: deterministic 64-point Fibonacci sphere per
  atom, a test point is buried if it lies inside any neighbour's
  (vdW + probe) sphere;
* HEAVY atoms only (the original used all atoms of the protein-only PDB);
* an atom is "exposed" when its MAX-OVER-POOLED-FRAMES SASA is >=
  ``EXPOSED_SASA_MIN_A2`` (mode B pools all sample frames; mode A pools
  ``EXPOSURE_N_FRAMES`` evenly spaced frames);
* the pooled exposure set is then the union of those atoms' positions
  over the pooled frames.

This is a deliberate, documented deviation (D-4 family of approximations);
absolute hotspot identity is expected to shift slightly relative to the
oracle, which the mode-B comparison report quantifies.

References: Koseki et al. 2025 (JCIM 65:5567,
doi:10.1021/acs.jcim.4c02111) and the DAIS paper (CSBJ 21:2950,
doi:10.1016/j.csbj.2023.05.009).  Clean-room implementation (textbook
algorithm, numpy + scipy cKDTree); no AGPL source text copied.
Deviations (binding, DECISIONS D-4/D-12): 3.5 A admittance/patch radii
(paper value, not the original code's 5.0 A); exposure is a
Shrake-Rupley SASA approximation (64 points/atom, heavy atoms, max over
pooled frames) of the original geometric test; mode-A occupancy uses a
WHAM-weighted mean over the single merged HREX stream, replacing the
original max-over-independent-runs aggregation; LOWESS (statsmodels)
replaces MARS earth() only in M2 and is not used in M1.
"""

import logging
from dataclasses import dataclass

import numpy as np
from scipy.spatial import cKDTree

from adapted.common.constants import (
    EXPOSED_SASA_MIN_A2,
    SAS_PROBE_RADIUS_A,
    SASA_N_POINTS,
)

logger = logging.getLogger(__name__)

# Bondi-style van der Waals radii (A).  The original used RDKit's periodic
# table values; these standard values are part of the documented SASA
# approximation.
VDW_RADII_A = {
    "H": 1.20, "D": 1.20, "C": 1.70, "N": 1.55, "O": 1.52,
    "F": 1.47, "P": 1.80, "S": 1.80, "CL": 1.75, "BR": 1.85,
    "I": 1.98, "SE": 1.90, "B": 1.92, "SI": 2.10,
}
DEFAULT_VDW_RADIUS_A = 1.70


@dataclass
class ExposureResult:
    """Pooled exposure information for one probe's frame set."""

    sasa_max: np.ndarray          # (n_protein_heavy,)
    exposed_mask: np.ndarray      # (n_protein_heavy,) bool
    exposed_indices: np.ndarray   # indices into protein-heavy arrays
    positions: np.ndarray         # (n_pooled, 3) exposed atom positions
    atom_indices: np.ndarray      # (n_pooled,) protein-heavy index per row
    frame_indices: np.ndarray     # (n_pooled,) source frame per row

    @property
    def n_exposed_atoms(self):
        return int(self.exposed_indices.size)


def fibonacci_sphere(n_points=SASA_N_POINTS):
    """Deterministic near-uniform unit vectors on a sphere."""
    n_points = int(n_points)
    if n_points < 1:
        raise ValueError("n_points must be >= 1")
    i = np.arange(n_points, dtype=np.float64)
    y = 1.0 - 2.0 * (i + 0.5) / n_points
    radius = np.sqrt(np.maximum(0.0, 1.0 - y * y))
    phi = np.pi * (3.0 - np.sqrt(5.0)) * i
    return np.column_stack((radius * np.cos(phi), y, radius * np.sin(phi)))


def vdw_radii_for_elements(elements):
    """Map element symbols to vdW radii (A); unknown -> carbon default."""
    radii = []
    unknown = set()
    for element in elements:
        key = str(element).strip().upper()
        if key not in VDW_RADII_A:
            unknown.add(key)
        radii.append(VDW_RADII_A.get(key, DEFAULT_VDW_RADIUS_A))
    if unknown:
        logger.warning("Unknown elements %s: using default vdW radius %.2f A",
                       sorted(unknown), DEFAULT_VDW_RADIUS_A)
    return np.asarray(radii, dtype=np.float64)


def shrake_rupley_sasa(positions, radii, probe_radius=SAS_PROBE_RADIUS_A,
                       n_points=SASA_N_POINTS, sphere_points=None):
    """Per-atom Shrake-Rupley SASA (A^2) for one conformation.

    Parameters
    ----------
    positions : (N,3) array
    radii : (N,) array of atomic vdW radii (A)
    probe_radius : float
    n_points : int
    sphere_points : optional (n_points,3) unit vectors (test hook)
    """
    positions = np.asarray(positions, dtype=np.float64)
    radii = np.asarray(radii, dtype=np.float64)
    n_atoms = positions.shape[0]
    if n_atoms == 0:
        return np.zeros(0, dtype=np.float64)
    if positions.shape != (n_atoms, 3) or radii.shape != (n_atoms,):
        raise ValueError("positions must be (N,3) and radii (N,)")
    if np.any(radii <= 0.0):
        raise ValueError("All vdW radii must be positive")

    sphere = (fibonacci_sphere(n_points) if sphere_points is None
              else np.asarray(sphere_points, dtype=np.float64))
    if sphere.shape != (int(n_points), 3):
        raise ValueError(f"sphere_points must have shape ({n_points}, 3)")
    r_sphere = radii + float(probe_radius)
    max_r = float(r_sphere.max())

    tree = cKDTree(positions)
    # A test point of atom i can only be buried by atom j when the centre
    # distance is <= r_sphere_i + r_sphere_j <= r_sphere_i + max_r.
    neighbor_lists = tree.query_ball_point(positions, r=r_sphere + max_r)

    sasa = np.zeros(n_atoms, dtype=np.float64)
    for i in range(n_atoms):
        neighbors = np.asarray(neighbor_lists[i], dtype=np.int64)
        # An atom cannot bury its own test points (they lie exactly on its
        # own solvent-expanded sphere; floating-point round-off would
        # otherwise mark some as inside).
        neighbors = neighbors[neighbors != i]
        test_points = positions[i] + r_sphere[i] * sphere
        if neighbors.size:
            diff = test_points[:, None, :] - positions[neighbors][None, :, :]
            d2 = np.einsum("ijk,ijk->ij", diff, diff)
            buried = np.any(d2 < (r_sphere[neighbors][None, :] ** 2), axis=1)
            accessible = int(np.count_nonzero(~buried))
        else:  # pragma: no cover - a lone atom is always accessible
            accessible = int(n_points)
        sasa[i] = 4.0 * np.pi * r_sphere[i] ** 2 * accessible / float(n_points)
    return sasa


def select_frame_indices(n_frames, n_select):
    """Evenly spaced frame indices (inclusive endpoints), data-derived."""
    n_frames = int(n_frames)
    if n_frames < 1:
        raise ValueError("n_frames must be >= 1")
    if n_select is None or int(n_select) >= n_frames:
        return np.arange(n_frames, dtype=np.int64)
    n_select = int(n_select)
    if n_select < 1:
        raise ValueError("n_select must be >= 1")
    idx = np.linspace(0, n_frames - 1, num=n_select, dtype=np.int64)
    return np.unique(idx)


def compute_exposure(frame_positions, elements, frame_indices=None,
                     probe_radius=SAS_PROBE_RADIUS_A,
                     n_points=SASA_N_POINTS,
                     sasa_min=EXPOSED_SASA_MIN_A2):
    """Compute max-over-frames SASA and the pooled exposed-atom set.

    Parameters
    ----------
    frame_positions : (n_frames, n_atoms, 3) array or iterable of (n_atoms,3)
    elements : (n_atoms,) element symbols
    frame_indices : optional labels for the frames (for provenance);n        defaults to 0..n_frames-1.

    Returns
    -------
    ExposureResult
    """
    frames = [np.asarray(p, dtype=np.float64) for p in frame_positions]
    if not frames:
        raise ValueError("No frames supplied for exposure")
    n_atoms = frames[0].shape[0]
    for i, pos in enumerate(frames):
        if pos.shape != (n_atoms, 3):
            raise ValueError(
                f"Frame {i} has shape {pos.shape}, expected ({n_atoms}, 3)")
    if frame_indices is None:
        frame_indices = np.arange(len(frames), dtype=np.int64)
    frame_indices = np.asarray(frame_indices, dtype=np.int64)
    if frame_indices.shape != (len(frames),):
        raise ValueError("frame_indices must have one label per frame")

    radii = vdw_radii_for_elements(elements)
    sasa_max = np.zeros(n_atoms, dtype=np.float64)
    for i, pos in enumerate(frames):
        sasa = shrake_rupley_sasa(pos, radii, probe_radius=probe_radius,
                                  n_points=n_points)
        np.maximum(sasa_max, sasa, out=sasa_max)
        if len(frames) >= 20 and (i + 1) % 20 == 0:
            logger.info("  exposure SASA: %d/%d frames", i + 1, len(frames))

    exposed_mask = sasa_max >= float(sasa_min)
    exposed_indices = np.where(exposed_mask)[0]
    positions = []
    atom_indices = []
    frame_labels = []
    for label, pos in zip(frame_indices, frames):
        if exposed_indices.size:
            positions.append(pos[exposed_indices])
            atom_indices.append(exposed_indices)
            frame_labels.append(np.full(exposed_indices.size, label,
                                        dtype=np.int64))
    if positions:
        pooled_positions = np.vstack(positions)
        pooled_atoms = np.concatenate(atom_indices)
        pooled_frames = np.concatenate(frame_labels)
    else:
        pooled_positions = np.zeros((0, 3), dtype=np.float64)
        pooled_atoms = np.zeros(0, dtype=np.int64)
        pooled_frames = np.zeros(0, dtype=np.int64)

    logger.info(
        "Exposure: %d/%d heavy atoms exposed (max SASA >= %.2f A^2 over "
        "%d frames); pooled positions=%d",
        int(exposed_indices.size), n_atoms, float(sasa_min), len(frames),
        pooled_positions.shape[0],
    )
    return ExposureResult(
        sasa_max=sasa_max,
        exposed_mask=exposed_mask,
        exposed_indices=exposed_indices,
        positions=pooled_positions,
        atom_indices=pooled_atoms,
        frame_indices=pooled_frames,
    )
