"""Patch residues per hotspot (the "U-spots" table), M1 Task 3.

For each merged hotspot, a residue joins the patch when any of its
exposed heavy atoms lies within ``PATCH_RESIDUE_RADIUS_A`` (3.5 A, D-4)
of a hotspot voxel.  Exposure is pooled over the probe's frame set.

DEVIATION from the original: the original collects, per frame, ALL atoms
of every residue that has an exposed atom, then tests those atoms against
hotspot voxels at 5.0 A (spot.py ``detect_frame_union_patches``).  We use
the exposed heavy atoms themselves at 3.5 A.  This is a documented
approximation (D-4 + heavy-atom/exposure simplification); the mode-B
comparison report quantifies the resulting patch overlap with the oracle.

References: Koseki et al. 2025 (JCIM 65:5567,
doi:10.1021/acs.jcim.4c02111) and the DAIS paper (CSBJ 21:2950,
doi:10.1016/j.csbj.2023.05.009).  Clean-room implementation; no AGPL
source text copied.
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

from adapted.common.constants import PATCH_RESIDUE_RADIUS_A

logger = logging.getLogger(__name__)


@dataclass
class Patch:
    """Patch residues for one hotspot."""

    spot_id: int
    resids: np.ndarray       # sorted unique residue numbers
    resnames: np.ndarray     # matching residue names

    @property
    def residue_pairs(self):
        return [(int(r), str(n)) for r, n in zip(self.resids,
                                               self.resnames)]

    def __len__(self):
        return int(self.resids.size)


def _residue_name_map(resids, resnames):
    mapping = {}
    for resid, resname in zip(np.asarray(resids), np.asarray(resnames)):
        mapping.setdefault(int(resid), str(resname))
    return mapping


def compute_patches(hotspots, exposure, protein_resids, protein_resnames,
                    radius=PATCH_RESIDUE_RADIUS_A):
    """Compute patch residues for every hotspot.

    Parameters
    ----------
    hotspots : iterable of hotspot_stage.Hotspot
    exposure : exposure.ExposureResult (pooled exposed atoms)
    protein_resids, protein_resnames : per-protein-heavy-atom arrays
    radius : float

    Returns
    -------
    dict[int, Patch] keyed by spot_id.
    """
    protein_resids = np.asarray(protein_resids, dtype=np.int64)
    protein_resnames = np.asarray(protein_resnames)
    name_map = _residue_name_map(protein_resids, protein_resnames)
    exposed_positions = np.asarray(exposure.positions, dtype=np.float64)
    exposed_atoms = np.asarray(exposure.atom_indices, dtype=np.int64)

    if exposed_positions.shape[0]:
        tree = cKDTree(exposed_positions)
    else:
        tree = None

    patches = {}
    for hotspot in hotspots:
        if tree is None or hotspot.n_voxels == 0:
            resids = np.zeros(0, dtype=np.int64)
        else:
            neighbor_lists = tree.query_ball_point(
                np.asarray(hotspot.positions, dtype=np.float64),
                r=float(radius),
            )
            atom_ids = set()
            for neighbors in neighbor_lists:
                for j in neighbors:
                    atom_ids.add(int(exposed_atoms[j]))
            if atom_ids:
                resids = np.unique(protein_resids[sorted(atom_ids)])
            else:
                resids = np.zeros(0, dtype=np.int64)
        resnames = np.asarray([name_map.get(int(r), "UNK") for r in resids])
        patches[hotspot.spot_id] = Patch(
            spot_id=hotspot.spot_id,
            resids=resids.astype(np.int64),
            resnames=resnames,
        )
        logger.info("  spot %d: %d patch residues", hotspot.spot_id,
                    resids.size)
    return patches


def patch_atom_mask(patch, protein_resids):
    """Boolean mask over protein-heavy atoms belonging to patch residues."""
    protein_resids = np.asarray(protein_resids)
    if patch.resids.size == 0:
        return np.zeros(protein_resids.shape[0], dtype=bool)
    return np.isin(protein_resids, patch.resids)
