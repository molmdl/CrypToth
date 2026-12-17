"""Residue attribution for paired ID features (M2 Task 5).

Each pair's frame-1 participating C-alpha index sets are mapped through the
CASE-arm topology ``resids`` vector from Task 1 (``dais_frames/<case>.npz``).
No atom-set expansion is performed: only participating indices are mapped,
never sequence neighbours and never the original's auto-created
``Pickup_Atoms`` table.  Topology numbering is authoritative; the
consistent-numbering dependency between arms is inherited from D-12.

The default ``mode="union"`` maps the union of the case and control
frame-1 participating indices (both are participating sets of the pair;
the handoff carries CASE-arm residue numbers).  ``"case"`` and
``"intersection"`` are provided as explicit alternatives for sensitivity
analyses.  Unmatched novel case features map their case set alone.

References: Koseki et al. 2025 (J. Chem. Inf. Model. 65:5567,
doi:10.1021/acs.jcim.4c02111) and the DAIS paper (Comput. Struct.
Biotechnol. J. 21:2950, doi:10.1016/j.csbj.2023.05.009).  Clean-room
implementation; no AGPL source text copied.
"""

import logging
import os

import numpy as np

from adapted.common import io

logger = logging.getLogger(__name__)

RESIDUE_SET_MODES = ("union", "case", "intersection")


def pair_atom_indices(pair, mode="union"):
    """Return sorted unique C-alpha indices participating in a pair."""
    if mode not in RESIDUE_SET_MODES:
        raise ValueError(
            f"mode must be one of {RESIDUE_SET_MODES} (got {mode!r})")
    case_atoms = {int(a) for a in pair.case_series["anchor_atoms"]}
    if pair.control_series is None:
        return sorted(case_atoms)
    control_atoms = {int(a) for a in pair.control_series["anchor_atoms"]}
    if mode == "case":
        return sorted(case_atoms)
    if mode == "intersection":
        return sorted(case_atoms & control_atoms)
    return sorted(case_atoms | control_atoms)


def residues_for_pair(pair, resids, mode="union"):
    """Map one pair's participating C-alpha indices to residue numbers."""
    resid_vector = np.asarray(resids, dtype=np.int64)
    if resid_vector.ndim != 1 or resid_vector.size == 0:
        raise ValueError("resids must be a non-empty 1-D vector")
    indices = pair_atom_indices(pair, mode=mode)
    if not indices:
        return []
    idx = np.asarray(indices, dtype=np.int64)
    if idx.min() < 0 or idx.max() >= resid_vector.size:
        raise ValueError(
            f"pair {pair.pair_id}: atom index [{idx.min()}, {idx.max()}] "
            f"outside C-alpha resid vector of length {resid_vector.size}")
    return sorted({int(r) for r in resid_vector[idx]})


def residue_rows(pairs, resids, mode="union"):
    """Build validated ``id_residues`` rows for every pair."""
    rows = []
    for pair in pairs:
        for resid in residues_for_pair(pair, resids, mode=mode):
            rows.append({
                "case": str(pair.case),
                "pair_id": int(pair.pair_id),
                "resid": int(resid),
            })
    return rows


def write_id_residues(path, pairs, resids, mode="union"):
    """Write ``id_residues.csv`` via the common handoff schema."""
    rows = residue_rows(pairs, resids, mode=mode)
    io.write_table(path, "id_residues", rows)
    logger.info("Wrote %d id_residues rows (%d pairs, mode=%s) -> %s",
                len(rows), len(pairs), mode, path)
    return path