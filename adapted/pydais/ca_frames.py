"""C-alpha frame extraction from the merged HREX trajectory (M2 Task 1).

The LFS-HREX ``v1.xtc`` is one production repeat (t0) containing the merged
8-replica stream (no demultiplexing) and the coordinates are **already
rotated-fit upstream by the user** (DECISIONS D-12).  This module therefore
uses MDAnalysis coordinates exactly as stored -- no alignment, no PBC
re-wrapping, no frame-reordering, no weights.  Uniform frame subsampling
implements the D-5 uniform mirror; the weight-aware variant belongs to M5.

No per-frame PDB files are written.  One compressed NPZ per arm holds the
C-alpha coordinates (float32) plus the topology residue-number vector and
the selected source-frame indices (0-based).  Residue numbers come from
the topology and are authoritative (the original's Pickup_Atoms
auto-creation footgun is deliberately not reproduced): a C-alpha without a
positive ``resid`` raises.

References: Koseki et al. 2025 (J. Chem. Inf. Model. 65:5567,
doi:10.1021/acs.jcim.4c02111) and the DAIS paper (Comput. Struct.
Biotechnol. J. 21:2950, doi:10.1016/j.csbj.2023.05.009).  Clean-room
implementation; no AGPL source text copied.  Deviations: LOWESS-vs-MARS
and GUDHI-vs-Dionysus locations are downstream (see package docstring);
frame selection is uniform (D-5) rather than the original's trajectory
windows.
"""

import logging
import os

import numpy as np

from adapted.common.constants import N_ARM_FRAMES

logger = logging.getLogger(__name__)

CA_SELECTION = "protein and name CA"
"""MDAnalysis selection: C-alpha atoms of the protein only.

Selection is by atom name (M2-PLAN Task 1) within the protein group so that
probe/solvent atoms that happen to be named CA cannot enter the cloud.
"""


def even_frame_indices(n_frames, count=N_ARM_FRAMES, offset=0):
    """Return ``count`` deterministic, evenly spaced 0-based frame indices.

    The index set is ``(offset + floor(i * n_frames / count)) % n_frames``
    for ``i = 0 .. count-1``.  It is data-derived (never a hardcoded frame
    count), deterministic for the same input, and supports the two disjoint
    phase-offset subsets required by the pseudo-null machinery check.

    Raises
    ------
    ValueError
        If ``count`` is outside ``[1, n_frames]``.
    """
    n_frames = int(n_frames)
    count = int(count)
    offset = int(offset)
    if n_frames < 1:
        raise ValueError(f"n_frames must be >= 1 (got {n_frames})")
    if count < 1 or count > n_frames:
        raise ValueError(
            f"count must be in [1, {n_frames}] (got {count})")
    if offset < 0 or offset >= n_frames:
        raise ValueError(
            f"offset must be in [0, {n_frames - 1}] (got {offset})")
    base = (np.arange(count, dtype=np.int64) * n_frames) // count
    idx = (base + offset) % n_frames
    # Adding a constant modulo n_frames is a bijection, so the set is
    # always duplicate-free; disjointness between two phase offsets is
    # checked separately by disjoint_frame_indices.
    return idx.astype(np.int64)


def disjoint_frame_indices(n_frames, count=N_ARM_FRAMES,
                           offset_a=0, offset_b=None):
    """Return two disjoint deterministic even-sampled index sets.

    ``offset_b`` defaults to half of the nominal stride
    ``n_frames // (2*count)`` (30 for lig1 t0 with 500 frames), a different
    phase offset from ``offset_a`` while staying inside the same sampling
    lattice.  Disjointness is asserted.
    """
    if offset_b is None:
        offset_b = max(1, int(n_frames) // (2 * int(count)))
    a = even_frame_indices(n_frames, count, offset_a)
    b = even_frame_indices(n_frames, count, offset_b)
    if np.intersect1d(a, b).size:
        raise ValueError(
            f"frame subsets are not disjoint: offsets {offset_a} and "
            f"{offset_b} collide for n_frames={n_frames}, count={count}")
    return a, b


def validate_ca_resids(resids):
    """Return resids as int64 or raise if any C-alpha lacks a residue number."""
    arr = np.asarray(resids)
    if arr.ndim != 1 or arr.size == 0:
        raise ValueError(f"C-alpha resid vector must be non-empty 1-D "
                         f"(got shape {arr.shape})")
    out = np.empty(arr.size, dtype=np.int64)
    for i, value in enumerate(arr):
        if value is None:
            raise ValueError(f"C-alpha atom {i} has no resid (None)")
        try:
            ivalue = int(value)
        except (TypeError, ValueError):
            raise ValueError(
                f"C-alpha atom {i} has invalid resid {value!r}") from None
        if ivalue <= 0:
            raise ValueError(
                f"C-alpha atom {i} has non-positive resid {ivalue}; "
                "refusing to auto-create residue numbering "
                "(Pickup_Atoms footgun, EXPLORE-REPORT 3.3)")
        out[i] = ivalue
    return out


def extract_ca_frames(top, trj, out_path, system="system",
                      n_frames=N_ARM_FRAMES, frame_indices=None, offset=0,
                      selection=CA_SELECTION):
    """Extract C-alpha coordinates for selected frames into one NPZ.

    Parameters
    ----------
    top, trj : str
        Topology and trajectory (repo-relative paths are preserved in the
        NPZ metadata).
    out_path : str
        Destination ``.npz`` (overwritten in place; no delete).
    system : str
        Arm name stored in the NPZ.
    n_frames : int
        Number of uniformly spaced frames when ``frame_indices`` is None.
        Must not exceed the data-derived trajectory length.
    frame_indices : array-like of int or None
        Explicit 0-based source-frame indices (strictly increasing).  When
        None, :func:`even_frame_indices` is used with ``offset``.
    offset : int
        Phase offset for the deterministic even sampling.

    Returns
    -------
    dict with ``coords`` (n, n_ca, 3) float32, ``resids`` (n_ca,) int64,
    ``frame_indices`` (n,) int64, ``n_frames_total`` and ``out_path``.
    """
    import MDAnalysis as mda

    universe = mda.Universe(top, trj)
    n_total = int(len(universe.trajectory))
    ca = universe.select_atoms(selection)
    if len(ca) == 0:
        raise ValueError(
            f"C-alpha selection {selection!r} matched no atoms in {top}")
    resids = validate_ca_resids(ca.resids)

    if frame_indices is None:
        if n_frames is None:
            n_frames = n_total
        frame_indices = even_frame_indices(n_total, int(n_frames), offset)
    else:
        frame_indices = np.asarray(list(frame_indices), dtype=np.int64)
        if frame_indices.ndim != 1 or frame_indices.size == 0:
            raise ValueError("frame_indices must be a non-empty 1-D set")
        if (np.any(frame_indices < 0) or
                np.any(frame_indices >= n_total)):
            raise ValueError(
                f"frame_indices outside [0, {n_total - 1}]: "
                f"[{frame_indices.min()}, {frame_indices.max()}]")
        if np.any(np.diff(frame_indices) <= 0):
            raise ValueError("frame_indices must be strictly increasing")

    coords = np.empty((len(frame_indices), len(ca), 3), dtype=np.float32)
    for out_t, source_idx in enumerate(frame_indices):
        universe.trajectory[int(source_idx)]
        frame_coords = np.asarray(ca.positions, dtype=np.float32)
        if frame_coords.shape != (len(ca), 3):
            raise ValueError(
                f"frame {source_idx}: unexpected C-alpha coordinate shape "
                f"{frame_coords.shape}")
        if not np.all(np.isfinite(frame_coords)):
            raise ValueError(f"frame {source_idx}: non-finite coordinates")
        coords[out_t] = frame_coords

    parent = os.path.dirname(os.path.abspath(out_path))
    os.makedirs(parent, exist_ok=True)
    payload = {
        "coords": coords,
        "resids": resids,
        "resnames": np.asarray(ca.resnames, dtype=str),
        "frame_indices": np.asarray(frame_indices, dtype=np.int64),
        "n_frames_total": np.int64(n_total),
        "system": np.asarray(str(system)),
        "top": np.asarray(os.path.normpath(top)),
        "trj": np.asarray(os.path.normpath(trj)),
        "selection": np.asarray(str(selection)),
        "coordinate_note": np.asarray(
            "rotated-fit upstream; coordinates used as-is (D-12); "
            "merged 8-replica t0 stream, no demux; weights unused (D-5)"),
    }
    with open(out_path, "wb") as handle:
        np.savez_compressed(handle, **payload)
    logger.info(
        "Extracted %d frames x %d C-alpha from %s (of %d frames) -> %s",
        len(frame_indices), len(ca), trj, n_total, out_path)
    return {
        "coords": coords,
        "resids": resids,
        "resnames": payload["resnames"],
        "frame_indices": np.asarray(frame_indices, dtype=np.int64),
        "n_frames_total": n_total,
        "out_path": out_path,
    }


def load_ca_frames(path):
    """Load an NPZ written by :func:`extract_ca_frames` (no pickle)."""
    out = {}
    with np.load(path, allow_pickle=False) as data:
        for key in data.files:
            out[key] = data[key]
    out["coords"] = np.asarray(out["coords"], dtype=np.float32)
    out["resids"] = np.asarray(out["resids"], dtype=np.int64)
    out["frame_indices"] = np.asarray(
        out["frame_indices"], dtype=np.int64)
    out["n_frames_total"] = int(out["n_frames_total"])
    out["system"] = str(out["system"])
    return out