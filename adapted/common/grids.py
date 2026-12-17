"""OpenDX grid I/O and voxel-geometry helpers (thin gridData wrapper).

The OpenDX dependency is isolated in this file so the rest of the pipeline
sees plain numpy arrays.  The writer follows the user's own
``sdf_receptors.py::write_dx_file`` conventions (header, 3 values/line,
``%.6e``); the reader uses ``gridData.Grid`` (already in ``py3``).

Voxel-position convention (fidelity note)
----------------------------------------
``gridData`` exposes ``edges`` (cell lower corners) and ``midpoints``
(cell centers).  The original cosmdanalyzer uses ``grid.edges`` as voxel
positions; we keep that convention (``VOXEL_POSITION_SOURCE = "edges"``)
so mode-B hotspots are directly comparable to the oracle.  For mode-A
grids the writer stores the first voxel CENTER as the DX ``origin`` (the
DX/gridData convention), so ``edges`` are exactly the lower corners of the
fractional-binning cells used by :func:`bin_positions_to_voxel`.

References: Koseki et al. 2025 (JCIM 65:5567,
doi:10.1021/acs.jcim.4c02111) and the DAIS paper (CSBJ 21:2950,
doi:10.1016/j.csbj.2023.05.009).  Clean-room implementation; no AGPL
source text copied.  Deviations: 3.5 A radii (D-4); exposure
approximation; WHAM-weighted-mean aggregation replacing max-over-runs;
LOWESS is M2-only (n/a here).
"""

import logging
import os
from dataclasses import dataclass

import numpy as np

from .constants import MEMORY_SAFETY_FRACTION

logger = logging.getLogger(__name__)

VOXEL_POSITION_SOURCE = "edges"  # mirror original cosmdanalyzer convention


@dataclass
class DXGrid:
    """In-memory OpenDX grid with explicit geometry."""

    values: np.ndarray          # shape (nx, ny, nz), C order
    origin: np.ndarray          # (3,) first voxel CENTER (DX origin)
    delta: np.ndarray           # (3,) voxel edge lengths (A)
    edges: tuple                # 3 arrays of n+1 cell-boundary coords
                                # (first n = lower corners, as used by the
                                # original cosmdanalyzer voxel positions)
    midpoints: tuple            # 3 arrays of n cell-center coords
    path: str = None

    @property
    def shape(self):
        return tuple(int(x) for x in self.values.shape)

    @property
    def spacing(self):
        return self.delta

    def voxel_positions(self, indices, source=VOXEL_POSITION_SOURCE):
        """Map (N,3) integer voxel indices to (N,3) Cartesian positions."""
        idx = np.asarray(indices, dtype=np.int64).reshape(-1, 3)
        axes = self.edges if source == "edges" else self.midpoints
        return np.column_stack([
            np.asarray(axes[0])[idx[:, 0]],
            np.asarray(axes[1])[idx[:, 1]],
            np.asarray(axes[2])[idx[:, 2]],
        ])

    def all_indices(self):
        """All voxel indices in C order, shape (nx*ny*nz, 3)."""
        return np.argwhere(np.ones(self.shape, dtype=bool)).astype(np.int64)


def read_dx(path):
    """Read an OpenDX file via gridData into a :class:`DXGrid`.

    The gridData import is intentionally local to this function so the
    dependency stays in one file.
    """
    import gridData  # noqa: F401  (single-file IO dependency)

    g = gridData.Grid(str(path))
    values = np.asarray(g.grid, dtype=np.float64)
    origin = np.asarray(g.origin, dtype=np.float64)
    delta = np.asarray(g.delta, dtype=np.float64)
    edges = tuple(np.asarray(e, dtype=np.float64) for e in g.edges)
    midpoints = tuple(np.asarray(m, dtype=np.float64) for m in g.midpoints)
    logger.info(
        "Read DX %s: shape=%s origin=%s delta=%s value range [%.6g, %.6g]",
        path, values.shape, origin.tolist(), delta.tolist(),
        float(values.min()), float(values.max()),
    )
    return DXGrid(values=values, origin=origin, delta=delta, edges=edges,
                  midpoints=midpoints, path=str(path))


def write_dx(path, values, origin, spacing, comments=None):
    """Write a 3-D array as OpenDX (user ``write_dx_file`` convention).

    Parameters
    ----------
    path : str
        Output path (overwritten in place; parent dirs created).
    values : numpy.ndarray
        Shape (nx, ny, nz).
    origin : sequence of 3 float
        Cartesian coordinate of the first voxel CENTER (DX ``origin``).
    spacing : float or sequence of 3 float
        Voxel edge length(s) in Angstrom.
    comments : sequence of str, optional
        Extra ``#`` header lines (e.g. normalization / weights notes).
    """
    values = np.asarray(values, dtype=np.float64)
    if values.ndim != 3:
        raise ValueError(f"values must be 3-D (got shape {values.shape})")
    nx, ny, nz = (int(x) for x in values.shape)
    origin = np.asarray(origin, dtype=np.float64)
    spacing = np.broadcast_to(np.asarray(spacing, dtype=np.float64), (3,))
    parent = os.path.dirname(os.path.abspath(path))
    os.makedirs(parent, exist_ok=True)
    with open(path, "w") as handle:
        handle.write("# Data from trajectory analysis\n")
        if comments:
            for line in comments:
                handle.write(f"# {line}\n")
        handle.write(f"object 1 class gridpositions counts {nx} {ny} {nz}\n")
        handle.write("origin %.6f %.6f %.6f\n" % tuple(origin))
        handle.write(f"delta {spacing[0]:.6f} 0 0\n")
        handle.write(f"delta 0 {spacing[1]:.6f} 0\n")
        handle.write(f"delta 0 0 {spacing[2]:.6f}\n")
        handle.write(f"object 2 class gridconnections counts {nx} {ny} {nz}\n")
        handle.write(
            f'object 3 class array type double rank 0 items '
            f'{nx * ny * nz} data follows\n'
        )
        flat = values.reshape(-1)
        for i in range(0, flat.size, 3):
            chunk = flat[i:i + 3]
            handle.write(" ".join(
                "nan" if np.isnan(x) else f"{x:.6e}" for x in chunk
            ))
            handle.write("\n")
        handle.write('object "volume_data" class field\n')
    logger.info(
        "Wrote DX %s: shape=%s origin=%s spacing=%s sum=%.10g",
        path, values.shape, origin.tolist(), spacing.tolist(),
        float(values.sum()),
    )
    return path


def bin_positions_to_voxel(positions, box_lengths, grid_counts):
    """Bin Cartesian positions into fractional-grid voxel indices.

    Port of the user's ``sdf_receptors.py::bin_positions_to_voxel``
    convention::

        voxel = clip(floor(positions / box * grid_counts), 0, counts - 1)

    ``box_lengths`` may be a single (3,) box or a broadcastable (N,3)
    per-position box.  Positions outside [0, box) are clipped into edge
    voxels (inherited, documented approximation).
    """
    positions = np.asarray(positions, dtype=np.float64)
    box = np.asarray(box_lengths, dtype=np.float64)
    counts = np.asarray(grid_counts, dtype=np.int64)
    if counts.shape != (3,) or np.any(counts < 1):
        raise ValueError(f"grid_counts must be 3 positive ints (got {counts!r})")
    if np.any(box <= 0.0):
        raise ValueError(f"box lengths must be positive (got {box!r})")
    scaled = positions / box * counts
    return np.clip(np.floor(scaled).astype(np.int64), 0, counts - 1)


def linear_indices(indices, shape):
    """Convert (N,3) voxel indices to flat C-order indices."""
    idx = np.asarray(indices, dtype=np.int64).reshape(-1, 3)
    return np.ravel_multi_index((idx[:, 0], idx[:, 1], idx[:, 2]),
                                tuple(int(s) for s in shape))


def indices_from_linear(flat, shape):
    """Convert flat C-order indices to (N,3) voxel indices."""
    flat = np.asarray(flat, dtype=np.int64).reshape(-1)
    return np.column_stack(np.unravel_index(flat, tuple(int(s) for s in shape)))


def grid_geometry_from_box(avg_box, spacing):
    """Grid counts / delta / first-center origin for a fractional grid.

    Mirrors the user's ``grid_counts = ceil(avg_box / spacing)`` and
    ``delta = avg_box / counts``.  The returned ``origin`` is the first
    voxel CENTER (``delta/2``), so that gridData ``edges`` are the lower
    corners of the binning cells (0, delta, 2*delta, ...).
    """
    avg_box = np.asarray(avg_box, dtype=np.float64)
    counts = np.ceil(avg_box / float(spacing)).astype(np.int64)
    counts = np.maximum(counts, 1)
    delta = avg_box / counts
    origin = delta / 2.0
    return counts, delta, origin


def get_available_memory_bytes():
    """Available RAM in bytes (user pattern; psutil-free)."""
    try:
        with open("/proc/meminfo") as handle:
            for line in handle:
                if line.startswith("MemAvailable"):
                    return int(line.split()[1]) * 1024
    except (OSError, ValueError, IndexError):
        pass
    try:
        return os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_AVPHYS_PAGES")
    except (OSError, ValueError):
        return 32 * 1024 ** 3


def check_grid_memory(nx, ny, nz, n_float64_grids=3, n_int32_grids=1):
    """Estimate grid memory and refuse unsafe allocations.

    Same estimate/logging convention as the user's
    ``sdf_receptors.py::check_grid_memory`` (three float64 grids + one
    int32 label grid).  Raises :class:`MemoryError` instead of exiting so
    it is usable as a library function.
    """
    est_bytes = int(nx) * int(ny) * int(nz) * (
        n_float64_grids * 8 + n_int32_grids * 4
    )
    available = get_available_memory_bytes()
    budget = MEMORY_SAFETY_FRACTION * available
    logger.info(
        "Grid memory estimate: %dx%dx%d voxels -> %.3f GB; available %.2f GB "
        "(safety fraction %.2f -> budget %.2f GB)",
        int(nx), int(ny), int(nz), est_bytes / 1e9, available / 1e9,
        MEMORY_SAFETY_FRACTION, budget / 1e9,
    )
    if est_bytes > budget:
        raise MemoryError(
            f"Estimated grid memory {est_bytes / 1e9:.2f} GB exceeds the "
            f"safe budget {budget / 1e9:.2f} GB"
        )
    return est_bytes
