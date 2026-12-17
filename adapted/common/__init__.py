"""Shared library for the adapted CrypToth pipeline (created by M1).

Modules
-------
constants   Named method/pipeline constants (single source of truth).
weights     WHAM weight loading with frame-count and normalization asserts.
grids       Thin OpenDX reader/writer + voxel binning/geometry helpers.
provenance  Params JSON written last, library versions, git hash, logging.
io          CSV/JSON handoff schemas, writers and validators.

References: Koseki et al. 2025 (JCIM 65:5567,
doi:10.1021/acs.jcim.4c02111) and the DAIS paper (CSBJ 21:2950,
doi:10.1016/j.csbj.2023.05.009).  Clean-room implementation; no AGPL
source text copied.  Deviations: 3.5 A radii (D-4); Shrake-Rupley
exposure approximation; WHAM-weighted-mean aggregation replacing the
original max-over-runs; LOWESS (M2, not M1) replacing MARS.
"""

from . import constants, grids, io, provenance, weights

__all__ = ["constants", "grids", "io", "provenance", "weights"]
