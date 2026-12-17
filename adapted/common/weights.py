"""WHAM weight loading (user ``sdf_receptors.py`` pattern, adapted).

Ported from the user's own ``adaptplans/0_explore/sdf_receptors.py``
(``load_weights``): plain one-float-per-line files and GROMACS ``.xvg``
files with ``#``/``@`` headers are accepted (last column parsed).  The
adaptation adds the DATA-INVENTORY section-4 execution-time checks:

* ``len(weights) == n_frames`` of the FULL trajectory (D-12: counts are
  data-derived; lig8 has 50,008 frames, not the nominal 30,008);
* ``|sum(weights) - 1| < WEIGHT_SUM_TOL`` (probability-normalized input);
* positive-sum guard before normalization.

References: Koseki et al. 2025 (JCIM 65:5567,
doi:10.1021/acs.jcim.4c02111) and the DAIS paper (CSBJ 21:2950,
doi:10.1016/j.csbj.2023.05.009).  Clean-room implementation; no AGPL
source text copied.  Deviations: 3.5 A radii (D-4); exposure
approximation; WHAM-weighted-mean aggregation replacing max-over-runs;
LOWESS is M2-only (n/a here).
"""

import logging

import numpy as np

from .constants import WEIGHT_SUM_TOL

logger = logging.getLogger(__name__)


def read_weight_values(filename):
    """Read raw float values from a plain/xvg weight file.

    Header lines starting with ``#`` or ``@``, blank lines and stray
    non-numeric lines are skipped (user's loader convention).  The LAST
    whitespace-separated column of each data line is parsed, so both
    single-column and ``time weight`` xvg formats work.
    """
    values = []
    with open(filename, "r") as handle:
        for line in handle:
            if line.startswith("#") or line.startswith("@"):
                continue
            parts = line.split()
            if not parts:
                continue
            try:
                values.append(float(parts[-1]))
            except ValueError:
                continue
    return np.asarray(values, dtype=np.float64)


def load_weights(filename, n_frames, tol=WEIGHT_SUM_TOL):
    """Load per-frame WHAM weights and return a normalized float64 array.

    Parameters
    ----------
    filename : str or None
        Weight file; ``None`` gives uniform ``1/n_frames`` weights (the
        user's cMD convention).
    n_frames : int
        FULL trajectory frame count (data-derived by the caller).
    tol : float
        Absolute tolerance for the raw-sum normalization check.

    Returns
    -------
    numpy.ndarray, shape (n_frames,), dtype float64, summing to 1.0.

    Raises
    ------
    ValueError
        If the number of weights differs from ``n_frames``, the raw sum is
        non-positive, or ``|raw_sum - 1| >= tol``.
    """
    if n_frames is None or int(n_frames) < 1:
        raise ValueError(f"n_frames must be a positive integer (got {n_frames!r})")
    n_frames = int(n_frames)

    if filename is None:
        weights = np.full(n_frames, 1.0 / n_frames, dtype=np.float64)
        logger.info("No weights file: uniform weights over %d frames", n_frames)
        return weights

    weights = read_weight_values(filename)
    if len(weights) != n_frames:
        raise ValueError(
            f"Number of weights ({len(weights)}) does not match number of "
            f"frames ({n_frames})"
        )
    raw_sum = float(weights.sum())
    if raw_sum <= 0.0:
        raise ValueError("weights sum must be positive")
    if abs(raw_sum - 1.0) >= tol:
        raise ValueError(
            f"weights are not probability-normalized: |sum-1| = "
            f"{abs(raw_sum - 1.0):.3e} >= tol {tol:.1e} (raw sum={raw_sum!r})"
        )
    logger.info(
        "Loaded %d weights from %s (raw sum=%.12g, |sum-1|=%.3e)",
        len(weights), filename, raw_sum, abs(raw_sum - 1.0),
    )
    # Renormalize to exactly 1.0 (user's fp.py:2746 convention).  The raw
    # sum is already within tol, so this only removes round-off.
    weights = weights / raw_sum
    logger.info(
        "Normalized weights: sum=%.12f min=%.6e max=%.6e",
        float(weights.sum()), float(weights.min()), float(weights.max()),
    )
    return weights


def subset_weights(weights, indices):
    """Return weights restricted to ``indices`` and renormalized to sum 1.

    Used for frame-slice smoke tests/determinism checks.  The full-length
    consistency assert has already happened in :func:`load_weights`.
    """
    weights = np.asarray(weights, dtype=np.float64)
    idx = np.asarray(list(indices), dtype=np.int64)
    if idx.size == 0:
        raise ValueError("Frame selection is empty")
    if idx.min() < 0 or idx.max() >= len(weights):
        raise ValueError(
            f"Frame selection [{idx.min()}, {idx.max()}] outside "
            f"[0, {len(weights) - 1}]"
        )
    w_sel = weights[idx]
    total = float(w_sel.sum())
    if total <= 0.0:
        raise ValueError("Weights of the selected frames sum to zero/negative")
    return w_sel / total
