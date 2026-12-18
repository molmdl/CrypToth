"""Weight-aware deterministic frame subsampling (M5 Task 1).

The M2/M4 pipeline uses the D-5 *uniform mirror*: ``N_ARM_FRAMES`` evenly
spaced frames per arm.  This module is the deferred, explicitly labeled
M5 extension (DECISIONS D-5): it partitions the merged HREX stream into
``n_picks`` equal-cumulative-WHAM-weight strata and picks, in each
stratum, the frame whose cumulative weight is closest to the stratum's
weight centroid.

``SUBSAMPLE_MODE`` is the module-local default (``"uniform"``) mapped to
M5-PLAN Task 1: ``"uniform"`` keeps the published-method mirror, while
``"weighted"`` selects :func:`pick_weighted_frames`.  ``pydais/run.py``
is deliberately NOT edited; the weighted arms are composed from the
pydais library functions by :mod:`adapted.weighting.run`.

Algorithm (binding M5 specification)
------------------------------------
``c = np.cumsum(weights)``; ``edges = np.linspace(0, c[-1], n_picks+1)``;
the target of stratum ``j`` is the midpoint of ``(edges[j],
edges[j+1])``; pick ``argmin |c[i] - target[j]|`` restricted to indices
strictly after the previous pick (ties -> lowest ``i``).  The result is
sorted, duplicate-free and deterministic.  With uniform weights this
reduces to the centres of equal-population strata (evenly spaced picks,
tolerance <= 1 index).

Effective sample size is ``ESS = (sum w)^2 / sum(w^2)``.
"""

import numpy as np

SUBSAMPLE_MODE = "uniform"
"""Module-local default mode (M5-PLAN Task 1): uniform mirror first."""

SUBSAMPLE_MODES = ("uniform", "weighted")
"""Allowed values for the ``--subsample`` plumbing."""


def _as_weights(weights):
    w = np.asarray(weights, dtype=np.float64)
    if w.ndim != 1 or w.size == 0:
        raise ValueError(
            f"weights must be a non-empty 1-D array (got shape {w.shape})")
    if not np.all(np.isfinite(w)):
        raise ValueError("weights must be finite")
    if np.any(w < 0):
        raise ValueError("weights must be non-negative")
    if float(w.sum()) <= 0.0:
        raise ValueError("weights must have a positive sum")
    return w


def ess(weights):
    """Effective sample size ``(sum w)^2 / sum(w^2)``.

    Scale-invariant: multiplying all weights by a constant leaves ESS
    unchanged, so full-stream and picked-subset ESS are directly
    comparable.  An all-zero weight vector returns 0.0.
    """
    w = np.asarray(weights, dtype=np.float64)
    if w.ndim != 1 or w.size == 0:
        raise ValueError(
            f"weights must be a non-empty 1-D array (got shape {w.shape})")
    denom = float(np.dot(w, w))
    if denom <= 0.0:
        return 0.0
    total = float(w.sum())
    return float(total * total / denom)


def _cumulative_and_targets(weights, n_picks, phase=0.0):
    """Return cumulative weights and stratum-centroid targets.

    ``phase`` shifts the equal-weight strata by ``phase`` of one stratum
    width (0.5 = complement phase used for the second pseudo-null arm).
    """
    c = np.cumsum(weights)
    total = float(c[-1])
    edges = np.linspace(0.0, total, int(n_picks) + 1)
    stride = total / float(n_picks)
    edges = edges + float(phase) * stride
    targets = 0.5 * (edges[:-1] + edges[1:])
    return c, targets


def _nearest_unused(c, target, used):
    """Lowest index nearest ``target`` among indices not in ``used``."""
    n = c.size
    mask = np.ones(n, dtype=bool)
    if used:
        mask[np.fromiter(sorted(used), dtype=np.int64)] = False
    candidates = np.flatnonzero(mask)
    if candidates.size == 0:
        raise ValueError("no unused frame left to fill the requested picks")
    distances = np.abs(c[candidates] - float(target))
    return int(candidates[int(np.argmin(distances))])


def pick_weighted_frames(weights, n_picks, phase=0.0):
    """Equal-cumulative-weight stratified deterministic frame picks.

    Parameters
    ----------
    weights : array-like, shape (n_frames,)
        Non-negative per-frame weights (normalized or not; only relative
        values matter).
    n_picks : int
        Number of frames to pick; must satisfy ``1 <= n_picks <= n_frames``.
    phase : float, optional
        Fractional stratum shift (default 0).  ``0.5`` gives the
        complement-phase set used for the w0b arm.

    Returns
    -------
    numpy.ndarray, shape (n_picks,), dtype int64
        Sorted unique 0-based source-frame indices.
    """
    w = _as_weights(weights)
    n_frames = int(w.size)
    n_picks = int(n_picks)
    if n_picks < 1 or n_picks > n_frames:
        raise ValueError(
            f"n_picks must be in [1, {n_frames}] (got {n_picks})")

    c, targets = _cumulative_and_targets(w, n_picks, phase=phase)
    picks = []
    previous = -1
    for target in targets:
        candidates = np.arange(previous + 1, n_frames, dtype=np.int64)
        if candidates.size == 0:
            raise ValueError(
                "stratified picks exhausted the frame range; reduce n_picks")
        distances = np.abs(c[candidates] - float(target))
        # np.argmin returns the first (lowest-index) minimum -> tie rule.
        best = int(candidates[int(np.argmin(distances))])
        picks.append(best)
        previous = best
    return np.asarray(picks, dtype=np.int64)


def complement_phase_picks(weights, n_picks, exclude, phase=0.5):
    """Complement-phase picks with a hard disjointness guarantee.

    Runs :func:`pick_weighted_frames` with shifted strata and resolves any
    collision against ``exclude`` (or an earlier pick of this set) by
    dropping the colliding later pick and taking the nearest non-used
    frame to that stratum's target.  Returns sorted unique indices.
    """
    w = _as_weights(weights)
    exclude = {int(i) for i in np.asarray(exclude, dtype=np.int64).tolist()}
    n_picks = int(n_picks)
    c, targets = _cumulative_and_targets(w, n_picks, phase=phase)
    raw = pick_weighted_frames(w, n_picks, phase=phase)

    used = set(exclude)
    picks = []
    for target, candidate in zip(targets, raw):
        candidate = int(candidate)
        if candidate in used:
            candidate = _nearest_unused(c, target, used)
        if candidate in used:  # defensive; _nearest_unused already excludes
            raise ValueError("failed to resolve complement-phase collision")
        picks.append(candidate)
        used.add(candidate)
    if len(set(picks)) != n_picks:
        raise ValueError("complement-phase picks are not duplicate-free")
    if set(picks) & exclude:
        raise ValueError("complement-phase picks intersect the excluded set")
    return np.asarray(sorted(picks), dtype=np.int64)


def resolve_mode(mode=None):
    """Validate/return a subsample mode (default ``SUBSAMPLE_MODE``)."""
    mode = SUBSAMPLE_MODE if mode is None else str(mode)
    if mode not in SUBSAMPLE_MODES:
        raise ValueError(
            f"subsample mode must be one of {SUBSAMPLE_MODES} (got {mode!r})")
    return mode


__all__ = [
    "SUBSAMPLE_MODE",
    "SUBSAMPLE_MODES",
    "ess",
    "pick_weighted_frames",
    "complement_phase_picks",
    "resolve_mode",
]