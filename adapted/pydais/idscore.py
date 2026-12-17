"""Polar transform, MAD outliers, LOWESS smoothing and signed ID (M2 Task 4b).

LICENSING -- D-6 R-CONSULT EXCEPTION EXERCISED
----------------------------------------------
This file is an **AGPL-3.0 derivative work** of
``DAIS/source/R-script_parallel computing/07-pickup-point_vs_case.R``
(the ``my_outlier`` function, source lines ~19-27: median, median absolute
deviation scaled by 0.67449, +/-5*MAD bounds, values strictly outside set
to NA).  Those outlier-rule semantics were ported R -> Python under the
user-authorized DECISIONS D-6 exception because EXPLORE-REPORT section 5
names the rule but not its exact strictness.  Per D-6, this file and
combined works containing it must carry AGPL-3.0 + attribution if
distributed.  The r0 normalization, case-referenced control, LOWESS
smoother and ID assembly are NOT literal ports: they follow M2-PLAN and
EXPLORE-REPORT section 5 (see deviations below).

Method (per matched case/control pair)
--------------------------------------
* ``r_t = sqrt(b^2 + d^2)`` and ``theta_t = arctan2(d - b, b)``.  The
  two-argument arctangent is defined at ``b = 0`` and therefore avoids the
  original ``atan((d-b)/b)`` singularity (EXPLORE-REPORT section 3.3).
* Both control and case radii are referenced to **r0 = CASE-arm first
  matched value** (M2-PLAN): ``y_case = r_case/r0`` and
  ``y_ctrl = r_ctrl/r0``.  This deliberately makes
  ``|y_case(1) - y_ctrl(1)| < ADMIT_GATE`` non-trivial (in the original
  each arm was divided by its own first value, making the raw gate
  trivially zero; M2-PLAN's case-referenced semantics is a documented
  deviation that restores the gate's meaning).
* ``z = theta - theta_0`` is stored for diagnostics only and does not
  enter the ID score (as in 07P, where only the y difference is summed).
* Outliers are computed on the normalized y and z series (07P order:
  normalize -> MAD -> subtract theta origin -> MAD) and dropped from the
  smoothing fit.  Indices are recorded.
* Both y series are resampled to ``ID_GRID_POINTS`` on a common
  frame-time grid with statsmodels LOWESS (``frac=LOWESS_FRAC``,
  ``it=0``).  ``it=0`` is the interpretation of the plan's ``it=NULL``:
  no robust reweighting iterations.  It also avoids a statsmodels 0.14
  boundary-NaN defect in the ``xvals`` path with the default ``it=3``.
  The grid spans the **overlapping observed range**
  ``1 .. min(n_case, n_ctrl)`` (capped by the arm length), not 07P's
  fixed 1..500 prediction range.  This is a deliberate clean-room
  deviation: with GUDHI birth/death-vertex locations many tracked series
  stop early, and extrapolating a one-to-few-frame track across 500
  frames would manufacture large, meaningless ID values.  No post-stop
  NA values are invented.  LOWESS replaces ``earth()``/MARS (DECISIONS
  D-3), so IDs are not bit-comparable with the R pipeline.
* ``ID = sum_grid(y_case - y_ctrl)`` is SIGNED.  Admission uses the first
  smoothed grid values (``y_case_1``, ``y_ctrl_1`` in the handoff CSV),
  mirroring 07P's use of ``fitted.y[i, 1]``.

References: Koseki et al. 2025 (J. Chem. Inf. Model. 65:5567,
doi:10.1021/acs.jcim.4c02111) and the DAIS paper (Comput. Struct.
Biotechnol. J. 21:2950, doi:10.1016/j.csbj.2023.05.009).
"""

import logging
import os

import numpy as np

from adapted.common import io
from adapted.common.constants import (
    ADMIT_GATE,
    ID_GRID_POINTS,
    LOWESS_FRAC,
    MAD_K_OUT,
    MAD_SCALE,
)

logger = logging.getLogger(__name__)


def polar_transform(birth, death):
    """Return ``r = sqrt(b^2+d^2)`` and ``theta = atan2(d-b, b)``.

    ``arctan2`` is defined for ``b=0`` (theta = pi/2 when d>b), avoiding
    the original's division-by-zero singularity (EXPLORE-REPORT 3.3).
    """
    b = np.asarray(birth, dtype=np.float64)
    d = np.asarray(death, dtype=np.float64)
    if b.shape != d.shape or b.ndim != 1 or b.size == 0:
        raise ValueError(
            f"birth/death must be non-empty 1-D arrays of equal shape "
            f"(got {b.shape} and {d.shape})")
    r = np.sqrt(b * b + d * d)
    theta = np.arctan2(d - b, b)
    return r, theta


def mad_outlier_mask(values, scale=MAD_SCALE, k=MAD_K_OUT):
    """Return (outlier mask, diagnostics) for the DAIS 5-MAD rule.

    D-6 R-consult port of ``my_outlier`` from 07-pickup-point_vs_case.R:
    ``med = median(x)``, ``mad = median(|x-med|) * 0.67449``, values with
    ``x > med + 5*mad`` or ``x < med - 5*mad`` are outliers (strict
    inequalities; values equal to a bound are retained).  Non-finite values
    are also flagged.
    """
    arr = np.asarray(values, dtype=np.float64)
    if arr.ndim != 1:
        raise ValueError(f"values must be 1-D (got {arr.shape})")
    finite = np.isfinite(arr)
    if not np.any(finite):
        return np.ones(arr.shape, dtype=bool), {
            "median": None, "mad": None, "lower": None, "upper": None}
    med = float(np.median(arr[finite]))
    mad = float(np.median(np.abs(arr[finite] - med))) * float(scale)
    lower = med - float(k) * mad
    upper = med + float(k) * mad
    mask = ~finite | (arr < lower) | (arr > upper)
    return mask, {"median": med, "mad": mad,
                  "lower": float(lower), "upper": float(upper)}


def _linear_grid(x, y, x_grid):
    """Deterministic fallback: linear interpolation + endpoint extrapolation."""
    x = np.asarray(x, dtype=np.float64)
    y = np.asarray(y, dtype=np.float64)
    order = np.argsort(x, kind="mergesort")
    x = x[order]
    y = y[order]
    unique_x, unique_idx = np.unique(x, return_index=True)
    y = y[unique_idx]
    if unique_x.size == 1:
        return np.full(len(x_grid), float(y[0]), dtype=np.float64)
    out = np.interp(x_grid, unique_x, y)
    left = x_grid < unique_x[0]
    right = x_grid > unique_x[-1]
    if np.any(left):
        slope = ((y[1] - y[0]) / (unique_x[1] - unique_x[0]))
        out[left] = y[0] + slope * (x_grid[left] - unique_x[0])
    if np.any(right):
        slope = ((y[-1] - y[-2]) / (unique_x[-1] - unique_x[-2]))
        out[right] = y[-1] + slope * (x_grid[right] - unique_x[-1])
    return out


def lowess_on_grid(x, y, x_grid, frac=LOWESS_FRAC, outlier_mask=None):
    """LOWESS-resample one series onto ``x_grid`` (outliers excluded).

    Returns ``(values, info)``.  A deterministic linear fallback is used
    for fewer than three valid points or if statsmodels returns non-finite
    values; this keeps the machinery runnable on heavily truncated tracks
    without inventing matches.
    """
    x = np.asarray(x, dtype=np.float64)
    y = np.asarray(y, dtype=np.float64)
    x_grid = np.asarray(x_grid, dtype=np.float64)
    if x.shape != y.shape or x.ndim != 1:
        raise ValueError("x and y must be 1-D arrays of equal shape")
    if outlier_mask is None:
        outlier_mask = np.zeros(x.shape, dtype=bool)
    outlier_mask = np.asarray(outlier_mask, dtype=bool)
    valid = ~outlier_mask & np.isfinite(x) & np.isfinite(y)
    xv = x[valid]
    yv = y[valid]
    info = {"n_valid": int(xv.size), "frac_requested": float(frac),
            "frac_used": None, "fallback": None}
    if xv.size == 0:
        info["fallback"] = "no valid samples"
        return np.zeros(x_grid.shape, dtype=np.float64), info
    if xv.size < 3 or np.unique(xv).size < 2:
        info["fallback"] = "linear" if xv.size >= 2 else "constant"
        return _linear_grid(xv, yv, x_grid), info

    # A LOWESS window should contain at least ~3 points; short truncated
    # tracks get a wider effective fraction (documented fallback).
    frac_used = max(float(frac), min(1.0, 3.0 / float(xv.size)))
    info["frac_used"] = frac_used
    try:
        import statsmodels.api as sm
        # Fit at the observed abscissae, then interpolate onto the common
        # grid.  The direct xvals= path of statsmodels 0.14 returns NaNs
        # when a grid point coincides with an observed x (a boundary /
        # zero-distance defect), so the documented resample is a LOWESS
        # fit followed by deterministic linear interpolation.
        fitted = sm.nonparametric.lowess(
            yv, xv, frac=frac_used, it=0, return_sorted=True)
        fitted = np.asarray(fitted, dtype=np.float64)
        if fitted.ndim != 2 or fitted.shape[1] != 2:
            raise ValueError(f"unexpected LOWESS output shape {fitted.shape}")
        if not np.all(np.isfinite(fitted)):
            raise ValueError("non-finite LOWESS fit")
        values = _linear_grid(fitted[:, 0], fitted[:, 1], x_grid)
        if values.shape != x_grid.shape or not np.all(np.isfinite(values)):
            raise ValueError("non-finite LOWESS output")
        return values, info
    except Exception as exc:
        logger.warning("LOWESS fallback (%s); using linear interpolation",
                       exc)
        info["fallback"] = f"linear ({type(exc).__name__})"
        return _linear_grid(xv, yv, x_grid), info


def score_series(case_birth, case_death, ctrl_birth, ctrl_death,
                 case="case", control="control", pair_id=1, dim=1,
                 n_frames=None, x_grid=None):
    """Score one matched pair of tracked birth/death series.

    Parameters
    ----------
    case_birth, case_death, ctrl_birth, ctrl_death : array-like
        Per-frame matched values; index 0 is frame 1.  The two arms may
        have different lengths (tracking stops independently), but each
        starts at frame 1.
n_frames : int or None
        Optional upper cap on the common frame-time grid (the arm length
        in the runbook).  By default the grid is
        ``linspace(1, min(n_case, n_ctrl), ID_GRID_POINTS)``: the
        overlapping observed range, with no extrapolation into post-stop
        NA frames.
    x_grid : array-like or None
        Explicit common grid (overrides the observed-range default).

    Returns
    -------
    dict with the handoff fields plus diagnostic grids/outlier indices.
    """
    cb = np.asarray(case_birth, dtype=np.float64)
    cd = np.asarray(case_death, dtype=np.float64)
    kb = np.asarray(ctrl_birth, dtype=np.float64)
    kd = np.asarray(ctrl_death, dtype=np.float64)
    if cb.shape != cd.shape or cb.ndim != 1 or cb.size == 0:
        raise ValueError("case birth/death must be non-empty 1-D equals")
    if kb.shape != kd.shape or kb.ndim != 1 or kb.size == 0:
        raise ValueError("control birth/death must be non-empty 1-D equals")

    case_r, case_theta = polar_transform(cb, cd)
    ctrl_r, ctrl_theta = polar_transform(kb, kd)
    r0 = float(case_r[0])
    if not np.isfinite(r0) or r0 <= 0.0:
        raise ValueError(f"pair {pair_id}: case r0 must be positive finite "
                         f"(got {r0!r})")
    y_case = case_r / r0
    y_ctrl = ctrl_r / r0
    theta0_case = float(case_theta[0])
    theta0_ctrl = float(ctrl_theta[0])
    z_case = case_theta - theta0_case
    z_ctrl = ctrl_theta - theta0_ctrl

    case_y_out, case_y_info = mad_outlier_mask(y_case)
    ctrl_y_out, ctrl_y_info = mad_outlier_mask(y_ctrl)
    case_z_out, case_z_info = mad_outlier_mask(z_case)
    ctrl_z_out, ctrl_z_info = mad_outlier_mask(z_ctrl)

    if x_grid is None:
        # Common observed range only: a tracked series is NA after its
        # first unmatched frame, so evaluating past min(n_case, n_ctrl)
        # would extrapolate invented signal (see module docstring).
        observed_end = int(min(cb.size, kb.size))
        if n_frames is not None:
            observed_end = min(observed_end, int(n_frames))
        if observed_end < 1:
            raise ValueError("observed grid endpoint must be >= 1")
        x_grid = np.linspace(
            1.0, float(observed_end), int(ID_GRID_POINTS))
    else:
        x_grid = np.asarray(x_grid, dtype=np.float64)
        if x_grid.ndim != 1 or x_grid.size == 0:
            raise ValueError("x_grid must be non-empty 1-D")

    case_x = np.arange(1, cb.size + 1, dtype=np.float64)
    ctrl_x = np.arange(1, kb.size + 1, dtype=np.float64)
    y_case_grid, case_y_lowess = lowess_on_grid(
        case_x, y_case, x_grid, frac=LOWESS_FRAC,
        outlier_mask=case_y_out)
    y_ctrl_grid, ctrl_y_lowess = lowess_on_grid(
        ctrl_x, y_ctrl, x_grid, frac=LOWESS_FRAC,
        outlier_mask=ctrl_y_out)
    z_case_grid, case_z_lowess = lowess_on_grid(
        case_x, z_case, x_grid, frac=LOWESS_FRAC,
        outlier_mask=case_z_out)
    z_ctrl_grid, ctrl_z_lowess = lowess_on_grid(
        ctrl_x, z_ctrl, x_grid, frac=LOWESS_FRAC,
        outlier_mask=ctrl_z_out)

    id_score = float(np.sum(y_case_grid - y_ctrl_grid))
    y_case_1 = float(y_case_grid[0])
    y_ctrl_1 = float(y_ctrl_grid[0])
    admitted = bool(abs(y_case_1 - y_ctrl_1) < float(ADMIT_GATE))
    return {
        "case": str(case),
        "control": str(control),
        "pair_id": int(pair_id),
        "dim": int(dim),
        "id_score": id_score,
        "y_case_1": y_case_1,
        "y_ctrl_1": y_ctrl_1,
        "admitted": admitted,
        "r0": r0,
        "theta0_case": theta0_case,
        "theta0_ctrl": theta0_ctrl,
        "x_grid": np.asarray(x_grid, dtype=np.float64),
        "y_case_grid": np.asarray(y_case_grid, dtype=np.float64),
        "y_ctrl_grid": np.asarray(y_ctrl_grid, dtype=np.float64),
        "z_case_grid": np.asarray(z_case_grid, dtype=np.float64),
        "z_ctrl_grid": np.asarray(z_ctrl_grid, dtype=np.float64),
        "y_case_raw": np.asarray(y_case, dtype=np.float64),
        "y_ctrl_raw": np.asarray(y_ctrl, dtype=np.float64),
        "z_case_raw": np.asarray(z_case, dtype=np.float64),
        "z_ctrl_raw": np.asarray(z_ctrl, dtype=np.float64),
        "case_y_outliers": np.flatnonzero(case_y_out).astype(np.int64),
        "ctrl_y_outliers": np.flatnonzero(ctrl_y_out).astype(np.int64),
        "case_z_outliers": np.flatnonzero(case_z_out).astype(np.int64),
        "ctrl_z_outliers": np.flatnonzero(ctrl_z_out).astype(np.int64),
        "case_y_mad": case_y_info,
        "ctrl_y_mad": ctrl_y_info,
        "case_z_mad": case_z_info,
        "ctrl_z_mad": ctrl_z_info,
        "case_y_lowess": case_y_lowess,
        "ctrl_y_lowess": ctrl_y_lowess,
        "case_z_lowess": case_z_lowess,
        "ctrl_z_lowess": ctrl_z_lowess,
    }


def score_pairs(pairs, n_frames=None):
    """Score all matched pairs; unmatched case features are skipped.

    Returns ``(scores, skipped)`` where ``skipped`` records pair_id and
    reason (unmatched control or scoring error) rather than silently
    dropping novel features.
    """
    scores = []
    skipped = []
    for pair in pairs:
        if not pair.matched:
            skipped.append({"pair_id": int(pair.pair_id),
                            "reason": "unmatched control (novel feature)"})
            continue
        try:
            scores.append(score_series(
                pair.case_series["birth"], pair.case_series["death"],
                pair.control_series["birth"],
                pair.control_series["death"],
                case=pair.case, control=pair.control,
                pair_id=pair.pair_id, dim=pair.dim,
                n_frames=n_frames))
        except Exception as exc:
            logger.warning("pair %d scoring failed: %s", pair.pair_id, exc)
            skipped.append({"pair_id": int(pair.pair_id),
                            "reason": f"{type(exc).__name__}: {exc}"})
    scores.sort(key=lambda s: s["pair_id"])
    return scores, skipped


def score_rows(scores):
    """Project score dicts onto the ``id_features`` handoff columns."""
    rows = []
    for score in scores:
        rows.append({
            "case": score["case"],
            "control": score["control"],
            "pair_id": int(score["pair_id"]),
            "dim": int(score["dim"]),
            "id_score": float(score["id_score"]),
            "y_case_1": float(score["y_case_1"]),
            "y_ctrl_1": float(score["y_ctrl_1"]),
            "admitted": bool(score["admitted"]),
        })
    return rows


def write_id_series(path, scores):
    """Write diagnostic y/z grids and outlier indices to a compressed NPZ."""
    n = len(scores)
    grid_len = int(ID_GRID_POINTS)
    payload = {
        "pair_id": np.asarray([s["pair_id"] for s in scores],
                              dtype=np.int64),
        "dim": np.asarray([s["dim"] for s in scores], dtype=np.int64),
        "id_score": np.asarray([s["id_score"] for s in scores],
                               dtype=np.float64),
        "admitted": np.asarray([s["admitted"] for s in scores],
                               dtype=bool),
        "r0": np.asarray([s["r0"] for s in scores], dtype=np.float64),
        "y_case_1": np.asarray([s["y_case_1"] for s in scores],
                               dtype=np.float64),
        "y_ctrl_1": np.asarray([s["y_ctrl_1"] for s in scores],
                               dtype=np.float64),
        "x_grid": (np.asarray(scores[0]["x_grid"], dtype=np.float64)
                   if n else np.linspace(1.0, 1.0, grid_len)),
        "y_case_grid": np.asarray(
            [s["y_case_grid"] for s in scores], dtype=np.float64
        ).reshape(n, grid_len),
        "y_ctrl_grid": np.asarray(
            [s["y_ctrl_grid"] for s in scores], dtype=np.float64
        ).reshape(n, grid_len),
        "z_case_grid": np.asarray(
            [s["z_case_grid"] for s in scores], dtype=np.float64
        ).reshape(n, grid_len),
        "z_ctrl_grid": np.asarray(
            [s["z_ctrl_grid"] for s in scores], dtype=np.float64
        ).reshape(n, grid_len),
    }
    for key in ("case_y_outliers", "ctrl_y_outliers",
                "case_z_outliers", "ctrl_z_outliers"):
        flat = []
        offsets = [0]
        for score in scores:
            flat.extend(int(v) for v in score[key])
            offsets.append(len(flat))
        payload[key] = np.asarray(flat, dtype=np.int64)
        payload[key + "_offsets"] = np.asarray(offsets, dtype=np.int64)
    parent = os.path.dirname(os.path.abspath(path))
    os.makedirs(parent, exist_ok=True)
    with open(path, "wb") as handle:
        np.savez_compressed(handle, **payload)
    return path


def write_id_outputs(out_dir, scores, skipped=None):
    """Write ``id_features.csv``, top-+/-20 tables and ``id_series.npz``."""
    os.makedirs(out_dir, exist_ok=True)
    rows = score_rows(scores)
    features_path = os.path.join(out_dir, "id_features.csv")
    io.write_table(features_path, "id_features", rows)

    by_desc = sorted(scores, key=lambda s: (-s["id_score"], s["pair_id"]))
    by_asc = sorted(scores, key=lambda s: (s["id_score"], s["pair_id"]))
    pos_path = os.path.join(out_dir, "id_top20_positive.csv")
    neg_path = os.path.join(out_dir, "id_top20_negative.csv")
    io.write_table(pos_path, "id_features", score_rows(by_desc[:20]))
    io.write_table(neg_path, "id_features", score_rows(by_asc[:20]))
    series_path = write_id_series(os.path.join(out_dir, "id_series.npz"),
                                  scores)
    if skipped:
        logger.info("ID scoring: %d scored, %d skipped/unmatched",
                    len(scores), len(skipped))
    return {
        "id_features": features_path,
        "id_top20_positive": pos_path,
        "id_top20_negative": neg_path,
        "id_series": series_path,
    }


def distribution_summary(scores, quantiles=(0.0, 0.25, 0.5, 0.75, 0.9,
                                            0.95, 0.99, 1.0)):
    """Signed/absolute ID distribution summary for pair/null reports."""
    values = np.asarray([s["id_score"] for s in scores], dtype=np.float64)
    admitted = np.asarray([s["admitted"] for s in scores], dtype=bool)
    result = {
        "n_scored": int(values.size),
        "n_admitted": int(np.sum(admitted)),
        "quantile_method": "numpy.quantile linear (default)",
        "quantiles_requested": [float(q) for q in quantiles],
    }
    for label, subset in (("all", values),
                          ("admitted", values[admitted])):
        if subset.size:
            abs_q = np.quantile(np.abs(subset), quantiles)
            signed_q = np.quantile(subset, quantiles)
            result[f"abs_id_{label}"] = {
                str(q): float(v) for q, v in zip(quantiles, abs_q)}
            result[f"signed_id_{label}"] = {
                str(q): float(v) for q, v in zip(quantiles, signed_q)}
        else:
            result[f"abs_id_{label}"] = None
            result[f"signed_id_{label}"] = None
    return result