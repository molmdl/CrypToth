"""Acceptance-weighted FF counting variant (M5 Task 2).

This is the explicitly labeled methodological extension (DECISIONS D-5);
it never replaces the uniform published-method mirror.  It mirrors
:mod:`adapted.pyffscore.scores` but lets every retained
``(feature, residue)`` hit carry its WHAM acceptance context.

Formula delta (our contribution; deviation from Koseki et al. 2025
Eq. (2), doi:10.1021/acs.jcim.4c02111)
---------------------------------------------------------------
For one arm, let ``w_h`` be the hit weight of retained hit ``h`` (the
mean normalized WHAM weight of the arm frames whose participating C-alpha
set includes the hit's residue; see :mod:`adapted.weighting.run`).  Hit
weights are normalized to mean 1 over the retained hits, so the uniform
case has ``w_h == 1`` exactly and the formulas reduce to the M3
definitions.  For a hotspot with residue set ``R``:

* per residue ``r``: ``m_r`` = number of retained hits touching ``r``,
  ``W_r = sum_{h contains r} w_h`` (acceptance mass), and
  ``mean_abs_id_r`` = the M3 per-residue mean |ID|;
* **Count_w** = ``sum_{r in R} W_r`` (equals M3 Count when ``w_h == 1``);
* **Ave_w** = ``sum_{r in R, m_r>0} (W_r/m_r) * mean_abs_id_r /
  sum_{r in R, m_r>0} (W_r/m_r)`` — a weighted mean of the per-residue
  mean |ID| in which each residue is weighted by its *mean* hit weight.
  Using the per-residue mean (rather than the raw hit sum) is what makes
  the uniform case bit-identical to the M3 unweighted residue mean even
  when residues have different hit multiplicities;
* **Cor_w** = ``Count_w * Ave_w / N_residues`` and
  ``ff_score_weighted = Cor_w``.

A hotspot with no counted residues gets 0.0 in every column (never NaN).
The output CSV keeps the ``ff_scores`` column names (``count``,
``ave_score``, ``cor_score`` hold the weighted values) plus
``ff_score_weighted`` and ``run``; the uniform mirror is written
separately and is never overwritten.

References: Koseki et al. 2025 (J. Chem. Inf. Model. 65:5567,
doi:10.1021/acs.jcim.4c02111) and the DAIS paper (Comput. Struct.
Biotechnol. J. 21:2950, doi:10.1016/j.csbj.2023.05.009).  Clean-room
implementation; no AGPL source text copied.
"""

import csv
import logging
import os

import numpy as np
import pandas as pd

from adapted.pyffscore import scores as uniform_scores

logger = logging.getLogger(__name__)

RUN_LABEL = "machinery_null_weighted"
"""Variant label: no water controls exist; this is NOT method validation."""

WEIGHTED_FF_FIELDS = [
    "spot_id", "count", "ave_score", "cor_score",
    "ff_score_weighted", "run",
]


def _hit_weight_column(feature_hits):
    for name in ("hit_weight", "weight", "w_h"):
        if name in feature_hits.columns:
            return name
    raise ValueError(
        "featureHits must carry a hit-weight column "
        "('hit_weight', 'weight' or 'w_h')")


def normalize_hit_weights(weights):
    """Return hit weights scaled to mean 1 (uniform input -> exactly 1).

    Scaling is by the arithmetic mean, so a constant weight vector maps to
    exactly 1.0 and the weighted formulas become the M3 formulas.  An
    empty vector is returned unchanged.
    """
    w = np.asarray(weights, dtype=np.float64)
    if w.size == 0:
        return w
    if np.any(~np.isfinite(w)) or np.any(w < 0):
        raise ValueError("hit weights must be finite and non-negative")
    mean = float(w.mean())
    if mean <= 0.0:
        raise ValueError("hit weights must have a positive mean")
    return w / mean


def _uniform_scores(residue_stats, hotspot_residues, run):
    """Exact M3 path (bit-identical to pyffscore) for equal hit weights."""
    frame = uniform_scores.compute_ff_scores(
        residue_stats, hotspot_residues, run=run)
    frame["ff_score_weighted"] = frame["cor_score"].astype(float)
    return frame


def ffScoresWeighted(hotspotRows, residueRows, featureHits, run=RUN_LABEL):
    """Acceptance-weighted Count / Ave.Score / Cor.Score per hotspot.

    Parameters
    ----------
    hotspotRows : pandas.DataFrame
        Validated ``hotspot_residues`` table (``spot_id``, ``resid``,
        ``resname``); duplicate ``(spot_id, resid)`` rows are collapsed.
    residueRows : pandas.DataFrame
        Output of :func:`adapted.pyffscore.join.per_residue_stats`
        (``resid``, ``mean_abs_id``, ``n_retained_features``).
    featureHits : pandas.DataFrame
        One row per retained ``(feature, residue)`` incidence with
        ``resid``, ``abs_id`` and a hit-weight column (``hit_weight``,
        ``weight`` or ``w_h``).
    run : str or None
        Run/variant label (default ``machinery_null_weighted``).

    Returns
    -------
    pandas.DataFrame with ``spot_id, count, ave_score, cor_score,
    ff_score_weighted`` (+ ``run``).  ``count``/``ave_score``/
    ``cor_score`` hold the weighted Count_w/Ave_w/Cor_w; with equal hit
    weights they are bit-identical to
    :func:`adapted.pyffscore.scores.compute_ff_scores`.
    """
    hotspot = hotspotRows[["spot_id", "resid"]].drop_duplicates()
    hits = featureHits.copy()
    if hits.empty:
        hits = pd.DataFrame({
            "resid": pd.Series(dtype="int64"),
            "abs_id": pd.Series(dtype="float64"),
            "hit_weight": pd.Series(dtype="float64"),
        })
        weight_col = "hit_weight"
    else:
        weight_col = _hit_weight_column(hits)
        hits["resid"] = hits["resid"].astype("int64")
        hits["abs_id"] = hits["abs_id"].astype(float)
        hits[weight_col] = hits[weight_col].astype(float)

    weights = hits[weight_col].to_numpy(dtype=np.float64)
    # Exact uniform fast path: bit-identical to the M3 implementation.
    if weights.size == 0 or bool(np.all(weights == weights[0])):
        logger.info("weighted FF: uniform hit weights -> exact M3 path")
        return _uniform_scores(residueRows, hotspot, run)

    hits["_w"] = normalize_hit_weights(weights)
    per_residue = (
        hits.groupby("resid", as_index=False)["_w"]
        .agg(W_r="sum", m_r="size")
    )
    stats = residueRows[["resid", "mean_abs_id"]].copy()
    stats["resid"] = stats["resid"].astype("int64")
    per_residue = per_residue.merge(stats, on="resid", how="left",
                                    validate="one_to_one")
    missing = per_residue["mean_abs_id"].isna()
    if missing.any():
        # Should not occur when residueRows comes from the same hits; fall
        # back to the hit-level mean rather than emitting NaN.
        fallback = hits.groupby("resid")["abs_id"].mean()
        per_residue.loc[missing, "mean_abs_id"] = (
            per_residue.loc[missing, "resid"].map(fallback))
        logger.warning("weighted FF: %d residues missing from residueRows; "
                       "used hit-level mean |ID|", int(missing.sum()))
    per_residue["mean_hit_weight"] = (
        per_residue["W_r"] / per_residue["m_r"].astype(float))

    rows = []
    for spot_id, group in hotspot.groupby("spot_id", sort=True):
        resids = group[["resid"]].drop_duplicates()
        n_residues = int(len(resids))
        merged = resids.merge(per_residue, on="resid", how="left")
        counted = merged["m_r"].fillna(0).astype("int64") > 0
        n_counted = int(counted.sum())
        count_w = float(merged.loc[counted, "W_r"].sum())
        if n_counted:
            res_w = merged.loc[counted, "mean_hit_weight"].astype(float)
            ave_w = float(
                np.average(merged.loc[counted, "mean_abs_id"].astype(float),
                           weights=res_w))
        else:
            ave_w = 0.0
        cor_w = float(count_w * ave_w / n_residues) if n_residues else 0.0
        if n_counted == 0:
            logger.info("weighted FF spot %s: ZERO counted residues "
                        "(N_residues=%d) -> 0.0 (no NaN)",
                        spot_id, n_residues)
        else:
            logger.info("weighted FF spot %s: N_residues=%d counted=%d "
                        "Count_w=%.10g Ave_w=%.10g Cor_w=%.10g",
                        spot_id, n_residues, n_counted, count_w, ave_w,
                        cor_w)
        row = {
            "spot_id": int(spot_id),
            "count": count_w,
            "ave_score": ave_w,
            "cor_score": cor_w,
            "ff_score_weighted": cor_w,
        }
        if run is not None:
            row["run"] = str(run)
        rows.append(row)

    columns = ["spot_id", "count", "ave_score", "cor_score",
               "ff_score_weighted"]
    if run is not None:
        columns.append("run")
    out = pd.DataFrame(rows, columns=columns)
    if not out.empty:
        out["spot_id"] = out["spot_id"].astype("int64")
        for col in ("count", "ave_score", "cor_score",
                    "ff_score_weighted"):
            out[col] = out[col].astype(float)
    return out


def write_ff_scores_weighted(path, scores):
    """Write the weighted FF table (direct CSV; schema-compatible + extra).

    The shared ``ff_scores`` schema has no ``ff_score_weighted`` field and
    is frozen, so the table is written directly (same convention as
    :mod:`adapted.pyffscore.multirun`).
    """
    parent = os.path.dirname(os.path.abspath(path))
    os.makedirs(parent, exist_ok=True)
    fields = [f for f in WEIGHTED_FF_FIELDS if f in scores.columns]
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields,
                                extrasaction="raise")
        writer.writeheader()
        for row in scores.to_dict(orient="records"):
            payload = {}
            for field in fields:
                value = row[field]
                if field == "spot_id":
                    payload[field] = int(value)
                elif field == "run":
                    payload[field] = str(value)
                else:
                    payload[field] = repr(float(value))
            writer.writerow(payload)
    logger.info("Wrote %d weighted FF rows -> %s", len(scores), path)
    return path


def read_ff_scores_weighted(path):
    """Read a weighted FF CSV into a typed DataFrame."""
    frame = pd.read_csv(path)
    frame["spot_id"] = frame["spot_id"].astype("int64")
    for col in ("count", "ave_score", "cor_score", "ff_score_weighted"):
        frame[col] = frame[col].astype(float)
    if "run" in frame.columns:
        frame["run"] = frame["run"].astype(str)
    return frame


def write_weighted_multirun_csv(path, weighted_scores, uniform_scores):
    """Schema-valid adapter for the unchanged M3 multi-run rule.

    The frozen ``ff_scores`` schema cannot carry ``ff_score_weighted`` (or
    a fractional weighted Count), so the multi-run hand-off is written as
    a normal ``ff_scores`` table: ``cor_score`` holds the weighted Cor_w
    (the score column is the only parameter that changes), while ``count``
    keeps the uniform integer multiplicity so the Tot.Count outlier
    statistic stays comparable across variants.  The full weighted
    Count_w/Ave_w/Cor_w remain in ``ff_scores_weighted.csv``.
    """
    from adapted.common import io

    uniform_counts = uniform_scores[["spot_id", "count"]].copy()
    frame = weighted_scores[["spot_id", "ave_score", "cor_score"]].merge(
        uniform_counts, on="spot_id", how="left", validate="one_to_one")
    frame["count"] = frame["count"].fillna(0).astype("int64")
    frame["run"] = RUN_LABEL
    rows = frame[["spot_id", "count", "ave_score", "cor_score",
                  "run"]].to_dict(orient="records")
    return io.write_table(path, "ff_scores", rows)


__all__ = [
    "RUN_LABEL",
    "WEIGHTED_FF_FIELDS",
    "normalize_hit_weights",
    "ffScoresWeighted",
    "write_ff_scores_weighted",
    "read_ff_scores_weighted",
    "write_weighted_multirun_csv",
]