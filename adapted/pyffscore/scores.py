"""Per-hotspot Count / Ave.Score / Cor.Score (M3 Task 1).

Formulas (EXPLORE-REPORT section 5; M3-PLAN Task 1), for one run:

* **Count** = sum over the hotspot's counted residues of the number of
  retained feature rows containing that residue (a residue in two
  retained rows counts twice);
* **Ave.Score** = unweighted mean of the per-residue mean |ID| over the
  hotspot's *counted* residues (residues with Count contribution > 0);
* **Cor.Score** = Count * Ave.Score / N_residues(hotspot), where
  N_residues is the number of unique patch residues of the hotspot.

A hotspot with zero counted residues gets Count = Ave.Score = Cor.Score
= 0.0 and an explicit log line (never NaN).

References: Koseki et al. 2025 (J. Chem. Inf. Model. 65:5567,
doi:10.1021/acs.jcim.4c02111) and the DAIS paper (Comput. Struct.
Biotechnol. J. 21:2950, doi:10.1016/j.csbj.2023.05.009).  Clean-room
implementation from the method description; no AGPL source text copied.

Deviations: Ave.Score follows the M3-PLAN / EXPLORE-REPORT-section-5
*unweighted* mean over counted residues.  A read-only cross-check of the
original ``PU-Change-Point.R`` (not ported; see SUMMARY-M3) shows the
original computes a Count-weighted residue mean; that semantic difference
is recorded for M4 and does not change the plan-specified formula here.
The |ID| scale itself is LOWESS-smoothed (D-3) and must be re-verified on
pilot data (D-8).
"""

import logging

import pandas as pd

from adapted.common import io
from adapted.pyffscore import ID_RETENTION_MIN

logger = logging.getLogger(__name__)

HOTSPOT_RESIDUES_FIELDS = io.schema_fields("hotspot_residues")
FF_SCORE_FIELDS = ["spot_id", "count", "ave_score", "cor_score"]


def read_hotspot_residues(path):
    """Read + schema-validate ``hotspot_residues.csv`` into a DataFrame.

    Duplicate ``(spot_id, resid)`` rows are collapsed so N_residues and
    Count are not inflated by repeated patch entries.
    """
    rows = io.read_table(path, "hotspot_residues")
    frame = pd.DataFrame(rows, columns=HOTSPOT_RESIDUES_FIELDS)
    n_dup = int(frame.duplicated(["spot_id", "resid"]).sum())
    if n_dup:
        logger.warning("hotspot_residues: collapsed %d duplicate "
                       "(spot_id,resid) rows", n_dup)
        frame = frame.drop_duplicates(["spot_id", "resid"])
    return frame


def compute_ff_scores(residue_stats, hotspot_residues, run=None):
    """Compute Count / Ave.Score / Cor.Score per hotspot.

    Parameters
    ----------
    residue_stats : pandas.DataFrame
        Output of :func:`adapted.pyffscore.join.per_residue_stats`
        (``resid``, ``mean_abs_id``, ``n_retained_features``).
    hotspot_residues : pandas.DataFrame
        Validated ``hotspot_residues`` table.
    run : str or None
        Optional run label; when given, an extra ``run`` column is added
        (schema ``ff_scores`` optional field).

    Returns
    -------
    pandas.DataFrame with ``spot_id, count, ave_score, cor_score`` (+ run).
    """
    stats_cols = ["resid", "mean_abs_id", "n_retained_features"]
    stats = residue_stats[stats_cols] if not residue_stats.empty else \
        pd.DataFrame({
            "resid": pd.Series(dtype="int64"),
            "mean_abs_id": pd.Series(dtype="float64"),
            "n_retained_features": pd.Series(dtype="int64"),
        })

    rows = []
    for spot_id, group in hotspot_residues.groupby("spot_id", sort=True):
        resids = group[["resid"]].drop_duplicates()
        n_residues = int(len(resids))
        merged = resids.merge(stats, on="resid", how="left")
        multiplicity = merged["n_retained_features"].fillna(0).astype("int64")
        counted = multiplicity > 0
        n_counted = int(counted.sum())
        count = int(multiplicity.loc[counted].sum())
        if n_counted:
            ave_score = float(merged.loc[counted, "mean_abs_id"].mean())
        else:
            ave_score = 0.0
        if n_residues > 0:
            cor_score = float(count * ave_score / n_residues)
        else:  # defensive: a hotspot row with no residues cannot occur
            cor_score = 0.0
            logger.warning("spot %s has zero patch residues; Cor.Score set "
                           "to 0.0", spot_id)

        if n_counted == 0:
            logger.info("FF spot %s: ZERO counted residues "
                        "(N_residues=%d) -> Count=0, Ave.Score=0, "
                        "Cor.Score=0 (no NaN)", spot_id, n_residues)
        else:
            logger.info("FF spot %s: N_residues=%d counted=%d Count=%d "
                        "Ave.Score=%.10g Cor.Score=%.10g", spot_id,
                        n_residues, n_counted, count, ave_score, cor_score)

        row = {
            "spot_id": int(spot_id),
            "count": count,
            "ave_score": float(ave_score),
            "cor_score": float(cor_score),
        }
        if run is not None:
            row["run"] = str(run)
        rows.append(row)

    columns = list(FF_SCORE_FIELDS)
    if run is not None:
        columns.append("run")
    scores = pd.DataFrame(rows, columns=columns)
    if not scores.empty:
        scores["spot_id"] = scores["spot_id"].astype("int64")
        scores["count"] = scores["count"].astype("int64")
        scores["ave_score"] = scores["ave_score"].astype(float)
        scores["cor_score"] = scores["cor_score"].astype(float)
    return scores


def write_ff_scores(path, scores):
    """Write per-run FF scores through the shared ``ff_scores`` schema."""
    rows = scores.to_dict(orient="records")
    return io.write_table(path, "ff_scores", rows)


def score_hotspots(id_features_csv, id_residues_csv, hotspot_residues_csv,
                   run=None, id_min=ID_RETENTION_MIN):
    """End-to-end Task-1 scoring from the three CSV handoffs."""
    from adapted.pyffscore.join import build_residue_table

    residue_stats, retained, expanded = build_residue_table(
        id_features_csv, id_residues_csv, id_min=id_min)
    hotspot_residues = read_hotspot_residues(hotspot_residues_csv)
    scores = compute_ff_scores(residue_stats, hotspot_residues, run=run)
    info = {
        "n_retained_features": int(len(retained)),
        "n_feature_residue_incidences": int(len(expanded)),
        "n_residues_with_retained_features": int(len(residue_stats)),
        "n_hotspots": int(len(scores)),
    }
    return scores, info