"""Retention, residue expansion and per-residue |ID| aggregation (M3 Task 1).

Implements the first half of the FF stage described in EXPLORE-REPORT
section 5 and M3-PLAN Task 1:

1. read ``id_features.csv`` through the shared schema validator;
2. keep rows with ``abs(id_score) >= ID_RETENTION_MIN`` (count and
   dropped-count logged);
3. expand retained feature rows to residues through ``id_residues.csv``
   (join keys: ``case``, ``pair_id``);
4. per residue, average |ID| over the retained feature rows touching it.

References: Koseki et al. 2025 (J. Chem. Inf. Model. 65:5567,
doi:10.1021/acs.jcim.4c02111) and the DAIS paper (Comput. Struct.
Biotechnol. J. 21:2950, doi:10.1016/j.csbj.2023.05.009).  Clean-room
implementation; no AGPL source text copied.

Deviations: the ID values come from our LOWESS-smoothed DAIS machinery
(D-3), so the paper's |ID| >= 5 retention threshold is a pilot-calibration
item (D-8).  ``admitted`` is carried by the schema but is NOT used as a
filter here: M3-PLAN specifies |ID| retention only.  Whether M4 should
restrict FF counting to admitted variation features is an open question.
"""

import logging

import pandas as pd

from adapted.common import io
from adapted.pyffscore import ID_RETENTION_MIN

logger = logging.getLogger(__name__)

ID_FEATURES_FIELDS = io.schema_fields("id_features")
ID_RESIDUES_FIELDS = io.schema_fields("id_residues")


def read_id_features(path):
    """Read + schema-validate ``id_features.csv`` into a DataFrame."""
    rows = io.read_table(path, "id_features")
    return pd.DataFrame(rows, columns=ID_FEATURES_FIELDS)


def read_id_residues(path):
    """Read + schema-validate ``id_residues.csv`` into a DataFrame."""
    rows = io.read_table(path, "id_residues")
    return pd.DataFrame(rows, columns=ID_RESIDUES_FIELDS)


def retain_id_features(id_features, id_min=ID_RETENTION_MIN):
    """Return retained feature rows (``abs(id_score) >= id_min``).

    Adds an ``abs_id`` column.  Logs retained and dropped counts; an empty
    input is valid and yields an empty frame with the same columns.
    """
    if id_features.empty:
        retained = id_features.copy()
        retained["abs_id"] = pd.Series(dtype="float64")
        logger.info("ID retention |ID| >= %g: 0 of 0 feature rows kept "
                    "(0 dropped; empty input)", float(id_min))
        return retained

    mask = id_features["id_score"].abs() >= float(id_min)
    retained = id_features.loc[mask].copy()
    retained["abs_id"] = retained["id_score"].abs().astype(float)
    n_total = int(len(id_features))
    n_kept = int(len(retained))
    n_dropped = n_total - n_kept
    logger.info("ID retention |ID| >= %g: kept %d of %d feature rows "
                "(%d dropped)", float(id_min), n_kept, n_total, n_dropped)
    if n_kept == 0:
        logger.info("ID retention: no rows passed the threshold; all "
                    "downstream FF scores will be zero")
    return retained


def expand_to_residues(retained, id_residues):
    """Expand retained feature rows to one row per (feature row, residue).

    Duplicate ``(case, pair_id, resid)`` attribution rows are collapsed so
    one feature row cannot count the same residue twice.  Retained feature
    rows with no residue attribution are logged and dropped from the
    expansion (they cannot contribute to any hotspot).
    """
    if retained.empty:
        out = retained.copy()
        out["resid"] = pd.Series(dtype="int64")
        return out

    residues = id_residues.drop_duplicates(["case", "pair_id", "resid"])
    n_dup = int(len(id_residues) - len(residues))
    if n_dup:
        logger.warning("id_residues: collapsed %d duplicate "
                       "(case,pair_id,resid) rows", n_dup)

    expanded = retained.merge(
        residues,
        on=["case", "pair_id"],
        how="left",
        indicator=True,
        validate="many_to_many",
    )
    missing = expanded["_merge"] == "left_only"
    n_missing = int(missing.sum())
    if n_missing:
        logger.warning("residue expansion: %d retained feature rows have "
                       "no id_residues attribution and contribute nothing",
                       n_missing)
    expanded = expanded.loc[~missing].drop(columns=["_merge"])
    expanded["resid"] = expanded["resid"].astype("int64")
    logger.info("residue expansion: %d (feature row, residue) incidences "
                "from %d retained feature rows", len(expanded),
                len(retained))
    return expanded


def per_residue_stats(expanded):
    """Per-residue mean |ID| and retained-feature multiplicity.

    Returns a DataFrame with ``resid``, ``mean_abs_id`` and
    ``n_retained_features``.  ``n_retained_features`` is the number of
    retained feature rows containing the residue (the FF Count
    contribution of that residue).
    """
    columns = ["resid", "mean_abs_id", "n_retained_features"]
    if expanded.empty:
        return pd.DataFrame({
            "resid": pd.Series(dtype="int64"),
            "mean_abs_id": pd.Series(dtype="float64"),
            "n_retained_features": pd.Series(dtype="int64"),
        })

    n_cases = int(expanded["case"].nunique()) if "case" in expanded else 0
    if n_cases > 1:
        logger.warning("residue aggregation pools %d cases; FF is defined "
                       "per probe/run (one case arm per id_features file)",
                       n_cases)

    stats = (
        expanded.groupby("resid", as_index=False)["abs_id"]
        .agg(mean_abs_id="mean", n_retained_features="size")
    )
    stats["resid"] = stats["resid"].astype("int64")
    stats["mean_abs_id"] = stats["mean_abs_id"].astype(float)
    stats["n_retained_features"] = stats["n_retained_features"].astype("int64")
    stats = stats[columns].sort_values("resid").reset_index(drop=True)
    logger.info("per-residue aggregation: %d residues touched by retained "
                "features", len(stats))
    return stats


def build_residue_table(id_features_csv, id_residues_csv,
                        id_min=ID_RETENTION_MIN):
    """Convenience pipeline: CSVs -> (residue_stats, retained, expanded)."""
    id_features = read_id_features(id_features_csv)
    id_residues = read_id_residues(id_residues_csv)
    retained = retain_id_features(id_features, id_min=id_min)
    expanded = expand_to_residues(retained, id_residues)
    stats = per_residue_stats(expanded)
    return stats, retained, expanded