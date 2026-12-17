"""Multi-run FF averaging with the notebook >1-SD outlier rule (M3 Task 2).

Rule (M3-PLAN Task 2; ``CrypToth.ipynb`` cells 28-29; EXPLORE-REPORT
section 5 / 8.4):

1. group per-run ``ff_scores`` rows by run;
2. run statistic = Tot.Count = sum of per-hotspot Count within the run;
3. mean-of-means and SD over the run Tot.Counts;
4. drop runs whose Tot.Count deviates **strictly more than**
   ``MULTIRUN_SD_DROP`` SD from the mean-of-means;
5. final per-hotspot FF = mean of the retained runs' Cor.Score, written
   as ``ff_score_notebook_rule``.

The exact final retained-score formula is defined only in the missing
upstream ``Estimate-Average-Scores.R``; the implementation follows the
notebook text and is labelled **documented-approximation** in the output
provenance (EXPLORE-REPORT 8.4).

References: Koseki et al. 2025 (J. Chem. Inf. Model. 65:5567,
doi:10.1021/acs.jcim.4c02111) and the DAIS paper (Comput. Struct.
Biotechnol. J. 21:2950, doi:10.1016/j.csbj.2023.05.009).  Clean-room
implementation from the notebook/method description; no AGPL source text
copied.

Deviations: sample SD (ddof=1, the usual ``sd`` convention) over run
Tot.Counts; a single run has SD defined as 0 and passes through
unchanged; spots absent from a retained run are averaged over the
retained runs that contain them (logged), and a spot present only in
dropped runs is emitted as 0.0 with a warning (never NaN).
"""

import csv
import logging
import os

import numpy as np
import pandas as pd

from adapted.common import io
from adapted.pyffscore import (
    MULTIRUN_RULE_LABEL,
    MULTIRUN_RULE_NOTE,
    MULTIRUN_SD_DROP,
)

logger = logging.getLogger(__name__)

AVERAGED_FIELDS = ["spot_id", MULTIRUN_RULE_LABEL]
RUN_STATS_FIELDS = ["run", "tot_count", "abs_deviation", "retained"]


def load_ff_score_tables(paths):
    """Read one or more schema-valid ``ff_scores.csv`` files.

    A file without the optional ``run`` column is treated as one run and
    labelled ``run<N>`` by position.  Multiple files may carry several
    runs each; the same run label may span files only if spot_ids are
    disjoint (otherwise the input is ambiguous and rejected).
    """
    if not paths:
        raise ValueError("no ff_scores CSVs supplied")

    frames = []
    for index, path in enumerate(paths, start=1):
        rows = io.read_table(path, "ff_scores")
        frame = pd.DataFrame(rows)
        if frame.empty:
            frame = pd.DataFrame(columns=io.schema_fields("ff_scores"))
        if "run" not in frame.columns:
            frame["run"] = f"run{index}"
            logger.info("ff_scores %s has no run column; treating it as "
                        "single run %r", path, f"run{index}")
        else:
            frame["run"] = frame["run"].astype(str)
        frame["source_csv"] = os.path.normpath(path)
        frames.append(frame)

    combined = pd.concat(frames, ignore_index=True)
    duplicates = combined.duplicated(["run", "spot_id"])
    if duplicates.any():
        bad = combined.loc[duplicates, ["run", "spot_id"]].to_dict("records")
        raise ValueError(
            f"ff_scores: duplicate (run, spot_id) rows across inputs: {bad}")
    logger.info("loaded %d ff_scores rows from %d file(s): %d run(s), "
                "%d spot(s)", len(combined), len(paths),
                combined["run"].nunique(), combined["spot_id"].nunique())
    return combined


def compute_run_statistics(ff_rows, sd_drop=MULTIRUN_SD_DROP):
    """Per-run Tot.Count, mean-of-means, SD and outlier flags.

    Returns ``(stats_frame, meta)`` where ``stats_frame`` has columns
    ``run, tot_count, abs_deviation, retained`` and ``meta`` carries the
    mean/SD/threshold/retained/dropped run lists for provenance.
    """
    if ff_rows.empty:
        raise ValueError("no ff_scores rows to average")

    tot_count = ff_rows.groupby("run")["count"].sum().astype(float).sort_index()
    n_runs = int(len(tot_count))
    mean_of_means = float(tot_count.mean())
    sd = float(tot_count.std(ddof=1)) if n_runs > 1 else 0.0
    if not np.isfinite(sd):
        sd = 0.0
    deviation = (tot_count - mean_of_means).abs()
    if n_runs > 1:
        dropped = deviation > float(sd_drop) * sd
    else:
        dropped = pd.Series(False, index=tot_count.index)
    retained = ~dropped

    stats = pd.DataFrame({
        "run": tot_count.index.astype(str),
        "tot_count": tot_count.to_numpy(dtype=float),
        "abs_deviation": deviation.to_numpy(dtype=float),
        "retained": retained.to_numpy(dtype=bool),
    })
    retained_runs = stats.loc[stats["retained"], "run"].tolist()
    dropped_runs = stats.loc[~stats["retained"], "run"].tolist()
    for row in stats.to_dict("records"):
        logger.info("multi-run: run=%s Tot.Count=%.10g |dev|=%.10g "
                    "retained=%s", row["run"], row["tot_count"],
                    row["abs_deviation"],
                    "yes" if row["retained"] else "NO (outlier)")
    logger.info("multi-run: mean-of-means=%.10g SD=%.10g threshold=%.10g "
                "(ddof=1); retained %d/%d runs; dropped=%s",
                mean_of_means, sd, float(sd_drop) * sd, len(retained_runs),
                n_runs, dropped_runs)

    meta = {
        "n_runs": n_runs,
        "mean_of_means_tot_count": mean_of_means,
        "sd_tot_count": sd,
        "sd_drop": float(sd_drop),
        "drop_threshold": float(sd_drop) * sd,
        "retained_runs": retained_runs,
        "dropped_runs": dropped_runs,
    }
    return stats, meta


def average_retained_runs(ff_rows, stats):
    """Average retained runs' Cor.Score per hotspot.

    Returns ``(averaged_frame, per_spot_runs)`` where the frame has
    ``spot_id`` and ``ff_score_notebook_rule`` columns and
    ``per_spot_runs`` maps spot_id -> number of retained runs averaged.
    """
    retained_runs = stats.loc[stats["retained"], "run"].tolist()
    if not retained_runs:
        raise ValueError("multi-run: no runs retained; refusing to emit "
                         "an empty FF table")
    retained_rows = ff_rows[ff_rows["run"].isin(retained_runs)]

    grouped = retained_rows.groupby("spot_id")["cor_score"]
    means = grouped.mean()
    per_spot_runs = grouped.size().astype(int).to_dict()

    all_spots = sorted(int(s) for s in ff_rows["spot_id"].unique())
    means = means.reindex(all_spots)
    missing = [int(s) for s in means.index[means.isna()]]
    if missing:
        logger.warning("multi-run: spots %s occur only in dropped runs; "
                       "emitting 0.0 (no retained-run Cor.Score)", missing)
        means = means.fillna(0.0)

    averaged = pd.DataFrame({
        "spot_id": [int(s) for s in means.index],
        MULTIRUN_RULE_LABEL: [float(v) for v in means.to_numpy()],
    })
    for row in averaged.to_dict("records"):
        logger.info("multi-run: spot %s final FF (%s) = %.10g "
                    "(mean of %d retained run(s))", row["spot_id"],
                    MULTIRUN_RULE_LABEL, row[MULTIRUN_RULE_LABEL],
                    per_spot_runs.get(row["spot_id"], 0))
    return averaged, per_spot_runs


def write_averaged_scores(path, averaged):
    """Write the averaged table (M3-local extension of the FF handoff).

    The shared ``ff_scores`` schema has no ``ff_score_notebook_rule``
    field and is frozen for M3, so this final table is written directly
    with the stdlib csv module.  All *input* tables still flow through
    ``common.io`` validators.
    """
    parent = os.path.dirname(os.path.abspath(path))
    os.makedirs(parent, exist_ok=True)
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=AVERAGED_FIELDS,
                                extrasaction="raise")
        writer.writeheader()
        for row in averaged.to_dict("records"):
            writer.writerow({
                "spot_id": int(row["spot_id"]),
                MULTIRUN_RULE_LABEL: repr(float(row[MULTIRUN_RULE_LABEL])),
            })
    return path


def write_run_stats(path, stats):
    """Write per-run Tot.Count / deviation / retained flags (CSV)."""
    parent = os.path.dirname(os.path.abspath(path))
    os.makedirs(parent, exist_ok=True)
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=RUN_STATS_FIELDS,
                                extrasaction="raise")
        writer.writeheader()
        for row in stats.to_dict("records"):
            writer.writerow({
                "run": str(row["run"]),
                "tot_count": repr(float(row["tot_count"])),
                "abs_deviation": repr(float(row["abs_deviation"])),
                "retained": "true" if row["retained"] else "false",
            })
    return path


def average_ff_scores(paths, sd_drop=MULTIRUN_SD_DROP):
    """Convenience pipeline: ff_scores CSVs -> (averaged, stats, meta)."""
    ff_rows = load_ff_score_tables(paths)
    stats, meta = compute_run_statistics(ff_rows, sd_drop=sd_drop)
    averaged, per_spot_runs = average_retained_runs(ff_rows, stats)
    meta = dict(meta)
    meta["per_spot_retained_runs"] = {
        str(k): int(v) for k, v in per_spot_runs.items()
    }
    return averaged, stats, meta