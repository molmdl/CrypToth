"""CLI for the pyffscore stage (M3).

Task-1 scoring (ID features + residues + hotspot residues -> FF scores)::

    python -m adapted.pyffscore.run \
        --id-features-csv adapted/out/dais/lig1/id_features.csv \
        --id-residues-csv adapted/out/dais/lig1/id_residues.csv \
        --hotspot-residues-csv adapted/out/hotspot/lig1/hotspot_residues.csv \
        --run t0 --out adapted/out/pyff/lig1_t0

Task-2 multi-run averaging (one or more ff_scores CSVs)::

    python -m adapted.pyffscore.run \
        --ff-scores-csvs adapted/out/pyff/lig1_t0/ff_scores.csv \
                       adapted/out/pyff/lig1_t1/ff_scores.csv \
        --out adapted/out/pyff/lig1_averaged

Every run writes its log and artifacts under ``--out`` and the
provenance JSON (``params_pyffscore.json``) **last** (DECISIONS D-10).
The provenance includes the retention value, the multi-run rule label
(``ff_score_notebook_rule``) and the documented-approximation note.

References: Koseki et al. 2025 (J. Chem. Inf. Model. 65:5567,
doi:10.1021/acs.jcim.4c02111) and the DAIS paper (Comput. Struct.
Biotechnol. J. 21:2950, doi:10.1016/j.csbj.2023.05.009).  Clean-room
implementation; no AGPL source text copied.

Deviations: LOWESS-smoothed ID scale makes |ID| >= 5 a pilot-calibration
item (D-8); multi-run averaging is a documented approximation
(``Estimate-Average-Scores.R`` missing upstream).
"""

import argparse
import logging
import os
import time

from adapted.common.provenance import (
    base_run_params,
    setup_logging,
    write_params_json,
)
from adapted.pyffscore import (
    AVE_SCORE_DEFINITION,
    ID_RETENTION_MIN,
    LOCAL_CONSTANT_FALLBACK,
    MULTIRUN_RULE_LABEL,
    MULTIRUN_RULE_NOTE,
    MULTIRUN_SD_DROP,
)

logger = logging.getLogger(__name__)


def build_parser():
    parser = argparse.ArgumentParser(
        description="pyffscore: ID change-points -> hotspot FF scores "
                    "(pure-Python CrypToth adaptation)")
    parser.add_argument("--id-features-csv",
                        help="Task 1: id_features.csv (common schema)")
    parser.add_argument("--id-residues-csv",
                        help="Task 1: id_residues.csv (common schema)")
    parser.add_argument("--hotspot-residues-csv",
                        help="Task 1: hotspot_residues.csv (common schema)")
    parser.add_argument("--run", default="run1",
                        help="Task 1: run label written to ff_scores.csv "
                             "(default: run1)")
    parser.add_argument("--ff-scores-csvs", nargs="+", default=None,
                        help="Task 2: one or more ff_scores.csv files "
                             "(with or without the optional run column)")
    parser.add_argument("--id-retention-min", type=float,
                        default=ID_RETENTION_MIN,
                        help="Task 1: |ID| retention threshold "
                             f"(default: {ID_RETENTION_MIN}; D-8 pilot "
                             "calibration item)")
    parser.add_argument("--multirun-sd-drop", type=float,
                        default=MULTIRUN_SD_DROP,
                        help="Task 2: outlier threshold in SD "
                             f"(default: {MULTIRUN_SD_DROP})")
    parser.add_argument(
        "--out", default=None,
        help="output directory (default: adapted/out/pyff/score or "
             "adapted/out/pyff/multirun, by mode)")
    parser.add_argument("--quiet", action="store_true",
                        help="suppress console logging (file log remains)")
    return parser


def _constants_dict(id_retention_min, sd_drop):
    return {
        "ID_RETENTION_MIN": float(id_retention_min),
        "MULTIRUN_SD_DROP": float(sd_drop),
        "LOCAL_CONSTANT_FALLBACK": bool(LOCAL_CONSTANT_FALLBACK),
    }


def _ff_rule_provenance():
    return {
        "ave_score_definition": AVE_SCORE_DEFINITION,
        "multirun_rule_label": MULTIRUN_RULE_LABEL,
        "multirun_rule_note": MULTIRUN_RULE_NOTE,
        "multirun_run_statistic": "Tot.Count = sum of per-hotspot Count "
                                  "within a run",
        "multirun_drop_rule": "drop runs with |Tot.Count - mean-of-means| "
                              "> MULTIRUN_SD_DROP * sample_SD (ddof=1)",
        "multirun_final": "per-hotspot mean of retained runs' Cor.Score",
    }


def run_scoring(args):
    """Task 1: CSV handoffs -> ff_scores.csv (+ provenance)."""
    from adapted.pyffscore.join import build_residue_table
    from adapted.pyffscore.scores import (
        compute_ff_scores,
        read_hotspot_residues,
        write_ff_scores,
    )

    outdir = os.path.normpath(args.out)
    os.makedirs(outdir, exist_ok=True)
    setup_logging(os.path.join(outdir, "pyffscore.log"), args.quiet)
    t0 = time.perf_counter()
    logger.info("pyffscore Task-1 scoring: id_features=%s id_residues=%s "
                "hotspot_residues=%s run=%s", args.id_features_csv,
                args.id_residues_csv, args.hotspot_residues_csv, args.run)

    residue_stats, retained, expanded = build_residue_table(
        args.id_features_csv, args.id_residues_csv,
        id_min=args.id_retention_min)
    hotspot_residues = read_hotspot_residues(args.hotspot_residues_csv)
    scores = compute_ff_scores(residue_stats, hotspot_residues,
                               run=args.run)
    ff_path = os.path.join(outdir, "ff_scores.csv")
    write_ff_scores(ff_path, scores)

    runtime_s = time.perf_counter() - t0
    params = base_run_params(
        stage="pyffscore-score",
        input_paths={
            "id_features_csv": args.id_features_csv,
            "id_residues_csv": args.id_residues_csv,
            "hotspot_residues_csv": args.hotspot_residues_csv,
        },
        output_dir=outdir,
        constants_dict=_constants_dict(args.id_retention_min,
                                       args.multirun_sd_drop),
        extra={
            "mode": "score",
            "run": str(args.run),
            "retention": {
                "id_min": float(args.id_retention_min),
                "n_retained_feature_rows": int(len(retained)),
                "n_feature_residue_incidences": int(len(expanded)),
                "n_residues_with_retained_features": int(len(residue_stats)),
                "admitted_filter_applied": False,
            },
            "n_hotspots": int(len(scores)),
            "ff_rule": _ff_rule_provenance(),
            "outputs": {"ff_scores_csv": "ff_scores.csv"},
            "runtime_s": runtime_s,
        },
    )
    write_params_json(os.path.join(outdir, "params_pyffscore.json"), params)
    logger.info("pyffscore scoring done in %.3f s: %d hotspots -> %s",
                runtime_s, len(scores), ff_path)
    return {"scores": scores, "params": params, "output_dir": outdir}


def run_multirun(args):
    """Task 2: ff_scores CSVs -> averaged ff_score_notebook_rule table."""
    from adapted.pyffscore.multirun import (
        average_ff_scores,
        write_averaged_scores,
        write_run_stats,
    )

    outdir = os.path.normpath(args.out)
    os.makedirs(outdir, exist_ok=True)
    setup_logging(os.path.join(outdir, "pyffscore.log"), args.quiet)
    t0 = time.perf_counter()
    logger.info("pyffscore Task-2 multi-run: inputs=%s sd_drop=%g",
                args.ff_scores_csvs, args.multirun_sd_drop)

    averaged, stats, meta = average_ff_scores(
        args.ff_scores_csvs, sd_drop=args.multirun_sd_drop)
    averaged_path = os.path.join(outdir, "ff_scores_averaged.csv")
    stats_path = os.path.join(outdir, "multirun_run_stats.csv")
    write_averaged_scores(averaged_path, averaged)
    write_run_stats(stats_path, stats)

    runtime_s = time.perf_counter() - t0
    params = base_run_params(
        stage="pyffscore-multirun",
        input_paths={
            f"ff_scores_csv_{i + 1}": p
            for i, p in enumerate(args.ff_scores_csvs)
        },
        output_dir=outdir,
        constants_dict=_constants_dict(args.id_retention_min,
                                       args.multirun_sd_drop),
        extra={
            "mode": "multirun",
            "ff_rule": _ff_rule_provenance(),
            "multirun": meta,
            "run_statistics": stats.to_dict("records"),
            "outputs": {
                "ff_scores_averaged_csv": "ff_scores_averaged.csv",
                "multirun_run_stats_csv": "multirun_run_stats.csv",
            },
            "runtime_s": runtime_s,
        },
    )
    write_params_json(os.path.join(outdir, "params_pyffscore.json"), params)
    logger.info("pyffscore multi-run done in %.3f s: retained=%s "
                "dropped=%s -> %s", runtime_s, meta["retained_runs"],
                meta["dropped_runs"], averaged_path)
    return {"averaged": averaged, "run_stats": stats, "params": params,
            "output_dir": outdir}


def main(argv=None):
    args = build_parser().parse_args(argv)
    if args.ff_scores_csvs:
        if any([args.id_features_csv, args.id_residues_csv,
                args.hotspot_residues_csv]):
            raise SystemExit("--ff-scores-csvs (multi-run) cannot be "
                             "combined with Task-1 scoring inputs")
        if args.out is None:
            args.out = os.path.join("adapted", "out", "pyff", "multirun")
        return run_multirun(args)

    if args.out is None:
        args.out = os.path.join("adapted", "out", "pyff", "score")
    missing = [name for name, value in (
        ("--id-features-csv", args.id_features_csv),
        ("--id-residues-csv", args.id_residues_csv),
        ("--hotspot-residues-csv", args.hotspot_residues_csv),
    ) if not value]
    if missing:
        raise SystemExit("Task-1 scoring requires " + ", ".join(missing) +
                         " (or use --ff-scores-csvs for multi-run mode)")
    return run_scoring(args)


if __name__ == "__main__":
    main()