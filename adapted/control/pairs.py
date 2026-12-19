"""Cross-root pairing, admitted filter, quantiles and FF joins (stage 2).

``pair_arms`` is the cross-root generalization of the proven
``adapted.weighting.run.run_weighted_pair`` composition.  That module is
NOT edited because it hardcodes same-root ``{lig}_w0a`` vs ``{lig}_w0b``
and machinery-null labels; stage 2 needs arbitrary case/control roots
and the three D-15 comparison labels.

The admitted pre-filter is intentionally re-implemented here rather than
imported from ``adapted.weighting.run.filter_admitted``: the M5 report
hardcodes the ``MACHINERY_LABEL`` sentence ("NOT method validation"),
which would mislabel REAL case-vs-control pairs.  The filtering logic is
identical; only the stage-2 ``label`` differs.

FF joins use the unchanged ``adapted.pyffscore.run.run_scoring`` with
``ID_RETENTION_MIN`` / ``MULTIRUN_SD_DROP`` exactly as named in
``adapted/common/constants.py`` (D-15 section 4: constants are never
retuned here; empty retained sets trigger reporting/flagging only).

References: Koseki et al. 2025 (J. Chem. Inf. Model. 65:5567,
doi:10.1021/acs.jcim.4c02111) and the DAIS paper (Comput. Struct.
Biotechnol. J. 21:2950, doi:10.1016/j.csbj.2023.05.009).  Clean-room
implementation; not derived from AGPL sources.  Deviations: weighted
primary vs the unweighted published method (D-5 -> D-15 section 1),
LOWESS smoothing (D-3), 3.5 A radii (D-4), GUDHI backend (D-7), and the
apo cMD control substitution (D-2 un-postpone / D-15 section 6).
"""

import argparse
import json
import logging
import os

import numpy as np
import pandas as pd

from adapted.common import io, provenance
from adapted.common.constants import (
    ADMIT_GATE,
    ID_RETENTION_MIN,
    MULTIRUN_SD_DROP,
    N_ARM_FRAMES,
)
from adapted.pydais import ca_frames, idscore, pair as pair_mod
from adapted.pydais import residues as residues_mod, track
from adapted.weighting.report import ID_QUANTILE_LEVELS

from adapted.control.arms import (
    APO_NULL_COMPARISON,
    REAL_COMPARISON,
    UNIFORM_COMPARISON,
    arm_paths,
)

logger = logging.getLogger(__name__)

CALIBRATION_OK = "ok"
CALIBRATION_NEEDED = "calibration_needed_D8"

COMPARISON_LABELS = {
    REAL_COMPARISON: (
        "REAL case-vs-control comparison, WEIGHTED-PRIMARY semantics "
        "(D-15 section 1): WHAM-stratified case arm vs the uniform apo "
        "cMD control; the uniform mirror is a separately labeled sidecar. "
        "Single case run (t0); not multi-run FF averaging."),
    UNIFORM_COMPARISON: (
        "UNIFORM-MIRROR SIDECAR (D-15 section 1): published unweighted "
        "method semantics (uniform case arm vs uniform apo control) kept "
        "for validation traceability (D-5 history); not the headline "
        "result and not method validation."),
    APO_NULL_COMPARISON: (
        "APO-VS-APO MACHINERY NULL (D-15 section 2): two disjoint uniform "
        "apo cMD subsets; machinery sanity on control data only.  |ID| ~ 0 "
        "is the ideal but NOT the expectation; finite, sane-shaped, "
        "deterministic output is the pass bar."),
}

ADMITTED_FILTER_LABELS = {
    REAL_COMPARISON: "real_weighted_primary admitted pre-filter (D-15)",
    UNIFORM_COMPARISON: (
        "uniform_mirror_sidecar admitted pre-filter (D-15 section 1)"),
    APO_NULL_COMPARISON: (
        "apo_vs_apo_machinery_null admitted pre-filter (D-15 section 2)"),
}


def _json_default(obj):
    if isinstance(obj, np.integer):
        return int(obj)
    if isinstance(obj, np.floating):
        return float(obj)
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    if isinstance(obj, (set, frozenset)):
        return sorted(obj)
    if isinstance(obj, np.bool_):
        return bool(obj)
    raise TypeError(
        f"Object of type {type(obj).__name__} is not JSON serializable")


def _write_json(path, payload):
    parent = os.path.dirname(os.path.abspath(path))
    os.makedirs(parent, exist_ok=True)
    with open(path, "w") as handle:
        json.dump(payload, handle, indent=2, sort_keys=True,
                  default=_json_default)
        handle.write("\n")
    return path


def calibration_flag(n_retained_admitted):
    """D-15 section 4 flag: empty retained-admitted set -> calibration."""
    return CALIBRATION_OK if int(n_retained_admitted) > 0 \
        else CALIBRATION_NEEDED


def retention_from_rows(id_rows):
    """Retention counts from schema-valid ``id_features`` rows."""
    rows = list(id_rows)
    admitted = [row for row in rows if bool(row["admitted"])]
    retained_all = [
        row for row in rows
        if abs(float(row["id_score"])) >= float(ID_RETENTION_MIN)]
    retained_admitted = [
        row for row in admitted
        if abs(float(row["id_score"])) >= float(ID_RETENTION_MIN)]
    max_all = max((abs(float(row["id_score"])) for row in rows),
                  default=0.0)
    max_admitted = max((abs(float(row["id_score"])) for row in admitted),
                       default=0.0)
    return {
        "id_retention_min": float(ID_RETENTION_MIN),
        "admit_gate": float(ADMIT_GATE),
        "n_scored": int(len(rows)),
        "n_admitted": int(len(admitted)),
        "n_retained_unfiltered": int(len(retained_all)),
        "n_retained_admitted": int(len(retained_admitted)),
        "max_abs_id_scored": float(max_all),
        "max_abs_id_admitted": float(max_admitted),
        "calibration_needed_D8": len(retained_admitted) == 0,
        "calibration_flag": calibration_flag(len(retained_admitted)),
    }


def retention_from_scores(scores):
    """Retention counts from ``idscore.score_pairs`` score dicts."""
    return retention_from_rows([
        {"id_score": s["id_score"], "admitted": s["admitted"]}
        for s in scores
    ])


def quantile_values(id_rows, admitted_only=False):
    """NumPy-linear |ID| quantiles (M2/M4 convention), or None if empty."""
    values = np.asarray([
        abs(float(row["id_score"])) for row in id_rows
        if (bool(row["admitted"]) if admitted_only else True)
    ], dtype=np.float64)
    if values.size == 0:
        return None
    quantiles = np.quantile(values, ID_QUANTILE_LEVELS)
    return {str(level): float(value)
            for level, value in zip(ID_QUANTILE_LEVELS, quantiles)}


def quantile_csv_row(lig, comparison, pair_dir, subset, id_rows,
                     retention=None):
    """One ``id_quantiles.csv`` row for subset ``all`` or ``admitted``."""
    if subset not in ("all", "admitted"):
        raise ValueError(f"subset must be all|admitted (got {subset!r})")
    rows = list(id_rows)
    retention = retention or retention_from_rows(rows)
    admitted_rows = [row for row in rows if bool(row["admitted"])]
    subset_rows = admitted_rows if subset == "admitted" else rows
    q = quantile_values(rows, admitted_only=(subset == "admitted"))
    row = {
        "lig": str(lig),
        "comparison": str(comparison),
        "pair_dir": os.path.normpath(pair_dir),
        "subset": subset,
        "n": int(len(subset_rows)),
        "n_admitted": int(retention["n_admitted"]),
        "n_retained_admitted": int(retention["n_retained_admitted"]),
        "n_retained_unfiltered": int(
            retention["n_retained_unfiltered"]),
        "calibration_flag": retention["calibration_flag"],
    }
    for column, level in zip(
            ("q0", "q25", "q50", "q75", "q90", "q95", "q99", "q100"),
            ID_QUANTILE_LEVELS):
        row[column] = None if q is None else q[str(level)]
    return row


def filter_admitted_real(id_features_path, id_residues_path, outdir,
                         label):
    """M4-semantics admitted pre-filter with a stage-2 label.

    Logic is identical to ``adapted.weighting.run.filter_admitted`` (the
    immutable stage-1 module is deliberately not imported: its report
    hardcodes the machinery-null label, which would mislabel real pairs).
    """
    os.makedirs(outdir, exist_ok=True)
    features = io.read_table(id_features_path, "id_features")
    residue_rows = io.read_table(id_residues_path, "id_residues")
    admitted = [row for row in features if row["admitted"]]
    admitted_keys = {(row["case"], row["pair_id"]) for row in admitted}
    filtered_residues = [
        row for row in residue_rows
        if (row["case"], row["pair_id"]) in admitted_keys]
    features_out = os.path.join(outdir, "id_features.csv")
    residues_out = os.path.join(outdir, "id_residues.csv")
    io.write_table(features_out, "id_features", admitted)
    io.write_table(residues_out, "id_residues", filtered_residues)
    report = {
        "label": str(label),
        "filter": (
            "admitted == True on id_features; id_residues restricted to "
            "the same (case, pair_id) keys"),
        "source_id_features": os.path.normpath(id_features_path),
        "source_id_residues": os.path.normpath(id_residues_path),
        "n_id_features_before": len(features),
        "n_id_features_after": len(admitted),
        "n_id_residues_before": len(residue_rows),
        "n_id_residues_after": len(filtered_residues),
        "admitted_pair_ids": sorted(row["pair_id"] for row in admitted),
        "id_features_csv": features_out,
        "id_residues_csv": residues_out,
    }
    report_path = os.path.join(outdir, "admitted_filter_report.json")
    _write_json(report_path, report)
    logger.info(
        "admitted pre-filter: id_features %d -> %d; id_residues %d -> %d",
        len(features), len(admitted), len(residue_rows),
        len(filtered_residues))
    return report


def pair_arms(case_root, case_system, ctrl_root, ctrl_system, out_dir,
              comparison, weighted_primary=False,
              machinery_validation=False, residue_mode="union",
              case_arm_origin="stage2_build", quiet=False,
              case_picks_path=None):
    """Cross-root case/control pair with stage-2 labels and retention.

    Composition mirrors ``adapted.weighting.run.run_weighted_pair``:
    load both arms, assert identical resid vectors (D-12), greedy
    set-overlap pairing, ID scoring on the case arm's frame count,
    schema-valid CSV handoffs, distribution summary, retention block and
    admitted pre-filter.  The params JSON is written last (D-10).
    """
    os.makedirs(out_dir, exist_ok=True)
    log_path = os.path.join(out_dir, "pydais_pair.log")
    provenance.setup_logging(log_path, quiet=quiet)

    case_paths = arm_paths(case_root, case_system)
    ctrl_paths = arm_paths(ctrl_root, ctrl_system)
    case_frames = ca_frames.load_ca_frames(case_paths["frames"])
    ctrl_frames = ca_frames.load_ca_frames(ctrl_paths["frames"])
    case_series_data = track.load_series(case_paths["series"])
    ctrl_series_data = track.load_series(ctrl_paths["series"])
    if not np.array_equal(case_frames["resids"], ctrl_frames["resids"]):
        raise ValueError(
            f"{case_system}/{ctrl_system}: case/control resid vectors "
            "differ; consistent topology required (D-12)")

    pairs = pair_mod.pair_systems(
        case_system, ctrl_system,
        case_series_data["series"], ctrl_series_data["series"])
    scores, skipped = idscore.score_pairs(
        pairs, n_frames=case_series_data["n_frames"])

    pairs_path = os.path.join(out_dir, "dais_pairs.csv")
    pair_mod.write_pairs_csv(pairs_path, pairs)
    id_paths = idscore.write_id_outputs(out_dir, scores, skipped)
    residues_path = os.path.join(out_dir, "id_residues.csv")
    residues_mod.write_id_residues(
        residues_path, pairs, case_frames["resids"], mode=residue_mode)

    summary = idscore.distribution_summary(scores)
    n_matched = sum(1 for pair in pairs if pair.matched)
    retention = retention_from_scores(scores)
    pseudo_null = comparison == APO_NULL_COMPARISON
    label = COMPARISON_LABELS[comparison]
    summary.update({
        "case": case_system,
        "control": ctrl_system,
        "comparison": comparison,
        "weighted_primary": bool(weighted_primary),
        "pseudo_null": bool(pseudo_null),
        "machinery_validation": bool(machinery_validation),
        "n_case_anchors": int(len(pairs)),
        "n_matched": int(n_matched),
        "n_unmatched_novel": int(len(pairs) - n_matched),
        "n_scored": int(len(scores)),
        "n_skipped": int(len(skipped)),
        "skipped": skipped,
        "residue_set_mode": residue_mode,
        "retention": retention,
        "n_retained_admitted": retention["n_retained_admitted"],
        "n_retained_unfiltered": retention["n_retained_unfiltered"],
        "calibration_flag": retention["calibration_flag"],
        "case_arm_origin": case_arm_origin,
        "label": label,
    })
    report_path = os.path.join(out_dir, "pair_report.json")
    _write_json(report_path, summary)

    admitted_report = filter_admitted_real(
        id_paths["id_features"], residues_path,
        os.path.join(out_dir, "dais_admitted"),
        ADMITTED_FILTER_LABELS[comparison])

    params = provenance.base_run_params(
        stage="pydais_pair",
        input_paths={
            "case_arm": case_paths["out_dir"],
            "control_arm": ctrl_paths["out_dir"],
            "case_picks": case_picks_path,
        },
        output_dir=out_dir,
        constants_dict={
            "ID_RETENTION_MIN": float(ID_RETENTION_MIN),
            "ADMIT_GATE": float(ADMIT_GATE),
            "N_ARM_FRAMES": int(N_ARM_FRAMES),
        },
        extra={
            "case": case_system,
            "control": ctrl_system,
            "comparison": comparison,
            "weighted_primary": bool(weighted_primary),
            "pseudo_null": bool(pseudo_null),
            "machinery_validation": bool(machinery_validation),
            "case_arm_origin": case_arm_origin,
            "residue_set_mode": residue_mode,
            "n_case_anchors": int(len(pairs)),
            "n_matched": int(n_matched),
            "n_unmatched_novel": int(len(pairs) - n_matched),
            "n_scored": int(len(scores)),
            "n_admitted": int(summary["n_admitted"]),
            "n_skipped": int(len(skipped)),
            "retention": retention,
            "distribution": summary,
            "admitted_filter": admitted_report,
            "label": label,
        },
    )
    provenance.write_params_json(
        os.path.join(out_dir, "params_pydais.json"), params)
    logger.info(
        "pair %s vs %s [%s]: %d scored, %d admitted, retained "
        "admitted=%d unfiltered=%d -> %s",
        case_system, ctrl_system, comparison, len(scores),
        summary["n_admitted"], retention["n_retained_admitted"],
        retention["n_retained_unfiltered"], out_dir)
    return {
        "out_dir": out_dir,
        "pairs": pairs,
        "scores": scores,
        "skipped": skipped,
        "summary": summary,
        "retention": retention,
        "admitted": admitted_report,
        "params": params,
        "id_features": id_paths["id_features"],
        "id_residues": residues_path,
    }


def _fmt(value, spec=".6g"):
    if value is None:
        return "n/a"
    return format(float(value), spec)


def quantile_markdown_table(summary, subset_label, key):
    """Markdown quantile row from a ``distribution_summary`` block."""
    levels = summary["quantiles_requested"]
    values = summary.get(key)
    cells = ["n/a"] * len(levels) if values is None else [
        _fmt(values[str(q)]) for q in levels]
    header = "| subset | " + " | ".join(str(q) for q in levels) + " |"
    rule = "|---|" + "---|" * len(levels)
    row = f"| {subset_label} | " + " | ".join(cells) + " |"
    return "\n".join([header, rule, row])


def write_apo_null_report(path, summary):
    """Apo-vs-apo machinery-null report (finite, sane, NOT exactly zero)."""
    retention = summary["retention"]
    lines = [
        "# Apo-vs-apo machinery null (D-15 section 2)",
        "",
        summary["label"],
        "",
        f"Case: `{summary['case']}`  |  Control: `{summary['control']}`",
        "",
        "The two arms are pairwise-disjoint 500-frame uniform subsets of "
        "the same 80,008-frame apo cMD stream; neither overlaps the real "
        "`apo_ctrl` arm.  This is a MACHINERY check on control data, not "
        "method validation.",
        "",
        "## Pairing / scoring counts",
        "",
        f"- Case anchors: {summary['n_case_anchors']}",
        f"- Matched pairs: {summary['n_matched']} "
        f"(novel/unmatched: {summary['n_unmatched_novel']})",
        f"- Scored: {summary['n_scored']}  |  Admitted: "
        f"{summary['n_admitted']}  |  Skipped: {summary['n_skipped']}",
        f"- Retained (|ID| >= {retention['id_retention_min']:g}): "
        f"admitted {retention['n_retained_admitted']} / unfiltered "
        f"{retention['n_retained_unfiltered']}",
        f"- Calibration flag: {retention['calibration_flag']}",
        "",
        "## |ID| quantiles (NumPy linear)",
        "",
        quantile_markdown_table(summary, "all", "abs_id_all"),
        "",
        quantile_markdown_table(summary, "admitted", "abs_id_admitted"),
        "",
        "## Signed ID range (all scored)",
        "",
        f"min {_fmt(summary['signed_id_all']['0.0'])}; "
        f"median {_fmt(summary['signed_id_all']['0.5'])}; "
        f"max {_fmt(summary['signed_id_all']['1.0'])}",
        "",
        "## Interpretation",
        "",
        "**|ID| = 0 is the ideal limit for two arms of one ensemble, not "
        "the expectation.**  Finite sampling, the GUDHI vertex-set "
        "location proxy, short tracks and LOWESS smoothing all produce "
        "non-zero ID on control-vs-control data.  The pass bar is finite, "
        "sane-shaped, deterministic machinery output on control data.  "
        "D-15 section 2 status: this null validates the machinery on the "
        "apo control ensemble; it is never presented as method validation "
        "or as a biological result.",
        "",
        "Stage-1 pseudo-null landmarks (machinery_null, frozen): M2 "
        "lig1_null 35 matched / admitted |ID| median 2.13 / max 6.24; "
        "uniform fullset per-probe max admitted |ID| 4.23-10.40; M5 "
        "weighted pseudo-null max admitted |ID| 3.71.",
        "",
    ]
    parent = os.path.dirname(os.path.abspath(path))
    os.makedirs(parent, exist_ok=True)
    with open(path, "w") as handle:
        handle.write("\n".join(lines))
    return path


def run_ff_join(id_features_csv, id_residues_csv, hotspot_residues_csv,
                run_label, out_dir, quiet=True):
    """Call the unchanged ``pyffscore.run.run_scoring`` in process."""
    from adapted.pyffscore.run import run_scoring

    args = argparse.Namespace(
        id_features_csv=id_features_csv,
        id_residues_csv=id_residues_csv,
        hotspot_residues_csv=hotspot_residues_csv,
        run=str(run_label),
        id_retention_min=float(ID_RETENTION_MIN),
        multirun_sd_drop=float(MULTIRUN_SD_DROP),
        out=out_dir,
        quiet=bool(quiet),
    )
    return run_scoring(args)


def retained_feature_stats(id_features_csv):
    """Count/max retained feature rows at the unchanged retention scale."""
    rows = io.read_table(id_features_csv, "id_features")
    retained = [
        row for row in rows
        if abs(float(row["id_score"])) >= float(ID_RETENTION_MIN)]
    max_abs = max((abs(float(row["id_score"])) for row in retained),
                  default=0.0)
    return int(len(retained)), float(max_abs)


def join_summary_row(lig, comparison, filter_name, join_kind, ff_dir,
                     id_features_csv, hotspot_residues_csv, pair_report):
    """One ``ff_join_summary`` row (zero-count spots are never dropped)."""
    ff_rows = io.read_table(os.path.join(ff_dir, "ff_scores.csv"),
                            "ff_scores")
    hotspot_rows = io.read_table(hotspot_residues_csv,
                                 "hotspot_residues")
    spot_ids = sorted({int(row["spot_id"]) for row in hotspot_rows})
    nonzero = sorted(int(row["spot_id"]) for row in ff_rows
                     if int(row["count"]) > 0)
    zero = sorted(int(row["spot_id"]) for row in ff_rows
                  if int(row["count"]) == 0)
    if len(ff_rows) != len(spot_ids):
        raise ValueError(
            f"{ff_dir}: FF rows {len(ff_rows)} != hotspot table spots "
            f"{len(spot_ids)}")
    n_retained, max_abs_retained = retained_feature_stats(id_features_csv)
    retention = pair_report["retention"]
    return {
        "lig": str(lig),
        "comparison": str(comparison),
        "filter": str(filter_name),
        "join": str(join_kind),
        "n_spots_table": int(len(spot_ids)),
        "n_retained_features": int(n_retained),
        "n_nonzero_ff_spots": int(len(nonzero)),
        "total_count": int(sum(int(row["count"]) for row in ff_rows)),
        "max_abs_id_retained": float(max_abs_retained),
        "n_zero_count_spots": int(len(zero)),
        "calibration_flag": retention["calibration_flag"],
        "ff_dir": os.path.normpath(ff_dir),
        "zero_count_spot_ids": zero,
        "nonzero_spot_ids": nonzero,
    }


def ff_long_rows(lig, comparison, filter_name, ff_dir):
    """Long-form rows for the combined merged/premerge FF tables."""
    rows = io.read_table(os.path.join(ff_dir, "ff_scores.csv"),
                         "ff_scores")
    out = []
    for row in rows:
        out.append({
            "lig": str(lig),
            "comparison": str(comparison),
            "filter": str(filter_name),
            "spot_id": int(row["spot_id"]),
            "count": int(row["count"]),
            "ave_score": float(row["ave_score"]),
            "cor_score": float(row["cor_score"]),
            "run": str(row["run"]),
        })
    return out


def rank_ff_rows(long_rows, hotspots_csv, out_csv):
    """Rank real_weighted merged rows per (lig, filter) by Cor.Score.

    Ties use pandas ``method="min"`` (plan T5).  Metadata ``n_voxels`` and
    ``probe_types`` come from the merged ``hotspots.csv``.
    """
    hotspots = io.read_table(hotspots_csv, "hotspots")
    meta = {int(row["spot_id"]): row for row in hotspots}
    frame = pd.DataFrame(long_rows)
    if frame.empty:
        raise ValueError("no real_weighted merged FF rows to rank")
    frame["rank"] = (
        frame.groupby(["lig", "filter"])["cor_score"]
        .rank(ascending=False, method="min").astype(int))
    records = []
    for row in frame.to_dict(orient="records"):
        spot = meta[int(row["spot_id"])]
        records.append({
            "lig": row["lig"],
            "filter": row["filter"],
            "spot_id": int(row["spot_id"]),
            "count": int(row["count"]),
            "ave_score": float(row["ave_score"]),
            "cor_score": float(row["cor_score"]),
            "rank": int(row["rank"]),
            "n_voxels": int(spot["n_voxels"]),
            "probe_types": str(spot["probe_types"]),
        })
    records.sort(key=lambda r: (r["lig"], r["filter"], r["rank"],
                                r["spot_id"]))
    parent = os.path.dirname(os.path.abspath(out_csv))
    os.makedirs(parent, exist_ok=True)
    pd.DataFrame(records).to_csv(out_csv, index=False)
    return records


__all__ = [
    "CALIBRATION_OK", "CALIBRATION_NEEDED", "COMPARISON_LABELS",
    "ADMITTED_FILTER_LABELS", "calibration_flag", "retention_from_rows",
    "retention_from_scores", "quantile_values", "quantile_csv_row",
    "filter_admitted_real", "pair_arms", "write_apo_null_report",
    "run_ff_join", "retained_feature_stats", "join_summary_row",
    "ff_long_rows", "rank_ff_rows",
]