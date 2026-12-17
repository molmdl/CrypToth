"""M4 pilot orchestration: D-8 threshold calibration + lig1/lig8 runs.

Scope (M4 Tasks 1-3 only; Tasks 4-5 are USER CHECKPOINTS and are not
automated here):

* Task 1 -- refine the lig1 mode-A occupancy-threshold sweep on the M1
  weighted grid (narrow log grid, >=24 points), record raw per-probe and
  post-merge cluster counts, and choose ``OCC_THRESHOLD_LFS`` by the
  author's 20-30 raw-cluster band if it exists, otherwise by the
  knee/max-count plateau (documented deviation).  The shared
  ``adapted/common/constants.py`` is NOT edited: every run passes the
  value through ``pyhotspot --occ-threshold`` and this module records
  ``constants.py set = POST-CHECKPOINT``.
* Task 2 -- lig1 end-to-end pilot: mode-A hotspots at the locked
  threshold, validation + REUSE of the M2 pseudo-null arm/pair artifacts
  (no PH recomputation), and two pyffscore joins (primary =
  ``admitted=true`` pre-filter, sidecar = unfiltered).  Every ID/FF
  product is labeled ``run=machinery_null`` (D-2); no method-validation
  or biological claim is made.
* Task 3 -- lig8 robustness pass: full 50,008-frame mode-A grid + hotspot
  stage at the SAME threshold, explicit frame/weight asserts, runtime/RSS
  recorded against lig1, and an optional cheap 500-frame pydais arm.
  No cross-probe biological comparison.

The two user checkpoints (mode-B/PyMOL review and pilot sign-off) are
assembled by the executor into ``adaptplans/1_plan/SUMMARY-M4.md``; this
program stops after Task 3 and writes ``params_pilot*.json`` last.

References: Koseki et al. 2025 (J. Chem. Inf. Model. 65:5567,
doi:10.1021/acs.jcim.4c02111) and the DAIS paper (Comput. Struct.
Biotechnol. J. 21:2950, doi:10.1016/j.csbj.2023.05.009).  Clean-room
orchestration; no AGPL source text copied.  Module sources under
``adapted/common``, ``adapted/pyhotspot``, ``adapted/pydais`` and
``adapted/pyffscore`` are import-only here.

Deviations carried in every output: 3.5 A radii (D-4); exposure
approximation; WHAM-weighted-mean aggregation over the merged HREX stream
(D-12); LOWESS replaces MARS in M2 (D-3); pseudo-null/short-track caveats
(M2); Ave.Score is the unweighted per-residue mean (M3 plan text; the
original R is Count-weighted -- surfaced, not changed).
"""

import argparse
import hashlib
import json
import logging
import os
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

from adapted.common import constants, io
from adapted.common.grids import read_dx
from adapted.common.provenance import (
    base_run_params,
    setup_logging,
    write_params_json,
)
from adapted.common.weights import load_weights, read_weight_values

logger = logging.getLogger(__name__)

MACHINERY_LABEL = (
    "MACHINERY CHECK / PSEUDO-NULL -- two disjoint 500-frame subsets of "
    "the lig1 t0 arm (D-2); NOT method validation, NOT a water control, "
    "NOT biological evidence.")

RUN_LABEL = "machinery_null"
THRESHOLD_SET_NOTE = "constants.py set = POST-CHECKPOINT"

LIG1 = {
    "name": "lig1",
    "top": "tmp/LFS-hrex/lig1/v1.pdb",
    "trj": "tmp/LFS-hrex/lig1/v1.xtc",
    "weights": "tmp/LFS-hrex/lig1/weights.xvg",
    "m1_grid": "adapted/out/hotspot/lig1/grids/lig1_OCC.dx",
    "m1_exposure": "adapted/out/hotspot/lig1/exposure/lig1_exposure.npz",
}
LIG8 = {
    "name": "lig8",
    "top": "tmp/LFS-hrex/lig8/v1.pdb",
    "trj": "tmp/LFS-hrex/lig8/v1.xtc",
    "weights": "tmp/LFS-hrex/lig8/weights.xvg",
}

PILOT_ROOT = os.path.join("adapted", "out", "pilot")
LIG1_OUT = os.path.join(PILOT_ROOT, "lig1")
LIG8_OUT = os.path.join(PILOT_ROOT, "lig8")

M2_T0A = os.path.join("adapted", "out", "dais", "lig1_t0a")
M2_T0B = os.path.join("adapted", "out", "dais", "lig1_t0b")
M2_PAIR = os.path.join("adapted", "out", "dais", "lig1_null")

ID_QUANTILE_LEVELS = (0.0, 0.25, 0.5, 0.75, 0.9, 0.95, 0.99, 1.0)


def sha256_file(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _write_json(path, payload):
    parent = os.path.dirname(os.path.abspath(path))
    os.makedirs(parent, exist_ok=True)
    with open(path, "w") as handle:
        json.dump(payload, handle, indent=2, default=_json_default)
        handle.write("\n")
    return path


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
    raise TypeError(f"Object of type {type(obj).__name__} is not JSON "
                    "serializable")


def reconstruct_exposure(top, trj, exposure_npz):
    """Rebuild the pooled ExposureResult from M1's saved exposure NPZ.

    ``pyhotspot`` saves the SASA/exposure masks and the exposure frame
    numbers but not the pooled positions.  Positions are reconstructed
    exactly (same exposed indices, same frame order) from the read-only
    trajectory, avoiding a SASA recomputation.
    """
    from adapted.pyhotspot.build_grid import protein_heavy_selection
    from adapted.pyhotspot.exposure import ExposureResult

    saved = np.load(exposure_npz)
    frame_numbers = np.asarray(saved["frame_numbers"], dtype=np.int64)
    exposed_indices = np.asarray(saved["exposed_indices"], dtype=np.int64)

    import MDAnalysis as mda

    universe = mda.Universe(top, trj)
    protein = protein_heavy_selection(universe)
    if saved["sasa_max"].shape[0] != protein["indices"].size:
        raise ValueError(
            "Exposure NPZ protein-heavy size does not match topology: "
            f"{saved['sasa_max'].shape[0]} vs {protein['indices'].size}")
    positions = []
    for frame_number in frame_numbers:
        universe.trajectory[int(frame_number)]
        heavy_positions = np.asarray(
            universe.atoms.positions, dtype=np.float64)[protein["indices"]]
        positions.append(heavy_positions[exposed_indices])
    pooled = (np.vstack(positions) if positions else
              np.zeros((0, 3), dtype=np.float64))
    logger.info(
        "Reconstructed exposure from %s: %d frames, %d exposed atoms, "
        "%d pooled positions", exposure_npz, frame_numbers.size,
        exposed_indices.size, pooled.shape[0])
    return ExposureResult(
        sasa_max=saved["sasa_max"],
        exposed_mask=saved["exposed_mask"],
        exposed_indices=exposed_indices,
        positions=pooled,
        atom_indices=np.tile(exposed_indices, frame_numbers.size),
        frame_indices=np.repeat(frame_numbers, exposed_indices.size),
    )


def refined_sweep(grid, exposure, thresholds, probe_name):
    """Per-threshold raw per-probe and post-merge counts (M4 Task 1)."""
    from adapted.pyhotspot.hotspot_stage import (
        admissible_mask,
        detect_probe_clusters,
        merge_clusters,
        threshold_indices,
    )

    rows = []
    for threshold in thresholds:
        idx = threshold_indices(grid.values, threshold)
        positions = grid.voxel_positions(idx)
        keep = admissible_mask(
            positions, exposure.positions,
            radius=constants.VOXEL_ADMITTANCE_RADIUS_A)
        clusters = detect_probe_clusters(
            probe_name, grid, float(threshold), exposure)
        hotspots = merge_clusters({probe_name: clusters}, grid)
        rows.append({
            "threshold": float(threshold),
            "n_voxels_above": int(idx.shape[0]),
            "n_admissible": int(np.count_nonzero(keep)),
            "raw_counts_by_probe": {str(probe_name): len(clusters)},
            "n_raw_clusters": int(len(clusters)),
            "n_post_merge_clusters": int(len(hotspots)),
        })
    return rows


def _longest_run(indices):
    """Longest consecutive integer run; ties -> earliest run."""
    if not indices:
        return []
    runs = []
    current = [indices[0]]
    for value in indices[1:]:
        if value == current[-1] + 1:
            current.append(value)
        else:
            runs.append(current)
            current = [value]
    runs.append(current)
    return max(runs, key=lambda run: (len(run), -run[0]))


def choose_threshold(rows, target_low=20, target_high=30):
    """Choose a threshold by the 20-30 band, else the max-count plateau.

    Returns a dict with the selected value, rule, plateau and bracketing
    sensitivity points.  Midpoints are geometric means of the plateau
    endpoints (appropriate for a log-spaced sweep).
    """
    thresholds = np.asarray([row["threshold"] for row in rows],
                            dtype=np.float64)
    counts = np.asarray([row["n_raw_clusters"] for row in rows],
                        dtype=np.int64)
    in_band = [i for i, count in enumerate(counts)
               if target_low <= int(count) <= target_high]
    band_run = _longest_run(in_band)
    if band_run:
        rule = (
            f"author band {target_low}-{target_high} raw clusters found; "
            "longest stable in-band run selected")
        chosen_run = band_run
        band_found = True
    else:
        max_count = int(counts.max()) if counts.size else 0
        max_indices = [i for i, count in enumerate(counts)
                       if int(count) == max_count]
        chosen_run = _longest_run(max_indices)
        rule = (
            f"no {target_low}-{target_high} raw-cluster band exists on "
            f"this grid (maximum {max_count}); selected the longest "
            "plateau at the count maximum (knee of the percolation "
            "break-up), geometric midpoint")
        band_found = False
    if not chosen_run:  # defensive: empty sweep
        raise ValueError("Threshold sweep is empty; cannot choose D-8")

    start, stop = chosen_run[0], chosen_run[-1]
    threshold = float(np.sqrt(thresholds[start] * thresholds[stop]))
    plateau_rows = [rows[i] for i in chosen_run]
    low_index = max(0, start - 1)
    high_index = min(len(rows) - 1, stop + 1)
    bracket_low = {
        "threshold": rows[low_index]["threshold"],
        "n_raw_clusters": rows[low_index]["n_raw_clusters"],
        "n_post_merge_clusters":
            rows[low_index]["n_post_merge_clusters"],
        "relation": "next lower sweep point" if low_index < start
                    else "boundary (no lower sweep point)",
    }
    bracket_high = {
        "threshold": rows[high_index]["threshold"],
        "n_raw_clusters": rows[high_index]["n_raw_clusters"],
        "n_post_merge_clusters":
            rows[high_index]["n_post_merge_clusters"],
        "relation": "next higher sweep point" if high_index > stop
                    else "boundary (no higher sweep point)",
    }
    return {
        "threshold": threshold,
        "rule": rule,
        "author_target": f"{target_low}-{target_high} raw clusters",
        "band_found": bool(band_found),
        "max_raw_clusters": int(counts.max()) if counts.size else 0,
        "plateau": {
            "start_index": int(start),
            "stop_index": int(stop),
            "n_points": int(len(chosen_run)),
            "threshold_first": float(thresholds[start]),
            "threshold_last": float(thresholds[stop]),
            "n_raw_clusters": [int(r["n_raw_clusters"])
                               for r in plateau_rows],
            "n_post_merge_clusters": [
                int(r["n_post_merge_clusters"]) for r in plateau_rows],
        },
        "bracket_low": bracket_low,
        "bracket_high": bracket_high,
        "n_raw_clusters_at_choice": int(
            rows[start]["n_raw_clusters"]),
        "n_post_merge_clusters_at_choice": int(
            rows[start]["n_post_merge_clusters"]),
        "threshold_set_mechanism": (
            "passed per run via pyhotspot --occ-threshold / run_mode_a "
            "occ_threshold; " + THRESHOLD_SET_NOTE),
    }


def write_sweep_outputs(outdir, rows, choice, args):
    os.makedirs(outdir, exist_ok=True)
    csv_path = os.path.join(outdir, "threshold_sweep_refined.csv")
    fields = ["threshold", "n_voxels_above", "n_admissible",
              "n_raw_clusters", "n_post_merge_clusters"]
    import csv

    with open(csv_path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for row in rows:
            writer.writerow({key: row[key] for key in fields})
    json_path = os.path.join(outdir, "threshold_sweep_refined.json")
    _write_json(json_path, {
        "probe": LIG1["name"],
        "grid": LIG1["m1_grid"],
        "exposure": LIG1["m1_exposure"],
        "spacing": "log",
        "threshold_min": float(args.sweep_min),
        "threshold_max": float(args.sweep_max),
        "n_points": int(args.sweep_points),
        "note": (
            "n_raw_clusters is the per-probe raw DBSCAN count "
            "(raw_counts_by_probe has the single lig1 entry); "
            "n_post_merge_clusters is after the cross-probe union-find "
            "merge.  One probe is present, so the values coincide."),
        "rows": rows,
    })
    choice_path = os.path.join(outdir, "threshold_choice.json")
    payload = dict(choice)
    payload.update({
        "probe": LIG1["name"],
        "grid": LIG1["m1_grid"],
        "sweep_csv": csv_path,
        "sweep_json": json_path,
        "status": THRESHOLD_SET_NOTE,
    })
    _write_json(choice_path, payload)
    logger.info(
        "D-8 threshold choice: %.10g (%s); raw=%d post-merge=%d; "
        "bracket low %.6g (%d), high %.6g (%d) -> %s",
        choice["threshold"], choice["rule"],
        choice["n_raw_clusters_at_choice"],
        choice["n_post_merge_clusters_at_choice"],
        choice["bracket_low"]["threshold"],
        choice["bracket_low"]["n_raw_clusters"],
        choice["bracket_high"]["threshold"],
        choice["bracket_high"]["n_raw_clusters"], choice_path)
    return {"csv": csv_path, "json": json_path, "choice": choice_path}


def run_threshold_task(args):
    """Task 1: refined lig1 sweep + D-8 choice (no constants.py edit)."""
    outdir = LIG1_OUT
    os.makedirs(outdir, exist_ok=True)
    setup_logging(os.path.join(outdir, "pilot_sweep.log"), quiet=False)
    t0 = time.perf_counter()
    grid = read_dx(LIG1["m1_grid"])
    exposure = reconstruct_exposure(
        LIG1["top"], LIG1["trj"], LIG1["m1_exposure"])
    thresholds = np.geomspace(
        float(args.sweep_min), float(args.sweep_max),
        int(args.sweep_points))
    rows = refined_sweep(grid, exposure, thresholds, LIG1["name"])
    choice = choose_threshold(rows)
    paths = write_sweep_outputs(outdir, rows, choice, args)
    runtime = time.perf_counter() - t0
    params = base_run_params(
        stage="pilot-threshold-sweep",
        input_paths={
            "grid": LIG1["m1_grid"],
            "exposure": LIG1["m1_exposure"],
            "topology": LIG1["top"],
            "trajectory": LIG1["trj"],
        },
        output_dir=outdir,
        constants_dict={
            "GRID_SPACING_A": constants.GRID_SPACING_A,
            "VOXEL_ADMITTANCE_RADIUS_A":
                constants.VOXEL_ADMITTANCE_RADIUS_A,
            "DBSCAN_EPS_A": constants.DBSCAN_EPS_A,
            "DBSCAN_MIN_SAMPLES": constants.DBSCAN_MIN_SAMPLES,
            "MERGE_OVERLAP_FRACTION": constants.MERGE_OVERLAP_FRACTION,
            "OCC_THRESHOLD_LFS": constants.OCC_THRESHOLD_LFS,
        },
        extra={
            "task": "M4 Task 1 (D-8)",
            "choice": choice,
            "outputs": paths,
            "runtime_s": runtime,
            "status": THRESHOLD_SET_NOTE,
        },
    )
    write_params_json(os.path.join(outdir, "params_threshold_sweep.json"),
                      params)
    print(
        f"D-8 threshold = {choice['threshold']:.10g}; "
        f"raw={choice['n_raw_clusters_at_choice']} "
        f"post-merge={choice['n_post_merge_clusters_at_choice']} "
        f"({choice['rule']})")
    return {"choice": choice, "rows": rows, "paths": paths,
            "runtime_s": runtime}


def counts_at_threshold(threshold):
    """Raw/post-merge counts at one threshold on the M1 lig1 grid."""
    from adapted.pyhotspot.hotspot_stage import (
        detect_probe_clusters,
        merge_clusters,
    )

    grid = read_dx(LIG1["m1_grid"])
    exposure = reconstruct_exposure(
        LIG1["top"], LIG1["trj"], LIG1["m1_exposure"])
    clusters = detect_probe_clusters(
        LIG1["name"], grid, float(threshold), exposure)
    hotspots = merge_clusters({LIG1["name"]: clusters}, grid)
    return {
        "n_raw_clusters_at_choice": int(len(clusters)),
        "n_post_merge_clusters_at_choice": int(len(hotspots)),
    }


def resolve_threshold(args):
    """CLI value, else the recorded Task-1 choice (run sweep if absent)."""
    if args.threshold is not None:
        info = {"source": "--threshold", "status": THRESHOLD_SET_NOTE}
        try:
            info.update(counts_at_threshold(float(args.threshold)))
        except Exception as exc:  # counts are informational for overrides
            logger.warning("Could not compute override counts: %s", exc)
        return float(args.threshold), info
    choice_path = os.path.join(LIG1_OUT, "threshold_choice.json")
    if not os.path.exists(choice_path):
        logger.info("No threshold choice found; running Task 1 sweep first")
        run_threshold_task(args)
    with open(choice_path) as handle:
        choice = json.load(handle)
    return float(choice["threshold"]), {
        "source": choice_path,
        "rule": choice.get("rule"),
        "n_raw_clusters_at_choice":
            choice.get("n_raw_clusters_at_choice"),
        "n_post_merge_clusters_at_choice":
            choice.get("n_post_merge_clusters_at_choice"),
        "status": choice.get("status", THRESHOLD_SET_NOTE),
    }


def validate_m2_reuse():
    """Validate (never recompute) the M2 lig1 arm/pair artifacts."""
    required = {
        "t0a": [os.path.join(M2_T0A, name) for name in (
            "dais_features.csv", "feature_atoms.npz", "dais_series.npz",
            "run_fingerprint.json", "params_pydais.json")],
        "t0b": [os.path.join(M2_T0B, name) for name in (
            "dais_features.csv", "feature_atoms.npz", "dais_series.npz",
            "run_fingerprint.json", "params_pydais.json")],
        "pair": [os.path.join(M2_PAIR, name) for name in (
            "dais_pairs.csv", "id_features.csv", "id_residues.csv",
            "id_series.npz", "pair_report.json",
            "run_fingerprint.json", "params_pydais.json")],
    }
    missing = [path for paths in required.values() for path in paths
               if not os.path.exists(path)]
    if missing:
        raise FileNotFoundError(
            "M2 reuse artifacts missing (do not recompute silently): "
            + ", ".join(missing))

    id_features_path = os.path.join(M2_PAIR, "id_features.csv")
    id_residues_path = os.path.join(M2_PAIR, "id_residues.csv")
    id_features = io.read_table(id_features_path, "id_features")
    id_residues = io.read_table(id_residues_path, "id_residues")
    with open(os.path.join(M2_PAIR, "pair_report.json")) as handle:
        pair_report = json.load(handle)
    if not pair_report.get("pseudo_null"):
        raise ValueError("M2 pair report is not labeled pseudo_null")
    if pair_report.get("case") != "lig1_t0a" or \
            pair_report.get("control") != "lig1_t0b":
        raise ValueError("Unexpected M2 pair case/control labels: "
                         f"{pair_report.get('case')}/"
                         f"{pair_report.get('control')}")
    cases = {row["case"] for row in id_features}
    controls = {row["control"] for row in id_features}
    if cases != {"lig1_t0a"} or controls != {"lig1_t0b"}:
        raise ValueError(
            f"Unexpected id_features case/control values: {cases}/"
            f"{controls}")
    admitted_ids = {row["pair_id"] for row in id_features
                    if row["admitted"]}
    info = {
        "label": MACHINERY_LABEL,
        "reused_not_recomputed": True,
        "t0a_dir": M2_T0A,
        "t0b_dir": M2_T0B,
        "pair_dir": M2_PAIR,
        "id_features_csv": id_features_path,
        "id_residues_csv": id_residues_path,
        "id_features_sha256": sha256_file(id_features_path),
        "id_residues_sha256": sha256_file(id_residues_path),
        "n_id_feature_rows": len(id_features),
        "n_admitted_rows": len(admitted_ids),
        "n_id_residue_rows": len(id_residues),
        "n_id_residue_pairs": len({row["pair_id"]
                                   for row in id_residues}),
        "pair_report": {
            key: pair_report.get(key) for key in (
                "case", "control", "n_case_anchors", "n_matched",
                "n_unmatched_novel", "n_scored", "n_admitted",
                "n_skipped", "pseudo_null", "label")
        },
        "short_track_caveat": (
            "M2: median track length 1; only 35/84 cross-subset pairs "
            "matched (49 novel).  Sparsity/retention is a calibration "
            "topic for the user checkpoint, NOT a matcher change."),
    }
    logger.info(
        "M2 reuse validated: %d id_features rows (%d admitted), %d "
        "id_residues rows; pseudo-null pair %s",
        len(id_features), len(admitted_ids), len(id_residues), M2_PAIR)
    return info


def filter_admitted(id_features_path, id_residues_path, outdir):
    """Write admitted=true id_features and matching id_residues copies."""
    os.makedirs(outdir, exist_ok=True)
    features = io.read_table(id_features_path, "id_features")
    residues = io.read_table(id_residues_path, "id_residues")
    admitted = [row for row in features if row["admitted"]]
    admitted_keys = {(row["case"], row["pair_id"]) for row in admitted}
    filtered_residues = [
        row for row in residues
        if (row["case"], row["pair_id"]) in admitted_keys]
    features_out = os.path.join(outdir, "id_features.csv")
    residues_out = os.path.join(outdir, "id_residues.csv")
    io.write_table(features_out, "id_features", admitted)
    io.write_table(residues_out, "id_residues", filtered_residues)
    report = {
        "label": MACHINERY_LABEL,
        "filter": "admitted == True on id_features; id_residues "
                  "restricted to the same (case, pair_id) keys",
        "source_id_features": id_features_path,
        "source_id_residues": id_residues_path,
        "n_id_features_before": len(features),
        "n_id_features_after": len(admitted),
        "n_id_residues_before": len(residues),
        "n_id_residues_after": len(filtered_residues),
        "admitted_pair_ids": sorted(row["pair_id"] for row in admitted),
        "id_features_csv": features_out,
        "id_residues_csv": residues_out,
    }
    report_path = os.path.join(outdir, "admitted_filter_report.json")
    _write_json(report_path, report)
    logger.info(
        "admitted pre-filter: id_features %d -> %d; id_residues %d -> %d",
        len(features), len(admitted), len(residues),
        len(filtered_residues))
    return report


def abs_id_quantiles(rows, admitted_only=False):
    """NumPy-linear |ID| quantiles (M2 convention) for a row subset."""
    values = np.asarray(
        [abs(float(row["id_score"])) for row in rows
         if (row["admitted"] if admitted_only else True)],
        dtype=np.float64)
    if values.size == 0:
        return None
    quantiles = np.quantile(values, ID_QUANTILE_LEVELS)
    return {
        "n": int(values.size),
        "values": {str(level): float(value)
                   for level, value in zip(ID_QUANTILE_LEVELS, quantiles)},
    }


def ff_delta_table(primary_scores, sidecar_scores):
    """Per-spot admitted-vs-unfiltered FF delta (primary - sidecar)."""
    left = primary_scores[["spot_id", "count", "ave_score", "cor_score"]]
    right = sidecar_scores[["spot_id", "count", "ave_score", "cor_score"]]
    merged = left.merge(right, on="spot_id", how="outer",
                        suffixes=("_admitted", "_unfiltered"),
                        validate="one_to_one")
    merged = merged.sort_values("spot_id").reset_index(drop=True)
    for column in ("count", "ave_score", "cor_score"):
        merged[f"delta_{column}"] = (
            merged[f"{column}_admitted"].fillna(0.0)
            - merged[f"{column}_unfiltered"].fillna(0.0))
    return merged


def _format_value(value):
    if isinstance(value, float):
        return f"{value:.6g}"
    return str(value)


def render_lig1_report(path, hotspot_rows, quantiles, delta, runtimes,
                       threshold_info, m2_info, filter_info,
                       primary_scores, sidecar_scores, ff_paths):
    """Auto-generate pilot_lig1.md (machinery/pseudo-null labelled)."""
    lines = []
    lines.append("# lig1 pilot report -- MACHINERY CHECK / PSEUDO-NULL")
    lines.append("")
    lines.append(f"> **{MACHINERY_LABEL}**")
    lines.append("")
    lines.append(
        "All ID/FF values below are machinery outputs on two disjoint "
        "500-frame subsets of the same lig1 t0 arm.  No water control and "
        "no t1 repeat exist (D-2); no biological or method-validation "
        "claim is made.")
    lines.append("")
    lines.append("## D-8 occupancy threshold")
    lines.append("")
    lines.append(
        f"- Applied threshold: **{threshold_info['threshold']:.10g}** "
        f"(source: `{threshold_info.get('source', 'threshold_choice.json')}`)")
    lines.append(
        f"- Raw clusters: **{threshold_info.get('n_raw_clusters_at_choice')}"
        f"**; post-merge hotspots: "
        f"**{threshold_info.get('n_post_merge_clusters_at_choice')}**.")
    if threshold_info.get("rule"):
        lines.append(f"- Selection rule: {threshold_info['rule']}")
    lines.append(
        f"- `OCC_THRESHOLD_LFS` in `adapted/common/constants.py`: "
        f"**{THRESHOLD_SET_NOTE}** (value is passed per run via "
        "`--occ-threshold`).")
    lines.append(
        "- Refined sweep: `adapted/out/pilot/lig1/"
        "threshold_sweep_refined.csv` (+ `.json`, "
        "`threshold_choice.json`).")
    lines.append("")

    lines.append("## Hotspots (mode A, locked threshold)")
    lines.append("")
    lines.append("| spot_id | n_voxels | probe_types | patch_n_residues "
                 "| centroid_x | centroid_y | centroid_z |")
    lines.append("|---|---|---|---|---|---|---|")
    for row in hotspot_rows:
        lines.append(
            f"| {row['spot_id']} | {row['n_voxels']} | "
            f"{row['probe_types']} | {row['patch_n_residues']} | "
            f"{row['centroid_x']:.4f} | {row['centroid_y']:.4f} | "
            f"{row['centroid_z']:.4f} |")
    lines.append("")

    lines.append("## |ID| quantiles (pseudo-null, NumPy linear)")
    lines.append("")
    header = "| subset | n | " + " | ".join(
        str(level) for level in ID_QUANTILE_LEVELS) + " |"
    lines.append(header)
    lines.append("|---|" + "---|" * (1 + len(ID_QUANTILE_LEVELS)))
    for label, key in (("admitted", "admitted"),
                       ("unfiltered", "unfiltered")):
        values = quantiles.get(key)
        if values is None:
            cells = ["NA"] * len(ID_QUANTILE_LEVELS)
            n_value = 0
        else:
            cells = [f"{values['values'][str(level)]:.6g}"
                     for level in ID_QUANTILE_LEVELS]
            n_value = values["n"]
        lines.append(f"| {label} | {n_value} | " + " | ".join(cells)
                     + " |")
    lines.append("")
    lines.append(
        "`admitted` is the M2 first-grid-value gate "
        "(|y_case_1 - y_ctrl_1| < 0.05); `unfiltered` is all scored "
        "matched pairs.  The published |ID| >= 5 retention is applied "
        "downstream by pyffscore; its scale on our LOWESS-smoothed IDs "
        "is a D-8 checkpoint calibration item, not a validated cutoff.")
    lines.append("")

    lines.append("## FF scores (run=machinery_null; |ID| >= 5 retention)")
    lines.append("")
    lines.append(
        f"- Primary (method-mirror, admitted pre-filter): "
        f"`{ff_paths['primary']}`")
    lines.append(
        f"- Sidecar (unfiltered): `{ff_paths['sidecar']}`")
    lines.append(
        f"- Root copies: `{ff_paths['root_primary']}`, "
        f"`{ff_paths['root_sidecar']}`")
    lines.append(
        f"- Pre-filtered inputs: `{filter_info['id_features_csv']}`, "
        f"`{filter_info['id_residues_csv']}` "
        f"({filter_info['n_id_features_before']} -> "
        f"{filter_info['n_id_features_after']} id_features rows; "
        f"{filter_info['n_id_residues_before']} -> "
        f"{filter_info['n_id_residues_after']} id_residues rows).")
    lines.append(
        "- Ave.Score = **unweighted** mean of per-residue mean |ID| "
        "(M3 plan text).  The original R uses a Count-weighted mean; "
        "this is surfaced for the checkpoint, not silently changed.")
    lines.append(
        "- Zero-count hotspots are emitted with Count=Ave=Cor=0 (never "
        "dropped); see the FF logs.")
    lines.append("")
    lines.append("| spot_id | Count admitted | Count unfiltered | dCount "
                 "| Ave admitted | Ave unfiltered | dAve "
                 "| Cor admitted | Cor unfiltered | dCor |")
    lines.append("|---|---|---|---|---|---|---|---|---|---|")
    for _, row in delta.iterrows():
        lines.append(
            f"| {int(row['spot_id'])} "
            f"| {int(row['count_admitted'])} "
            f"| {int(row['count_unfiltered'])} "
            f"| {int(row['delta_count'])} "
            f"| {row['ave_score_admitted']:.6g} "
            f"| {row['ave_score_unfiltered']:.6g} "
            f"| {row['delta_ave_score']:.3g} "
            f"| {row['cor_score_admitted']:.6g} "
            f"| {row['cor_score_unfiltered']:.6g} "
            f"| {row['delta_cor_score']:.3g} |")
    lines.append("")
    max_count_delta = float(delta["delta_count"].abs().max()) \
        if len(delta) else 0.0
    max_cor_delta = float(delta["delta_cor_score"].abs().max()) \
        if len(delta) else 0.0
    lines.append(
        f"**Admitted-vs-unfiltered FF delta:** max |dCount| = "
        f"{max_count_delta:g}; max |dCor.Score| = {max_cor_delta:.6g}. "
        "Positive delta means the admitted pre-filter increased the "
        "score relative to the unfiltered join.")
    lines.append("")

    lines.append("## Runtimes")
    lines.append("")
    lines.append("| stage | seconds |")
    lines.append("|---|---|")
    for key, value in runtimes.items():
        lines.append(f"| {key} | {value:.3f} |")
    lines.append("")
    lines.append("## M2 pseudo-null reuse")
    lines.append("")
    lines.append(
        f"- Reused (not recomputed): `{m2_info['t0a_dir']}`, "
        f"`{m2_info['t0b_dir']}`, `{m2_info['pair_dir']}`.")
    pair = m2_info["pair_report"]
    lines.append(
        f"- Pair summary: {pair['n_case_anchors']} case anchors, "
        f"{pair['n_matched']} matched, {pair['n_unmatched_novel']} "
        f"novel/unmatched, {pair['n_scored']} scored, "
        f"{pair['n_admitted']} admitted.")
    lines.append(f"- {m2_info['short_track_caveat']}")
    lines.append("")
    lines.append("## Outputs")
    lines.append("")
    lines.append(
        "- Hotspots: `adapted/out/pilot/lig1/hotspot/` "
        "(`hotspots.csv`, `hotspot_residues.csv`, `hotspot_voxels.npz`, "
        "`lig1/lig1_out.pdb`, `lig1/lig1.pml`, `lig1/spots/`).")
    lines.append(
        "- FF tables: `ff_admitted/ff_scores.csv`, "
        "`ff_unfiltered/ff_scores.csv`, and the root copies.")
    lines.append(
        "- Provenance: `params_pilot.json` (written last), "
        "`params_threshold_sweep.json`, per-stage params under "
        "`hotspot/` and `ff_*/`.")
    lines.append("")
    parent = os.path.dirname(os.path.abspath(path))
    os.makedirs(parent, exist_ok=True)
    with open(path, "w") as handle:
        handle.write("\n".join(lines))
    logger.info("Wrote lig1 pilot report to %s", path)
    return path


def run_lig1_task(args):
    """Task 2: lig1 hotspots -> M2 reuse -> admitted/unfiltered FF."""
    outdir = LIG1_OUT
    os.makedirs(outdir, exist_ok=True)
    t_start = time.perf_counter()
    threshold, threshold_info = resolve_threshold(args)
    threshold_info = dict(threshold_info)
    threshold_info["threshold"] = threshold

    hotspot_dir = os.path.join(outdir, "hotspot")
    from adapted.pyhotspot.run import run_mode_a

    print(f"[lig1] mode-A hotspots at threshold {threshold:.10g} "
          f"-> {hotspot_dir}")
    hot = run_mode_a(argparse.Namespace(
        top=LIG1["top"], trj=LIG1["trj"], weights=LIG1["weights"],
        probe_name=LIG1["name"], probe_resname=None,
        start=None, stop=None, stride=None,
        exposure_frames=100, occ_threshold=threshold,
        sweep_candidates=12, no_pbc=False, out=hotspot_dir, quiet=False))
    hot_params = hot["params"]
    hotspot_rows = io.read_table(
        os.path.join(hotspot_dir, "hotspots.csv"), "hotspots")

    m2_info = validate_m2_reuse()
    admitted_dir = os.path.join(outdir, "dais_admitted")
    filter_info = filter_admitted(
        os.path.join(M2_PAIR, "id_features.csv"),
        os.path.join(M2_PAIR, "id_residues.csv"),
        admitted_dir)

    from adapted.pyffscore.run import run_scoring
    from adapted.pyffscore.scores import write_ff_scores

    hotspot_residues_csv = os.path.join(
        hotspot_dir, "hotspot_residues.csv")
    primary_dir = os.path.join(outdir, "ff_admitted")
    sidecar_dir = os.path.join(outdir, "ff_unfiltered")
    common_ff_args = dict(
        hotspot_residues_csv=hotspot_residues_csv,
        run=RUN_LABEL, id_retention_min=5.0, multirun_sd_drop=1.0,
        quiet=True)
    print("[lig1] pyffscore primary (admitted=true pre-filter)")
    primary = run_scoring(argparse.Namespace(
        id_features_csv=filter_info["id_features_csv"],
        id_residues_csv=filter_info["id_residues_csv"],
        out=primary_dir, **common_ff_args))
    print("[lig1] pyffscore sidecar (unfiltered)")
    sidecar = run_scoring(argparse.Namespace(
        id_features_csv=os.path.join(M2_PAIR, "id_features.csv"),
        id_residues_csv=os.path.join(M2_PAIR, "id_residues.csv"),
        out=sidecar_dir, **common_ff_args))

    root_primary = os.path.join(outdir, "ff_scores.csv")
    root_sidecar = os.path.join(outdir, "ff_scores_unfiltered.csv")
    write_ff_scores(root_primary, primary["scores"])
    write_ff_scores(root_sidecar, sidecar["scores"])

    id_rows = io.read_table(
        os.path.join(M2_PAIR, "id_features.csv"), "id_features")
    quantiles = {
        "admitted": abs_id_quantiles(id_rows, admitted_only=True),
        "unfiltered": abs_id_quantiles(id_rows, admitted_only=False),
    }
    delta = ff_delta_table(primary["scores"], sidecar["scores"])
    delta_path = os.path.join(outdir, "ff_admitted_vs_unfiltered.csv")
    delta.to_csv(delta_path, index=False)

    hotspot_runtime = float(hot_params.get("runtime_s", 0.0))
    runtimes = {
        "mode_A_hotspots": hotspot_runtime,
        "pyffscore_admitted": float(
            primary["params"].get("runtime_s", 0.0)),
        "pyffscore_unfiltered": float(
            sidecar["params"].get("runtime_s", 0.0)),
        "pilot_total": time.perf_counter() - t_start,
    }
    ff_paths = {
        "primary": os.path.join(primary_dir, "ff_scores.csv"),
        "sidecar": os.path.join(sidecar_dir, "ff_scores.csv"),
        "root_primary": root_primary,
        "root_sidecar": root_sidecar,
        "delta_csv": delta_path,
    }
    report_path = os.path.join(outdir, "pilot_lig1.md")
    render_lig1_report(
        report_path, hotspot_rows, quantiles, delta, runtimes,
        threshold_info, m2_info, filter_info,
        primary["scores"], sidecar["scores"], ff_paths)

    params = base_run_params(
        stage="pilot-lig1",
        input_paths={
            "topology": LIG1["top"],
            "trajectory": LIG1["trj"],
            "weights": LIG1["weights"],
            "m2_t0a": M2_T0A,
            "m2_t0b": M2_T0B,
            "m2_pair": M2_PAIR,
        },
        output_dir=outdir,
        constants_dict={
            "OCC_THRESHOLD_LFS": None,
            "OCC_THRESHOLD_LFS_APPLIED": threshold,
            "ID_RETENTION_MIN": 5.0,
            "ADMIT_GATE": 0.05,
            "RUN_LABEL": RUN_LABEL,
        },
        extra={
            "task": "M4 Task 2 (lig1 pilot)",
            "label": MACHINERY_LABEL,
            "threshold": threshold_info,
            "flags": {
                "probe_resname": None,
                "start": None,
                "stop": None,
                "stride": None,
                "exposure_frames": 100,
                "pbc": True,
                "occ_threshold": threshold,
                "sweep_candidates": 12,
                "id_retention_min": 5.0,
                "admitted_prefilter": True,
                "unfiltered_sidecar": True,
            },
            "hotspots": {
                "dir": hotspot_dir,
                "n_raw_clusters": hot_params.get(
                    "hotspots", {}).get("n_raw_clusters"),
                "n_hotspots": hot_params.get(
                    "hotspots", {}).get("n_hotspots"),
                "hotspot_sizes": hot_params.get(
                    "hotspots", {}).get("hotspot_sizes"),
                "runtime_s": hotspot_runtime,
                "grid_loop_s": hot_params.get("grid_loop_s"),
                "maxrss_kb": hot_params.get("maxrss_kb"),
                "params": os.path.join(
                    hotspot_dir, "params_pyhotspot.json"),
                "grid": os.path.join(
                    hotspot_dir, "grids", "lig1_OCC.dx"),
                "apol_pdb": os.path.join(
                    hotspot_dir, "lig1", "lig1_out.pdb"),
                "pml": os.path.join(
                    hotspot_dir, "lig1", "lig1.pml"),
            },
            "m2_reuse": m2_info,
            "admitted_filter": filter_info,
            "ff": {
                "run_label": RUN_LABEL,
                "retention": "|ID| >= 5 (D-8 scale check open)",
                "ave_score_definition": (
                    "unweighted mean of per-residue mean |ID| "
                    "(M3 plan text); original R is Count-weighted "
                    "-- surfaced, not changed"),
                "paths": ff_paths,
                "primary_params": os.path.join(
                    primary_dir, "params_pyffscore.json"),
                "sidecar_params": os.path.join(
                    sidecar_dir, "params_pyffscore.json"),
                "delta_summary": {
                    "max_abs_delta_count": float(
                        delta["delta_count"].abs().max())
                    if len(delta) else 0.0,
                    "max_abs_delta_ave_score": float(
                        delta["delta_ave_score"].abs().max())
                    if len(delta) else 0.0,
                    "max_abs_delta_cor_score": float(
                        delta["delta_cor_score"].abs().max())
                    if len(delta) else 0.0,
                },
                "per_spot_delta": json.loads(
                    delta.to_json(orient="records")),
            },
            "id_quantiles": quantiles,
            "runtimes_s": runtimes,
            "outputs": {
                "report": report_path,
                "ff_scores": root_primary,
                "ff_scores_unfiltered": root_sidecar,
                "hotspots_csv": os.path.join(
                    hotspot_dir, "hotspots.csv"),
                "hotspot_residues_csv": hotspot_residues_csv,
                "hotspot_voxels_npz": os.path.join(
                    hotspot_dir, "hotspot_voxels.npz"),
            },
            "caveats": [
                "D-2: pseudo-null machinery only; no water/t1 validation.",
                "M2 short tracks (median length 1; 35/84 matched) make "
                "ID/FF sparse; calibration is a checkpoint decision.",
                "D-8: author 20-30 raw-cluster band absent on lig1; "
                "max-count plateau used; see threshold_choice.json.",
                "Ave.Score unweighted per plan; R is Count-weighted.",
                THRESHOLD_SET_NOTE,
            ],
        },
    )
    params_path = os.path.join(outdir, "params_pilot.json")
    write_params_json(params_path, params)
    print(
        f"[lig1] done: {len(hotspot_rows)} hotspots, "
        f"{len(primary['scores'])} FF rows (admitted), "
        f"max |dCor|={params['ff']['delta_summary']['max_abs_delta_cor_score']:.6g}"
        f" -> {outdir}")
    return {"params": params, "report": report_path,
            "delta": delta, "quantiles": quantiles}


def assert_frame_weight_contract(top, trj, weights_path, expect_frames,
                                 tol=1.0e-6):
    """Explicit data-derived frame/weight asserts (D-12; lig8 mascot)."""
    import MDAnalysis as mda

    universe = mda.Universe(top, trj)
    n_frames = int(len(universe.trajectory))
    raw = read_weight_values(weights_path)
    raw_sum = float(raw.sum())
    if expect_frames is not None and n_frames != int(expect_frames):
        raise AssertionError(
            f"frame-count mascot failed: trajectory has {n_frames}, "
            f"expected {expect_frames}")
    if len(raw) != n_frames:
        raise AssertionError(
            f"weights/frame mismatch: {len(raw)} weights vs {n_frames} "
            "frames")
    if abs(raw_sum - 1.0) >= tol:
        raise AssertionError(
            f"weight normalization failed: |sum-1|={abs(raw_sum - 1.0):.3e}"
            f" >= {tol:.1e}")
    weights = load_weights(weights_path, n_frames)
    info = {
        "n_frames": n_frames,
        "n_weights": int(len(raw)),
        "expected_frames": (int(expect_frames)
                            if expect_frames is not None else None),
        "raw_weight_sum": raw_sum,
        "abs_sum_minus_1": abs(raw_sum - 1.0),
        "weight_sum_tol": tol,
        "normalized_sum": float(weights.sum()),
        "assert": "n_frames == len(weights)" +
                  (f" == {int(expect_frames)}" if expect_frames
                   is not None else "") +
                  " and |sum(weights)-1| < 1e-6: PASS",
    }
    logger.info("Frame/weight contract: %s", info["assert"])
    return info


def run_lig8_dais_arm(top, trj, out_console):
    """Optional cheap 500-frame lig8 arm (GUDHI via PYTHONPATH)."""
    gudhi_path = os.path.join("tmp", "gudhi_pkg")
    env = os.environ.copy()
    existing = env.get("PYTHONPATH")
    env["PYTHONPATH"] = (gudhi_path if not existing else
                         gudhi_path + os.pathsep + existing)
    cmd = [
        sys.executable, "-u", "-m", "adapted.pydais.run",
        "--system", "lig8_t0a",
        "--top", top, "--trj", trj,
        "--n-frames", "500", "--frame-offset", "0",
    ]
    t0 = time.perf_counter()
    parent = os.path.dirname(os.path.abspath(out_console))
    os.makedirs(parent, exist_ok=True)
    with open(out_console, "w") as handle:
        completed = subprocess.run(
            cmd, cwd=os.getcwd(), env=env, stdout=handle,
            stderr=subprocess.STDOUT, check=False)
    wall = time.perf_counter() - t0
    params_path = os.path.join(
        "adapted", "out", "dais", "lig8_t0a", "params_pydais.json")
    info = {
        "requested": True,
        "command": "PYTHONPATH=tmp/gudhi_pkg " + " ".join(cmd[1:]),
        "returncode": int(completed.returncode),
        "wall_seconds": wall,
        "console_log": out_console,
        "out_dir": os.path.join("adapted", "out", "dais", "lig8_t0a"),
        "params": params_path if os.path.exists(params_path) else None,
        "status": "ok" if completed.returncode == 0 else "failed",
    }
    if completed.returncode == 0 and os.path.exists(params_path):
        with open(params_path) as handle:
            arm_params = json.load(handle)
        info.update({
            "n_frames": arm_params.get("n_frames"),
            "n_frames_total": arm_params.get("n_frames_total"),
            "n_ca": arm_params.get("n_ca"),
            "n_anchor_series": arm_params.get("n_anchor_series"),
            "arm_wall_seconds": arm_params.get("wall_seconds"),
            "ph": arm_params.get("ph"),
        })
    logger.info("Optional lig8 pydais arm: %s (rc=%d, %.1f s)",
                info["status"], completed.returncode, wall)
    return info


def run_lig8_task(args):
    """Task 3: full 50,008-frame lig8 robustness pass."""
    outdir = LIG8_OUT
    os.makedirs(outdir, exist_ok=True)
    t_start = time.perf_counter()
    threshold, threshold_info = resolve_threshold(args)
    threshold_info = dict(threshold_info)
    threshold_info["threshold"] = threshold

    contract = assert_frame_weight_contract(
        LIG8["top"], LIG8["trj"], LIG8["weights"],
        args.expect_lig8_frames)

    hotspot_dir = os.path.join(outdir, "hotspot")
    from adapted.pyhotspot.run import run_mode_a

    print(f"[lig8] full {contract['n_frames']}-frame mode-A grid + "
          f"hotspots at threshold {threshold:.10g} -> {hotspot_dir}")
    hot = run_mode_a(argparse.Namespace(
        top=LIG8["top"], trj=LIG8["trj"], weights=LIG8["weights"],
        probe_name=LIG8["name"], probe_resname=None,
        start=None, stop=None, stride=None,
        exposure_frames=100, occ_threshold=threshold,
        sweep_candidates=12, no_pbc=False, out=hotspot_dir, quiet=False))
    hot_params = hot["params"]
    hotspot_rows = io.read_table(
        os.path.join(hotspot_dir, "hotspots.csv"), "hotspots")

    lig1_params_path = os.path.join(
        LIG1_OUT, "hotspot", "params_pyhotspot.json")
    lig1_runtime = None
    lig1_rss = None
    if os.path.exists(lig1_params_path):
        with open(lig1_params_path) as handle:
            lig1_params = json.load(handle)
        lig1_runtime = lig1_params.get("runtime_s")
        lig1_rss = lig1_params.get("maxrss_kb")
    runtime = float(hot_params.get("runtime_s", 0.0))
    maxrss_kb = hot_params.get("maxrss_kb")
    comparison = {
        "lig1_runtime_s": lig1_runtime,
        "lig8_runtime_s": runtime,
        "runtime_ratio_lig8_over_lig1": (
            float(runtime / lig1_runtime)
            if lig1_runtime else None),
        "expected_ratio_note": (
            "frame-count ratio 50008/30008 = 1.6665; runtime expected "
            "~1.67x lig1 (M4-PLAN Task 3)"),
        "lig1_maxrss_kb": lig1_rss,
        "lig8_maxrss_kb": maxrss_kb,
        "lig8_maxrss_gb": (float(maxrss_kb) / 1024.0 / 1024.0
                           if maxrss_kb else None),
        "note": "robustness/length case only; NO cross-probe biological "
                "comparison (D-12)",
    }

    dais_arm = None
    if args.with_dais_arm:
        print("[lig8] optional 500-frame pydais arm (GUDHI via "
              "PYTHONPATH=tmp/gudhi_pkg)")
        dais_arm = run_lig8_dais_arm(
            LIG8["top"], LIG8["trj"],
            os.path.join(outdir, "dais_arm_console.log"))

    # Compact robustness report (no biological comparison).
    report_path = os.path.join(outdir, "pilot_lig8.md")
    lines = [
        "# lig8 robustness pass -- MACHINERY / ROBUSTNESS ONLY",
        "",
        "> Full 50,008-frame mode-A grid + hotspot stage at the lig1-derived "
        "D-8 threshold.  No cross-probe biological comparison (D-12).",
        "",
        "## Frame/weight asserts",
        "",
        f"- n_frames = {contract['n_frames']}; n_weights = "
        f"{contract['n_weights']}; expected = {contract['expected_frames']}",
        f"- raw weight sum = {contract['raw_weight_sum']:.15g}; "
        f"|sum-1| = {contract['abs_sum_minus_1']:.3e} (< 1e-6)",
        f"- **{contract['assert']}**",
        "",
        "## Hotspots",
        "",
        f"- Threshold: **{threshold:.10g}** (same as lig1)",
        f"- Raw clusters: **{hot_params.get('hotspots', {}).get('n_raw_clusters')}**"
        f"; post-merge hotspots: "
        f"**{hot_params.get('hotspots', {}).get('n_hotspots')}**",
        f"- Hotspot sizes (voxels): "
        f"{hot_params.get('hotspots', {}).get('hotspot_sizes')}",
        f"- Grid: `{os.path.join(hotspot_dir, 'grids', 'lig8_OCC.dx')}`",
        f"- APOL PDB: `{os.path.join(hotspot_dir, 'lig8', 'lig8_out.pdb')}`",
        "",
        "| spot_id | n_voxels | patch_n_residues | centroid_x | "
        "centroid_y | centroid_z |",
        "|---|---|---|---|---|---|",
    ]
    for row in hotspot_rows:
        lines.append(
            f"| {row['spot_id']} | {row['n_voxels']} | "
            f"{row['patch_n_residues']} | {row['centroid_x']:.4f} | "
            f"{row['centroid_y']:.4f} | {row['centroid_z']:.4f} |")
    lines += [
        "",
        "## Runtime / memory vs lig1",
        "",
        "| metric | lig1 | lig8 |",
        "|---|---|---|",
        f"| runtime (s) | {lig1_runtime} | {runtime} |",
        f"| max RSS (KiB) | {lig1_rss} | {maxrss_kb} |",
        f"| runtime ratio lig8/lig1 | "
        f"{comparison['runtime_ratio_lig8_over_lig1']} | (expected ~1.67) |",
        "",
        f"- {comparison['expected_ratio_note']}",
        "",
        "## Optional pydais lig8 arm",
        "",
    ]
    if dais_arm is None:
        lines.append("- Not requested in this run (`--with-dais-arm` off).")
    else:
        lines.append(
            f"- Status: **{dais_arm['status']}** (rc={dais_arm['returncode']}"
            f", wall {dais_arm['wall_seconds']:.1f} s); output "
            f"`{dais_arm['out_dir']}`; console `{dais_arm['console_log']}`.")
        if dais_arm.get("n_frames"):
            lines.append(
                f"- Frames: {dais_arm['n_frames']} of "
                f"{dais_arm['n_frames_total']}; C-alpha: "
                f"{dais_arm['n_ca']}; anchor series: "
                f"{dais_arm['n_anchor_series']}.")
    lines.append("")
    with open(report_path, "w") as handle:
        handle.write("\n".join(lines))
    logger.info("Wrote lig8 robustness report to %s", report_path)

    params = base_run_params(
        stage="pilot-lig8-robustness",
        input_paths={
            "topology": LIG8["top"],
            "trajectory": LIG8["trj"],
            "weights": LIG8["weights"],
        },
        output_dir=outdir,
        constants_dict={
            "OCC_THRESHOLD_LFS": None,
            "OCC_THRESHOLD_LFS_APPLIED": threshold,
            "ID_RETENTION_MIN": 5.0,
        },
        extra={
            "task": "M4 Task 3 (lig8 robustness)",
            "label": "robustness/length case; no cross-probe biological "
                     "comparison (D-12)",
            "threshold": threshold_info,
            "flags": {
                "probe_resname": None,
                "start": None,
                "stop": None,
                "stride": None,
                "exposure_frames": 100,
                "pbc": True,
                "occ_threshold": threshold,
                "sweep_candidates": 12,
                "expect_lig8_frames": args.expect_lig8_frames,
                "with_dais_arm": bool(args.with_dais_arm),
            },
            "frame_weight_contract": contract,
            "hotspots": {
                "dir": hotspot_dir,
                "n_raw_clusters": hot_params.get(
                    "hotspots", {}).get("n_raw_clusters"),
                "n_hotspots": hot_params.get(
                    "hotspots", {}).get("n_hotspots"),
                "hotspot_sizes": hot_params.get(
                    "hotspots", {}).get("hotspot_sizes"),
                "runtime_s": runtime,
                "grid_loop_s": hot_params.get("grid_loop_s"),
                "maxrss_kb": maxrss_kb,
                "params": os.path.join(
                    hotspot_dir, "params_pyhotspot.json"),
                "grid": os.path.join(
                    hotspot_dir, "grids", "lig8_OCC.dx"),
                "apol_pdb": os.path.join(
                    hotspot_dir, "lig8", "lig8_out.pdb"),
                "pml": os.path.join(
                    hotspot_dir, "lig8", "lig8.pml"),
            },
            "runtime_comparison": comparison,
            "optional_dais_arm": dais_arm,
            "runtimes_s": {
                "mode_A_hotspots": runtime,
                "pilot_total": time.perf_counter() - t_start,
            },
            "outputs": {
                "report": report_path,
                "hotspots_csv": os.path.join(
                    hotspot_dir, "hotspots.csv"),
                "hotspot_residues_csv": os.path.join(
                    hotspot_dir, "hotspot_residues.csv"),
                "hotspot_voxels_npz": os.path.join(
                    hotspot_dir, "hotspot_voxels.npz"),
            },
        },
    )
    params_path = os.path.join(outdir, "params_pilot_lig8.json")
    write_params_json(params_path, params)
    print(
        f"[lig8] done: {contract['n_frames']} frames, "
        f"{len(hotspot_rows)} hotspots, runtime {runtime:.1f} s "
        f"(ratio {comparison['runtime_ratio_lig8_over_lig1']}), "
        f"maxrss {maxrss_kb} KiB -> {outdir}")
    return {"params": params, "report": report_path}


def build_parser():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sweep", action="store_true",
                        help="Task 1: refined lig1 threshold sweep + D-8 "
                             "choice")
    parser.add_argument("--lig1", action="store_true",
                        help="Task 2: lig1 end-to-end pilot")
    parser.add_argument("--lig8", action="store_true",
                        help="Task 3: lig8 robustness pass")
    parser.add_argument("--all", action="store_true",
                        help="Tasks 1+2+3 in order (one-command pilot)")
    parser.add_argument("--threshold", type=float, default=None,
                        help="override the D-8 threshold (default: "
                             "recorded Task-1 choice)")
    parser.add_argument("--sweep-min", type=float, default=1.0e-5)
    parser.add_argument("--sweep-max", type=float, default=2.0e-4)
    parser.add_argument("--sweep-points", type=int, default=48)
    parser.add_argument(
        "--with-dais-arm", action="store_true",
        help="Task 3 bonus: run one 500-frame pydais lig8 arm "
             "(PYTHONPATH=tmp/gudhi_pkg)")
    parser.add_argument(
        "--expect-lig8-frames", type=int, default=None,
        help="optional lig8 frame-count mascot (M4 Task 3 uses 50008); "
             "data-derived counts are always used, this only asserts "
             "the documented inventory value")
    return parser


def main(argv=None):
    args = build_parser().parse_args(argv)
    if not any((args.sweep, args.lig1, args.lig8, args.all)):
        raise SystemExit(
            "select at least one of --sweep --lig1 --lig8 --all")
    if args.all:
        args.sweep = True
        args.lig1 = True
        args.lig8 = True
        if args.expect_lig8_frames is None:
            args.expect_lig8_frames = 50008
        args.with_dais_arm = True
    results = {}
    if args.sweep:
        results["sweep"] = run_threshold_task(args)
    if args.lig1:
        results["lig1"] = run_lig1_task(args)
    if args.lig8:
        results["lig8"] = run_lig8_task(args)
    return results


if __name__ == "__main__":
    main()