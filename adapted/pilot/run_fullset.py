"""Fullset extension: all 10 completed BRD4 probes (M4 checkpoint D-14).

This driver ORCHESTRATES the existing, validated modules; it does not modify
them.  It builds the eight missing mode-A probes (lig2, lig3, lig4, lig5,
lig6, lig7, lig9, lig10), reuses the M4-approved lig1/lig8 grids and
hotspots, composes the cross-probe merge at data level through
``adapted.pyhotspot.hotspot_stage.merge_clusters``, runs the M2/M3
machinery-null DAIS/FF chain for each NEW probe, and writes the merged BRD4
hotspot tables plus APOL/PyMOL viewer outputs.

Scope and labels (DECISIONS D-1/D-2/D-12/D-14):

* ligMQO is excluded (D-1); all 10 completed probes are lig1..lig10.
* Frame counts are data-derived; nominal probes assert 30,008 frames and
  lig8 asserts 50,008, with ``n_frames == len(weights)`` and
  ``|sum(weights)-1| < 1e-6`` recorded per probe.
* Every ID/FF product is labeled ``run=machinery_null``: two disjoint
  500-frame subsets of the same t0 arm, no water control and no t1 repeat
  (D-2).  These are machinery checks, NOT biological or method-validation
  evidence.  The occupancy grids, cross-probe merge, hotspot tables,
  patches, and viewer files are real analysis outputs of the approved
  pipeline; no biological claim is attached to them here.
* ``OCC_THRESHOLD_LFS`` is the locked constants.py default (D-8 backfill /
  D-14); no per-run override is needed.
* Module sources under ``adapted/common``, ``adapted/pyhotspot``,
  ``adapted/pydais`` and ``adapted/pyffscore`` are import-only.

CLI::

    PYTHONPATH=tmp/gudhi_pkg python -u -m adapted.pilot.run_fullset --all
    PYTHONPATH=tmp/gudhi_pkg python -u -m adapted.pilot.run_fullset \
        --verify-rerun lig2
    PYTHONPATH=tmp/gudhi_pkg python -u -m adapted.pilot.run_fullset \
        --finalize

``--all`` builds/reuses the eight new grids and their DAIS/FF chains, then
merges all 10 and writes ``fullset_report.md`` + ``params_fullset.json``
(last).  ``--verify-rerun`` performs an independent full-grid rebuild of one
new probe into ``adapted/out/pilot/fullset/rerun_check/`` and compares the
DX SHA-256.  ``--finalize`` re-composes merge/report/provenance from existing
artifacts, incorporating the rerun evidence.

References: Koseki et al. 2025 (J. Chem. Inf. Model. 65:5567,
doi:10.1021/acs.jcim.4c02111) and the DAIS paper (Comput. Struct.
Biotechnol. J. 21:2950, doi:10.1016/j.csbj.2023.05.009).  Clean-room
orchestration; no AGPL source text copied.  Deviations carried by the
modules: 3.5 A radii (D-4), exposure approximation, WHAM-weighted-mean
aggregation over the merged HREX stream (D-12), LOWESS-vs-MARS (D-3),
GUDHI-vs-Dionysus feature locations, pseudo-null short-track sparsity, and
unweighted Ave.Score (M3 plan text).
"""

import argparse
import csv
import hashlib
import json
import logging
import math
import os
import time
from pathlib import Path

import numpy as np
import pandas as pd

from adapted.common import constants, io
from adapted.common.grids import linear_indices, read_dx
from adapted.common.provenance import (
    base_run_params,
    setup_logging,
    write_params_json,
)
from adapted.common.weights import read_weight_values

logger = logging.getLogger(__name__)

RUN_LABEL = "machinery_null"
MACHINERY_LABEL = (
    "MACHINERY CHECK / PSEUDO-NULL -- two disjoint 500-frame subsets of "
    "the same t0 arm (D-2); NOT method validation, NOT a water control, "
    "NOT biological evidence."
)

NEW_LIGS = ("lig2", "lig3", "lig4", "lig5", "lig6", "lig7", "lig9",
            "lig10")
ALL_LIGS = tuple(f"lig{i}" for i in range(1, 11))
NOMINAL_FRAMES = 30008
LIG8_FRAMES = 50008
N_ARM_FRAMES = int(constants.N_ARM_FRAMES)

HOTSPOT_ROOT = os.path.join("adapted", "out", "hotspot")
DAIS_ROOT = os.path.join("adapted", "out", "dais")
PILOT_ROOT = os.path.join("adapted", "out", "pilot")
FULLSET_ROOT = os.path.join(PILOT_ROOT, "fullset")

EXISTING_HOTSPOT_DIRS = {
    "lig1": os.path.join(PILOT_ROOT, "lig1", "hotspot"),
    "lig8": os.path.join(PILOT_ROOT, "lig8", "hotspot"),
}
EXISTING_DAIS = {
    "lig1_t0a": os.path.join(DAIS_ROOT, "lig1_t0a"),
    "lig1_t0b": os.path.join(DAIS_ROOT, "lig1_t0b"),
    "lig1_null": os.path.join(DAIS_ROOT, "lig1_null"),
    "lig8_t0a": os.path.join(DAIS_ROOT, "lig8_t0a"),
}
M4_LIG1_FF = {
    "admitted": os.path.join(PILOT_ROOT, "lig1", "ff_admitted"),
    "unfiltered": os.path.join(PILOT_ROOT, "lig1", "ff_unfiltered"),
    "dais_admitted": os.path.join(PILOT_ROOT, "lig1", "dais_admitted"),
}


def lig_inputs(lig):
    return {
        "name": lig,
        "top": os.path.join("tmp", "LFS-hrex", lig, "v1.pdb"),
        "trj": os.path.join("tmp", "LFS-hrex", lig, "v1.xtc"),
        "weights": os.path.join("tmp", "LFS-hrex", lig, "weights.xvg"),
    }


def hotspot_dir(lig):
    if lig in EXISTING_HOTSPOT_DIRS:
        return EXISTING_HOTSPOT_DIRS[lig]
    return os.path.join(HOTSPOT_ROOT, lig)


def grid_path(lig):
    return os.path.join(hotspot_dir(lig), "grids", f"{lig}_OCC.dx")


def exposure_path(lig):
    return os.path.join(hotspot_dir(lig), "exposure",
                        f"{lig}_exposure.npz")


def hotspot_params_path(lig):
    return os.path.join(hotspot_dir(lig), "params_pyhotspot.json")


def expected_frames(lig):
    return LIG8_FRAMES if lig == "lig8" else NOMINAL_FRAMES


def sha256_file(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def read_json(path):
    with open(path) as handle:
        return json.load(handle)


def write_json(path, payload):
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


def write_csv(path, rows, fieldnames):
    parent = os.path.dirname(os.path.abspath(path))
    os.makedirs(parent, exist_ok=True)
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames,
                                extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)
    return path


def _exists_all(paths):
    return all(os.path.exists(path) for path in paths)


def _hotspot_complete(lig):
    """True when a new probe's mode-A output is complete and at the lock."""
    hdir = hotspot_dir(lig)
    params_path = hotspot_params_path(lig)
    required = [
        grid_path(lig), exposure_path(lig), params_path,
        os.path.join(hdir, "hotspots.csv"),
        os.path.join(hdir, "hotspot_residues.csv"),
        os.path.join(hdir, "hotspot_voxels.npz"),
        os.path.join(hdir, "spot_probe.csv"),
        os.path.join(hdir, "spot_probe.toml"),
        os.path.join(hdir, lig, f"{lig}_out.pdb"),
        os.path.join(hdir, lig, f"{lig}.pml"),
    ]
    if not _exists_all(required):
        return False
    try:
        params = read_json(params_path)
        hot = params.get("hotspots", {})
        if not hot.get("ran"):
            return False
        if int(params.get("n_frames_full", -1)) != expected_frames(lig):
            return False
        threshold = float(hot.get("threshold", float("nan")))
        if not math.isclose(threshold, float(constants.OCC_THRESHOLD_LFS),
                            rel_tol=1.0e-9, abs_tol=0.0):
            return False
        n_hot = int(hot.get("n_hotspots", 0))
        if n_hot < 1:
            return False
        for sid in range(1, n_hot + 1):
            if not os.path.exists(os.path.join(
                    hdir, lig, "spots", f"spot{sid}.pdb")):
                return False
        return True
    except (OSError, ValueError, TypeError, json.JSONDecodeError):
        return False


def ensure_new_grid(lig, force=False):
    """Build one new mode-A grid + per-probe hotspots, or reuse a complete run."""
    if lig not in NEW_LIGS:
        raise ValueError(f"{lig} is not a new fullset probe: {NEW_LIGS}")
    if not force and _hotspot_complete(lig):
        params = read_json(hotspot_params_path(lig))
        logger.info("%s: reusing complete mode-A output %s",
                    lig, hotspot_dir(lig))
        return {"params": params, "action": "reused_existing_fullset",
                "contract": check_frame_weight_params(lig, params)}

    from adapted.pilot.run_pilot import assert_frame_weight_contract
    from adapted.pyhotspot.run import run_mode_a

    inputs = lig_inputs(lig)
    t0 = time.perf_counter()
    contract = assert_frame_weight_contract(
        inputs["top"], inputs["trj"], inputs["weights"],
        expected_frames(lig))
    logger.info("%s: building mode-A grid + hotspots (threshold %.10g)",
                lig, constants.OCC_THRESHOLD_LFS)
    hot = run_mode_a(argparse.Namespace(
        top=inputs["top"], trj=inputs["trj"],
        weights=inputs["weights"], probe_name=lig, probe_resname=None,
        start=None, stop=None, stride=None,
        exposure_frames=constants.EXPOSURE_N_FRAMES,
        occ_threshold=float(constants.OCC_THRESHOLD_LFS),
        sweep_candidates=12, no_pbc=False, out=hotspot_dir(lig),
        quiet=False))
    params = hot["params"]
    check = check_frame_weight_params(lig, params)
    if not hot["hotspots"].get("ran"):
        raise RuntimeError(f"{lig}: hotspot stage did not run")
    logger.info(
        "%s: mode-A complete in %.1f s: %d raw clusters, %d hotspots",
        lig, time.perf_counter() - t0,
        hot["hotspots"].get("n_raw_clusters"),
        hot["hotspots"].get("n_hotspots"))
    return {"params": params, "action": "built",
            "contract": check,
            "wall_seconds": time.perf_counter() - t0,
            "explicit_contract": contract}


def check_frame_weight_params(lig, params):
    """Assert the D-12 frame/weight contract from completed provenance."""
    n_frames = int(params.get("n_frames_full", -1))
    weights = params.get("weights", {})
    n_weights = int(weights.get("n_weights", -1))
    weight_sum = float(weights.get("sum", float("nan")))
    expected = expected_frames(lig)
    if n_frames != n_weights:
        raise AssertionError(
            f"{lig}: n_frames {n_frames} != n_weights {n_weights}")
    if n_frames != expected:
        raise AssertionError(
            f"{lig}: n_frames {n_frames} != documented {expected}")
    if not math.isfinite(weight_sum) or abs(weight_sum - 1.0) >= 1.0e-6:
        raise AssertionError(
            f"{lig}: |sum(weights)-1| = {abs(weight_sum - 1.0):.3e} "
            ">= 1e-6")
    return {
        "n_frames": n_frames,
        "n_weights": n_weights,
        "expected_frames": expected,
        "weight_sum": weight_sum,
        "abs_sum_minus_1": abs(weight_sum - 1.0),
        "assert": ("n_frames == len(weights) == %d and "
                   "|sum(weights)-1| < 1e-6: PASS" % expected),
    }


def load_probe_bundle(lig):
    """Load grid + exact pooled exposure + per-probe clusters for one probe.

    Exposure NPZ stores SASA masks and frame numbers but not positions; the
    100 pooled frames are re-read from the read-only trajectory exactly as
    in the M4 pilot helper.  Raw clusters are recomputed at the locked
    threshold and checked against the saved per-probe hotspot voxel sets.
    """
    from adapted.pyhotspot.build_grid import protein_heavy_selection
    from adapted.pyhotspot.exposure import ExposureResult
    from adapted.pyhotspot.hotspot_stage import detect_probe_clusters

    import MDAnalysis as mda

    inputs = lig_inputs(lig)
    grid = read_dx(grid_path(lig))
    saved = np.load(exposure_path(lig))
    frame_numbers = np.asarray(saved["frame_numbers"], dtype=np.int64)
    exposed_indices = np.asarray(saved["exposed_indices"], dtype=np.int64)

    universe = mda.Universe(inputs["top"], inputs["trj"])
    protein = protein_heavy_selection(universe)
    if saved["sasa_max"].shape[0] != protein["indices"].size:
        raise ValueError(
            f"{lig}: exposure/protein-heavy size mismatch: "
            f"{saved['sasa_max'].shape[0]} vs {protein['indices'].size}")
    positions = []
    for frame_number in frame_numbers:
        universe.trajectory[int(frame_number)]
        heavy_positions = np.asarray(
            universe.atoms.positions, dtype=np.float64)[protein["indices"]]
        positions.append(heavy_positions[exposed_indices])
    pooled = (np.vstack(positions) if positions else
              np.zeros((0, 3), dtype=np.float64))
    exposure = ExposureResult(
        sasa_max=np.asarray(saved["sasa_max"]),
        exposed_mask=np.asarray(saved["exposed_mask"]),
        exposed_indices=exposed_indices,
        positions=pooled,
        atom_indices=np.tile(exposed_indices, frame_numbers.size),
        frame_indices=np.repeat(frame_numbers, exposed_indices.size),
    )
    clusters = detect_probe_clusters(
        lig, grid, float(constants.OCC_THRESHOLD_LFS), exposure)
    verify_clusters_against_saved(lig, clusters, grid.shape)
    logger.info(
        "%s: loaded grid %s + %d exposure frames -> %d raw clusters",
        lig, grid.shape, frame_numbers.size, len(clusters))
    return {
        "lig": lig,
        "grid": grid,
        "exposure": exposure,
        "protein": protein,
        "clusters": clusters,
        "frame_numbers": frame_numbers,
    }


def verify_clusters_against_saved(lig, clusters, shape):
    """Assert recomputed raw clusters equal the saved per-probe hotspots."""
    voxel_map = io.read_hotspot_voxels(
        os.path.join(hotspot_dir(lig), "hotspot_voxels.npz"))
    if len(voxel_map) != len(clusters):
        raise AssertionError(
            f"{lig}: recomputed {len(clusters)} clusters but saved "
            f"{len(voxel_map)} hotspot voxel sets")
    for sid, cluster in enumerate(clusters, start=1):
        saved = np.asarray(voxel_map[sid], dtype=np.int64).reshape(-1, 3)
        saved_flat = linear_indices(saved, shape)
        if not np.array_equal(np.sort(cluster.voxel_flat),
                              np.sort(saved_flat)):
            raise AssertionError(
                f"{lig}: recomputed cluster {sid} differs from saved "
                "hotspot voxels; refusing a mismatched merge")
    return True


def _scaffold_sample_from_pdb(path, grid):
    """Build a ProbeSample-like scaffold from an existing APOL PDB."""
    from adapted.pyhotspot.build_grid import protein_heavy_selection
    from adapted.pyhotspot.read_pmap import ProbeSample

    import MDAnalysis as mda

    universe = mda.Universe(path)
    protein = protein_heavy_selection(universe)
    positions = np.asarray(
        universe.atoms.positions, dtype=np.float64)[protein["indices"]]
    return ProbeSample(
        name="fullset",
        grid=grid,
        frame_pdbs=[],
        n_frames=1,
        probe_resname="",
        n_probe_heavy_atoms=0,
        protein_heavy_resids=protein["resids"],
        protein_heavy_resnames=protein["resnames"],
        protein_heavy_names=protein["names"],
        protein_heavy_elements=protein["elements"],
        protein_heavy_chainids=protein["chainids"],
        protein_heavy_serials=np.arange(
            1, protein["resids"].size + 1, dtype=np.int64),
        protein_positions=positions[None, :, :],
        probe_positions=np.zeros((1, 0, 3), dtype=np.float64),
    )


def pml_is_pure_command(path):
    """Return (pure, offending_lines) for a PyMOL .pml file."""
    offenders = []
    with open(path) as handle:
        for lineno, line in enumerate(handle, start=1):
            if line.lstrip().lower().startswith("python"):
                offenders.append({"line": lineno, "text": line.rstrip()})
    return (not offenders), offenders


def _arm_required(system):
    out_dir = os.path.join(DAIS_ROOT, system)
    return {
        "out_dir": out_dir,
        "frames": os.path.join(out_dir, "dais_frames", f"{system}.npz"),
        "features_csv": os.path.join(out_dir, "dais_features.csv"),
        "feature_atoms": os.path.join(out_dir, "feature_atoms.npz"),
        "series": os.path.join(out_dir, "dais_series.npz"),
        "fingerprint": os.path.join(out_dir, "run_fingerprint.json"),
        "params": os.path.join(out_dir, "params_pydais.json"),
        "log": os.path.join(out_dir, "pydais.log"),
    }


def _arm_reusable(system, n_total, offset):
    from adapted.pydais import ca_frames

    paths = _arm_required(system)
    if not _exists_all(paths.values()):
        return False, None
    try:
        params = read_json(paths["params"])
        expected_indices = ca_frames.even_frame_indices(
            n_total, N_ARM_FRAMES, offset)
        if params.get("system") != system:
            return False, None
        if int(params.get("n_frames", -1)) != N_ARM_FRAMES:
            return False, None
        if int(params.get("n_frames_total", -1)) != int(n_total):
            return False, None
        if int(params.get("frame_offset", -1)) != int(offset):
            return False, None
        if not np.array_equal(
                np.asarray(params.get("frame_indices"), dtype=np.int64),
                expected_indices):
            return False, None
        return True, params
    except (OSError, ValueError, TypeError, json.JSONDecodeError):
        return False, None


def ensure_dais_arm(lig, arm_suffix, offset, force=False):
    """Run/reuse one 500-frame arm under adapted/out/dais."""
    from adapted.pydais.run import run_arm

    system = f"{lig}_{arm_suffix}"
    inputs = lig_inputs(lig)
    n_total = len(read_weight_values(inputs["weights"]))
    reusable, params = _arm_reusable(system, n_total, offset)
    if reusable and not force:
        logger.info("%s: reusing complete DAIS arm", system)
        return {"system": system, "params": params,
                "action": "reused_existing", "out_dir": _arm_required(
                    system)["out_dir"]}
    t0 = time.perf_counter()
    result = run_arm(
        system=system, top=inputs["top"], trj=inputs["trj"],
        out_root=DAIS_ROOT, n_frames=N_ARM_FRAMES, frame_offset=offset,
        n_workers=None, quiet=False)
    wall = time.perf_counter() - t0
    logger.info("%s: DAIS arm complete in %.1f s", system, wall)
    return {"system": system, "params": result["params"],
            "action": "built", "out_dir": result["out_dir"],
            "wall_seconds": wall}


def filter_admitted_general(id_features_path, id_residues_path, outdir, lig):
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
        "lig": lig,
        "label": MACHINERY_LABEL,
        "run": RUN_LABEL,
        "filter": ("admitted == True on id_features; id_residues restricted "
                   "to the same (case, pair_id) keys"),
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
    write_json(report_path, report)
    logger.info(
        "%s admitted pre-filter: id_features %d -> %d; id_residues %d -> %d",
        lig, len(features), len(admitted), len(residues),
        len(filtered_residues))
    return report


def ff_delta_table(primary_scores, sidecar_scores):
    left = primary_scores[["spot_id", "count", "ave_score", "cor_score"]]
    right = sidecar_scores[["spot_id", "count", "ave_score", "cor_score"]]
    merged = left.merge(
        right, on="spot_id", how="outer",
        suffixes=("_admitted", "_unfiltered"), validate="one_to_one")
    merged = merged.sort_values("spot_id").reset_index(drop=True)
    for column in ("count", "ave_score", "cor_score"):
        merged[f"delta_{column}"] = (
            merged[f"{column}_admitted"].fillna(0.0)
            - merged[f"{column}_unfiltered"].fillna(0.0))
    return merged


def run_ff_joins(lig, pair_dir, force=False):
    """Admitted-primary + unfiltered-sidecar FF joins for one new probe."""
    from adapted.pyffscore.run import run_scoring
    from adapted.pyffscore.scores import write_ff_scores

    del force  # FF is cheap and deterministic; always refresh in place.
    lig_full = os.path.join(FULLSET_ROOT, lig)
    admitted_dir = os.path.join(lig_full, "dais_admitted")
    filter_info = filter_admitted_general(
        os.path.join(pair_dir, "id_features.csv"),
        os.path.join(pair_dir, "id_residues.csv"),
        admitted_dir, lig)
    hotspot_residues_csv = os.path.join(
        hotspot_dir(lig), "hotspot_residues.csv")
    common = dict(
        hotspot_residues_csv=hotspot_residues_csv,
        run=RUN_LABEL,
        id_retention_min=float(constants.ID_RETENTION_MIN),
        multirun_sd_drop=float(constants.MULTIRUN_SD_DROP),
        quiet=True)
    primary_dir = os.path.join(lig_full, "ff_admitted")
    sidecar_dir = os.path.join(lig_full, "ff_unfiltered")
    primary = run_scoring(argparse.Namespace(
        id_features_csv=filter_info["id_features_csv"],
        id_residues_csv=filter_info["id_residues_csv"],
        out=primary_dir, **common))
    sidecar = run_scoring(argparse.Namespace(
        id_features_csv=os.path.join(pair_dir, "id_features.csv"),
        id_residues_csv=os.path.join(pair_dir, "id_residues.csv"),
        out=sidecar_dir, **common))
    root_primary = os.path.join(lig_full, "ff_scores.csv")
    root_sidecar = os.path.join(lig_full, "ff_scores_unfiltered.csv")
    write_ff_scores(root_primary, primary["scores"])
    write_ff_scores(root_sidecar, sidecar["scores"])
    delta = ff_delta_table(primary["scores"], sidecar["scores"])
    delta_path = os.path.join(lig_full, "ff_admitted_vs_unfiltered.csv")
    delta.to_csv(delta_path, index=False)
    paths = {
        "primary": os.path.join(primary_dir, "ff_scores.csv"),
        "sidecar": os.path.join(sidecar_dir, "ff_scores.csv"),
        "root_primary": root_primary,
        "root_sidecar": root_sidecar,
        "delta_csv": delta_path,
        "admitted_filter_report": os.path.join(
            admitted_dir, "admitted_filter_report.json"),
    }
    write_json(os.path.join(lig_full, "ff_join_paths.json"), paths)
    logger.info(
        "%s: FF joins written (admitted primary + unfiltered sidecar)", lig)
    return {"paths": paths, "filter": filter_info,
            "primary_params": primary["params"],
            "sidecar_params": sidecar["params"]}


def run_dais_ff_for_new_lig(lig, force=False):
    """Two disjoint arms -> pseudo-null pair -> admitted/unfiltered FF."""
    from adapted.pydais import ca_frames
    from adapted.pydais.run import run_pair

    if lig not in NEW_LIGS:
        raise ValueError(f"{lig}: DAIS/FF fullset scope is new probes only")
    inputs = lig_inputs(lig)
    n_total = len(read_weight_values(inputs["weights"]))
    offset_b = max(1, int(n_total) // (2 * N_ARM_FRAMES))
    idx_a, idx_b = ca_frames.disjoint_frame_indices(
        n_total, N_ARM_FRAMES, 0, offset_b)
    arm_a = ensure_dais_arm(lig, "t0a", 0, force=force)
    arm_b = ensure_dais_arm(lig, "t0b", offset_b, force=force)
    got_a = np.asarray(arm_a["params"]["frame_indices"], dtype=np.int64)
    got_b = np.asarray(arm_b["params"]["frame_indices"], dtype=np.int64)
    if not np.array_equal(got_a, idx_a) or not np.array_equal(got_b, idx_b):
        raise AssertionError(f"{lig}: arm frame indices differ from the "
                             "deterministic disjoint design")
    if np.intersect1d(got_a, got_b).size:
        raise AssertionError(f"{lig}: t0a/t0b frame sets are not disjoint")

    pair_dir = os.path.join(FULLSET_ROOT, lig, "dais_pair")
    t0 = time.perf_counter()
    pair = run_pair(
        f"{lig}_t0a", f"{lig}_t0b", out_root=DAIS_ROOT,
        pair_out=pair_dir, pseudo_null=True, quiet=False)
    pair_wall = time.perf_counter() - t0
    report = read_json(os.path.join(pair_dir, "pair_report.json"))
    if not report.get("pseudo_null"):
        raise AssertionError(f"{lig}: pair report is not pseudo_null")
    if report.get("case") != f"{lig}_t0a" or \
            report.get("control") != f"{lig}_t0b":
        raise AssertionError(f"{lig}: unexpected pair case/control labels")
    ff = run_ff_joins(lig, pair_dir, force=force)
    logger.info(
        "%s: DAIS/FF chain complete (%d matched, %d scored, %d admitted)",
        lig, report.get("n_matched"), report.get("n_scored"),
        report.get("n_admitted"))
    return {
        "lig": lig,
        "frame_offset_b": offset_b,
        "frame_indices_a": got_a,
        "frame_indices_b": got_b,
        "arm_a": arm_a,
        "arm_b": arm_b,
        "pair_dir": pair_dir,
        "pair_report": report,
        "pair_wall_seconds": pair_wall,
        "ff": ff,
    }


def build_grid_summary():
    """Per-probe grid/build stats and D-12 checks from provenance."""
    rows = []
    for lig in ALL_LIGS:
        params = read_json(hotspot_params_path(lig))
        check = check_frame_weight_params(lig, params)
        hot = params.get("hotspots", {})
        if not hot.get("ran"):
            raise RuntimeError(f"{lig}: hotspot stage missing in {hotspot_dir(lig)}")
        threshold = float(hot["threshold"])
        if not math.isclose(threshold, float(constants.OCC_THRESHOLD_LFS),
                            rel_tol=1.0e-9, abs_tol=0.0):
            raise AssertionError(
                f"{lig}: hotspot threshold {threshold} != locked "
                f"{constants.OCC_THRESHOLD_LFS}")
        grid = params.get("grid", {})
        row = {
            "lig": lig,
            "source": ("M4 reuse" if lig in EXISTING_HOTSPOT_DIRS
                       else "fullset"),
            "hotspot_dir": hotspot_dir(lig),
            "grid_path": grid_path(lig),
            "grid_sha256": sha256_file(grid_path(lig)),
            "n_frames": check["n_frames"],
            "n_weights": check["n_weights"],
            "weight_sum": check["weight_sum"],
            "frame_weight_assert": check["assert"],
            "grid_shape": list(grid.get("counts", [])),
            "grid_delta_A": list(grid.get("delta_A", [])),
            "grid_origin_A": list(grid.get("origin_A", [])),
            "occupancy_sum": grid.get("occupancy_sum"),
            "weighted_instances": grid.get("weighted_instances"),
            "outside_weight_fraction": grid.get(
                "outside_weight_fraction"),
            "runtime_s": params.get("runtime_s"),
            "grid_loop_s": params.get("grid_loop_s"),
            "maxrss_kb": params.get("maxrss_kb"),
            "threshold": threshold,
            "n_raw_clusters": int(hot.get("n_raw_clusters", 0)),
            "n_hotspots": int(hot.get("n_hotspots", 0)),
            "hotspot_sizes": list(hot.get("hotspot_sizes", [])),
        }
        rows.append(row)
    return rows


def merge_all_probes():
    """Data-level cross-probe merge via the module's union-find machinery."""
    from adapted.pyhotspot.hotspot_stage import merge_clusters
    from adapted.pyhotspot.patches import compute_patches

    t0 = time.perf_counter()
    bundles = {lig: load_probe_bundle(lig) for lig in ALL_LIGS}
    shapes = {lig: tuple(bundle["grid"].shape)
              for lig, bundle in bundles.items()}
    unique_shapes = sorted(set(shapes.values()))
    if len(unique_shapes) != 1:
        raise RuntimeError(
            "Composition gap: per-probe grids do not share one voxel shape; "
            f"the module merge requires a shared index grid: {shapes}")
    reference = bundles[ALL_LIGS[0]]["grid"]
    clusters_by_probe = {
        lig: bundles[lig]["clusters"] for lig in ALL_LIGS}
    merged = merge_clusters(
        clusters_by_probe, reference,
        fraction=float(constants.MERGE_OVERLAP_FRACTION))
    if not merged:
        raise RuntimeError("Cross-probe merge produced zero hotspots")
    patches_by_probe = {}
    for lig in ALL_LIGS:
        bundle = bundles[lig]
        patches_by_probe[lig] = compute_patches(
            merged, bundle["exposure"], bundle["protein"]["resids"],
            bundle["protein"]["resnames"])
    tables = io_write_merged_tables(merged, patches_by_probe)
    runtime = time.perf_counter() - t0

    raw_counts = {
        lig: len(bundles[lig]["clusters"]) for lig in ALL_LIGS}
    membership = []
    for hotspot in merged:
        membership.append({
            "spot_id": int(hotspot.spot_id),
            "n_voxels": int(hotspot.n_voxels),
            "n_probes": len(hotspot.probe_types),
            "probe_types": ";".join(hotspot.probe_types),
            "patch_n_residues": next(
                row["patch_n_residues"] for row in tables["hotspots"]
                if row["spot_id"] == hotspot.spot_id),
            "centroid_x": float(hotspot.centroid[0]),
            "centroid_y": float(hotspot.centroid[1]),
            "centroid_z": float(hotspot.centroid[2]),
        })
    membership_hist = {}
    for row in membership:
        key = str(row["n_probes"])
        membership_hist[key] = membership_hist.get(key, 0) + 1
    multi_probe = [row for row in membership if row["n_probes"] >= 2]
    summary = {
        "n_probes": len(ALL_LIGS),
        "probes": list(ALL_LIGS),
        "n_raw_clusters_total": int(sum(raw_counts.values())),
        "raw_counts_by_probe": raw_counts,
        "n_merged_hotspots": len(merged),
        "merge_overlap_fraction": float(
            constants.MERGE_OVERLAP_FRACTION),
        "membership_histogram_n_probes_to_n_spots": membership_hist,
        "n_spots_ge_2_probes": len(multi_probe),
        "spots_ge_2_probes": multi_probe,
        "grid_shapes": {lig: list(shape) for lig, shape in shapes.items()},
        "reference_grid": grid_path(ALL_LIGS[0]),
        "merge_runtime_s": runtime,
        "cluster_reuse_verified": True,
    }
    write_json(os.path.join(FULLSET_ROOT, "merged_summary.json"), summary)
    write_csv(
        os.path.join(FULLSET_ROOT, "per_probe_raw_clusters.csv"),
        [{"lig": lig, "n_raw_clusters": raw_counts[lig]}
         for lig in ALL_LIGS],
        ["lig", "n_raw_clusters"])
    write_csv(
        os.path.join(FULLSET_ROOT, "merged_membership.csv"), membership,
        ["spot_id", "n_voxels", "n_probes", "probe_types",
         "patch_n_residues", "centroid_x", "centroid_y", "centroid_z"])
    logger.info(
        "Merged %d raw clusters across %d probes into %d hotspots "
        "(%d spots have >=2 probes) in %.1f s",
        summary["n_raw_clusters_total"], len(ALL_LIGS), len(merged),
        len(multi_probe), runtime)
    return {"bundles": bundles, "merged": merged,
            "patches_by_probe": patches_by_probe, "tables": tables,
            "summary": summary, "runtime_s": runtime}


def io_write_merged_tables(merged, patches_by_probe):
    from adapted.pyhotspot.apol import write_run_tables

    return write_run_tables(
        FULLSET_ROOT, merged, patches_by_probe, list(ALL_LIGS))


def write_fullset_viewer(merged, grid):
    """Merged fullset_out.pdb + pure-command fullset.pml."""
    from adapted.pyhotspot.apol import write_pml, write_probe_pdb

    scaffold_source = os.path.join(
        EXISTING_HOTSPOT_DIRS["lig1"], "lig1", "lig1_out.pdb")
    sample = _scaffold_sample_from_pdb(scaffold_source, grid)
    pdb_path = os.path.join(FULLSET_ROOT, "fullset_out.pdb")
    pml_path = os.path.join(FULLSET_ROOT, "fullset.pml")
    write_probe_pdb(pdb_path, sample, merged)
    write_pml(pml_path, "fullset_out.pdb", len(merged))
    return {"pdb": pdb_path, "pml": pml_path,
            "scaffold_source": scaffold_source}


def collect_viewer_checks():
    checks = []
    for lig in ALL_LIGS:
        path = os.path.join(hotspot_dir(lig), lig, f"{lig}.pml")
        pure, offenders = pml_is_pure_command(path)
        checks.append({"lig": lig, "path": path, "pure_pml": pure,
                       "offending_lines": offenders})
    fullset_pml = os.path.join(FULLSET_ROOT, "fullset.pml")
    pure, offenders = pml_is_pure_command(fullset_pml)
    checks.append({"lig": "fullset", "path": fullset_pml,
                   "pure_pml": pure, "offending_lines": offenders})
    bad = [row for row in checks if not row["pure_pml"]]
    if bad:
        raise AssertionError(f"Non-pure .pml outputs found: {bad}")
    write_json(os.path.join(FULLSET_ROOT, "viewer_checks.json"),
               {"all_pure_command_language": True, "checks": checks})
    return checks


def _ff_rows_for(lig, pair_dir, ff_dir, source_label):
    pair_report = read_json(os.path.join(pair_dir, "pair_report.json"))
    if not pair_report.get("pseudo_null"):
        raise AssertionError(f"{lig}: pair report is not pseudo_null")
    features = io.read_table(
        os.path.join(pair_dir, "id_features.csv"), "id_features")
    residues = io.read_table(
        os.path.join(pair_dir, "id_residues.csv"), "id_residues")
    primary = io.read_table(
        os.path.join(ff_dir, "ff_admitted", "ff_scores.csv"), "ff_scores")
    sidecar = io.read_table(
        os.path.join(ff_dir, "ff_unfiltered", "ff_scores.csv"),
        "ff_scores")
    for row in primary + sidecar:
        if row.get("run") != RUN_LABEL:
            raise AssertionError(
                f"{lig}: FF row missing run={RUN_LABEL}: {row}")
    hotspots = io.read_table(
        os.path.join(hotspot_dir(lig), "hotspots.csv"), "hotspots")
    if len(primary) != len(hotspots) or len(sidecar) != len(hotspots):
        raise AssertionError(
            f"{lig}: FF rows {len(primary)}/{len(sidecar)} != hotspots "
            f"{len(hotspots)}")
    retained_all = [row for row in features
                    if abs(float(row["id_score"])) >=
                    float(constants.ID_RETENTION_MIN)]
    retained_admitted = [row for row in retained_all if row["admitted"]]
    admitted = [row for row in features if row["admitted"]]
    abs_all = [abs(float(row["id_score"])) for row in features]
    abs_adm = [abs(float(row["id_score"])) for row in admitted]
    return {
        "lig": lig,
        "status": "ok",
        "source": source_label,
        "run_label": RUN_LABEL,
        "pair_dir": pair_dir,
        "ff_dir": ff_dir,
        "n_case_anchors": pair_report.get("n_case_anchors"),
        "n_matched": pair_report.get("n_matched"),
        "n_unmatched_novel": pair_report.get("n_unmatched_novel"),
        "n_scored": len(features),
        "n_admitted": len(admitted),
        "n_id_residue_rows": len(residues),
        "n_retained_unfiltered": len(retained_all),
        "n_retained_admitted": len(retained_admitted),
        "max_abs_id_unfiltered": max(abs_all) if abs_all else None,
        "max_abs_id_admitted": max(abs_adm) if abs_adm else None,
        "n_hotspots": len(hotspots),
        "n_ff_rows_admitted": len(primary),
        "n_ff_rows_unfiltered": len(sidecar),
        "n_nonzero_ff_admitted": sum(
            1 for row in primary if int(row["count"]) > 0),
        "n_nonzero_ff_unfiltered": sum(
            1 for row in sidecar if int(row["count"]) > 0),
        "total_count_admitted": int(sum(
            int(row["count"]) for row in primary)),
        "total_count_unfiltered": int(sum(
            int(row["count"]) for row in sidecar)),
        "ff_admitted_csv": os.path.join(
            ff_dir, "ff_admitted", "ff_scores.csv"),
        "ff_unfiltered_csv": os.path.join(
            ff_dir, "ff_unfiltered", "ff_scores.csv"),
    }


def collect_ff_summary():
    """Per-probe FF availability; lig8 has only one M4 arm and no pair."""
    rows = []
    for lig in ALL_LIGS:
        if lig == "lig8":
            rows.append({
                "lig": lig,
                "status": "not_available_no_pair",
                "source": "M4 lig8_t0a only",
                "run_label": RUN_LABEL,
                "pair_dir": None,
                "ff_dir": None,
                "note": ("Only the optional M4 lig8_t0a arm exists; no "
                         "t0b arm, pair, or FF join is in the approved "
                         "fullset scope (D-14)."),
                "n_hotspots": len(io.read_table(
                    os.path.join(hotspot_dir(lig), "hotspots.csv"),
                    "hotspots")),
            })
            continue
        if lig == "lig1":
            pair_dir = EXISTING_DAIS["lig1_null"]
            ff_dir = os.path.join(PILOT_ROOT, "lig1")
            source = "M4 reuse"
        else:
            pair_dir = os.path.join(FULLSET_ROOT, lig, "dais_pair")
            ff_dir = os.path.join(FULLSET_ROOT, lig)
            source = "fullset"
        rows.append(_ff_rows_for(lig, pair_dir, ff_dir, source))
    write_json(os.path.join(FULLSET_ROOT, "ff_join_summary.json"), rows)
    fields = [
        "lig", "status", "source", "run_label", "n_case_anchors",
        "n_matched", "n_scored", "n_admitted", "n_retained_unfiltered",
        "n_retained_admitted", "n_hotspots", "n_ff_rows_admitted",
        "n_ff_rows_unfiltered", "n_nonzero_ff_admitted",
        "n_nonzero_ff_unfiltered", "total_count_admitted",
        "total_count_unfiltered", "max_abs_id_unfiltered",
        "max_abs_id_admitted", "pair_dir", "ff_dir", "note",
    ]
    write_csv(os.path.join(FULLSET_ROOT, "ff_join_summary.csv"), rows,
              fields)
    n_ok = sum(1 for row in rows if row["status"] == "ok")
    logger.info("FF join availability: %d/%d probes (lig8 has no pair)",
                n_ok, len(ALL_LIGS))
    return rows


def collect_dais_summary():
    """Arm provenance for new probes plus the M4 lig1/lig8 reuse points."""
    rows = []
    for lig in ALL_LIGS:
        for suffix in ("t0a", "t0b"):
            system = f"{lig}_{suffix}"
            if lig == "lig8" and suffix == "t0b":
                rows.append({
                    "lig": lig, "system": system,
                    "status": "not_run_in_scope",
                    "note": "No lig8_t0b in the approved fullset scope.",
                })
                continue
            out_dir = (EXISTING_DAIS.get(system) if lig in ("lig1", "lig8")
                       else os.path.join(DAIS_ROOT, system))
            params_path = os.path.join(out_dir, "params_pydais.json")
            if not os.path.exists(params_path):
                rows.append({"lig": lig, "system": system,
                             "status": "missing", "out_dir": out_dir})
                continue
            params = read_json(params_path)
            ph = params.get("ph", {})
            rows.append({
                "lig": lig,
                "system": system,
                "status": "ok",
                "source": ("M4 reuse" if lig in ("lig1", "lig8")
                           else "fullset"),
                "out_dir": out_dir,
                "n_frames": params.get("n_frames"),
                "n_frames_total": params.get("n_frames_total"),
                "frame_offset": params.get("frame_offset"),
                "n_ca": params.get("n_ca"),
                "n_anchor_series": params.get("n_anchor_series"),
                "n_features": ph.get("n_features"),
                "ph_workers": ph.get("worker_plan", {}).get("workers"),
                "ph_wall_seconds": ph.get("wall_seconds"),
                "arm_wall_seconds": params.get("wall_seconds"),
                "max_worker_rss_kib": ph.get("max_worker_rss_kib"),
                "validation_status": params.get("validation_status"),
            })
    write_json(os.path.join(FULLSET_ROOT, "dais_arm_summary.json"), rows)
    write_csv(
        os.path.join(FULLSET_ROOT, "dais_arm_summary.csv"), rows,
        ["lig", "system", "status", "source", "out_dir", "n_frames",
         "n_frames_total", "frame_offset", "n_ca", "n_anchor_series",
         "n_features", "ph_workers", "ph_wall_seconds",
         "arm_wall_seconds", "max_worker_rss_kib", "validation_status",
         "note"])
    return rows


def composition_gaps(grid_rows, merged_summary):
    deltas = [tuple(row["grid_delta_A"]) for row in grid_rows]
    origins = [tuple(row["grid_origin_A"]) for row in grid_rows]
    return [
        {
            "kind": "expected_cli_boundary",
            "detail": ("pyhotspot mode-A CLI accepts one probe per run; "
                       "the eight new grids/hotspot stages are orchestrated "
                       "as separate calls.  No module change was needed."),
        },
        {
            "kind": "data_level_merge_composition",
            "detail": ("The mode-A CLI has no 10-grid ingest.  Per-probe "
                       "Cluster objects are recomputed from stored grids + "
                       "exposure at the locked threshold, verified against "
                       "saved per-probe hotspot voxels, then passed to the "
                       "module merge_clusters() with one reference grid.  "
                       "This mirrors the module's mode-B composition."),
        },
        {
            "kind": "merged_viewer_composition",
            "detail": ("There is no merged-set APOL CLI; fullset_out.pdb and "
                       "fullset.pml are composed through the low-level "
                       "apol.write_probe_pdb/write_pml writers."),
        },
        {
            "kind": "shared_index_grid_caveat",
            "detail": ("All per-probe grids share shape "
                       f"{merged_summary['grid_shapes']['lig1']}; delta/"
                       "origin vary slightly by probe (ranges recorded in "
                       "params_fullset.json).  merge_clusters uses the "
                       "module's index-space semantics on the lig1 "
                       "reference grid; no resampling or module hack was "
                       "applied."),
            "delta_min": np.min(np.asarray(deltas), axis=0).tolist(),
            "delta_max": np.max(np.asarray(deltas), axis=0).tolist(),
            "origin_min": np.min(np.asarray(origins), axis=0).tolist(),
            "origin_max": np.max(np.asarray(origins), axis=0).tolist(),
        },
    ]


def render_report(path, grid_rows, merged, merged_summary, ff_rows,
                  dais_rows, viewer_checks, rerun_check, runtimes, gaps):
    lines = []
    lines.append("# BRD4 fullset extension report (10 probes)")
    lines.append("")
    lines.append(f"> **{MACHINERY_LABEL}**")
    lines.append("")
    lines.append(
        "All ID/FF values in this report and the per-probe FF tables are "
        "`run=machinery_null` pseudo-null outputs (D-2): two disjoint "
        "500-frame subsets of one t0 arm per probe.  No water-only control "
        "and no t1 repeat exist.  The occupancy grids, cross-probe merge, "
        "hotspot tables, patches, and APOL/PML files are real analysis "
        "outputs of the approved pipeline; no biological or cryptic-site "
        "claim is made here.")
    lines.append("")
    lines.append("## Scope and locked settings")
    lines.append("")
    lines.append(
        f"- Probes: {', '.join(ALL_LIGS)} (ligMQO excluded, D-1).")
    lines.append(
        f"- Locked occupancy threshold: **{constants.OCC_THRESHOLD_LFS:.10g}** "
        "(`adapted/common/constants.py`, D-8 backfill / D-14).")
    lines.append(
        f"- Cross-probe merge: `merge_clusters`, overlap fraction "
        f"**{constants.MERGE_OVERLAP_FRACTION:.2f}**; "
        f"{merged_summary['n_raw_clusters_total']} raw clusters -> "
        f"**{merged_summary['n_merged_hotspots']} merged hotspots**.")
    lines.append(
        "- M4 reuse: lig1 and lig8 grids/hotspots are read from "
        "`adapted/out/pilot/lig1/hotspot/` and "
        "`adapted/out/pilot/lig8/hotspot/`; they were not rebuilt.")
    lines.append(
        "- DAIS/FF: lig1 reuses the M4 pseudo-null pair and FF joins; the "
        "eight new probes have new t0a/t0b arms and FF joins.  lig8 has "
        "only the optional M4 `lig8_t0a` arm, so no lig8 FF join exists in "
        "this scope.")
    lines.append("")

    lines.append("## Grid build summary")
    lines.append("")
    lines.append(
        "| lig | source | frames | weights | shape | seconds | grid loop s "
        "| max RSS KiB | occupancy sum | grid SHA-256 (first 12) |")
    lines.append("|---|---|---|---:|---|---:|")
    for row in grid_rows:
        shape = "x".join(str(x) for x in row["grid_shape"])
        lines.append(
            f"| {row['lig']} | {row['source']} | {row['n_frames']} | "
            f"{row['n_weights']} | {shape} | "
            f"{_fmt(row['runtime_s'])} | {_fmt(row['grid_loop_s'])} | "
            f"{row['maxrss_kb']} | {_fmt(row['occupancy_sum'])} | "
            f"`{row['grid_sha256'][:12]}` |")
    lines.append("")
    lines.append(
        "Every row passed the D-12 check `n_frames == len(weights)` with "
        "`|sum(weights)-1| < 1e-6` (30,008 frames nominal; lig8 50,008).  "
        "Full grid provenance is in each probe's `params_pyhotspot.json`.")
    lines.append("")

    lines.append("## Per-probe raw clusters")
    lines.append("")
    lines.append(
        "| lig | raw clusters at locked threshold | per-probe hotspots | "
        "hotspot sizes (voxels) |")
    lines.append("|---|---:|---:|---|")
    for row in grid_rows:
        lines.append(
            f"| {row['lig']} | {row['n_raw_clusters']} | "
            f"{row['n_hotspots']} | {row['hotspot_sizes']} |")
    lines.append("")
    lines.append(
        f"Total raw per-probe clusters entering the merge: "
        f"**{merged_summary['n_raw_clusters_total']}**.")
    lines.append("")

    lines.append("## Merged BRD4 hotspot table")
    lines.append("")
    lines.append(
        "`adapted/out/pilot/fullset/hotspots.csv` (plus "
        "`hotspot_residues.csv`, `hotspot_voxels.npz`, `spot_probe.csv`, "
        "`spot_probe.toml`).  Probe membership is the set of probes whose "
        "raw clusters were unioned into the spot.")
    lines.append("")
    lines.append(
        "| spot | n_voxels | n_probes | probe membership | patch residues "
        "| centroid (x,y,z) |")
    lines.append("|---:|---:|---:|---|---:|")
    for row in merged:
        # ``hotspots.csv`` stores probe_types as a semicolon-delimited
        # string; split before counting/rendering (never iterate the
        # string character-by-character).
        probe_text = str(row["probe_types"])
        probes = [p for p in probe_text.split(";") if p]
        lines.append(
            f"| {row['spot_id']} | {row['n_voxels']} | "
            f"{len(probes)} | {';'.join(probes)} | "
            f"{row['patch_n_residues']} | "
            f"{row['centroid_x']:.4f}, {row['centroid_y']:.4f}, "
            f"{row['centroid_z']:.4f} |")
    lines.append("")

    lines.append("## Probe-membership breakdown")
    lines.append("")
    lines.append("| probes in spot | number of spots |")
    lines.append("|---:|---:|")
    hist = merged_summary["membership_histogram_n_probes_to_n_spots"]
    for n_probes in sorted(hist, key=lambda x: int(x)):
        lines.append(f"| {n_probes} | {hist[n_probes]} |")
    lines.append("")
    multi = merged_summary["spots_ge_2_probes"]
    lines.append(
        f"Spots with **>=2 probes: {len(multi)}** of "
        f"{merged_summary['n_merged_hotspots']}.")
    lines.append("")
    if multi:
        lines.append("| spot | n_voxels | n_probes | probe membership |")
        lines.append("|---:|---:|---:|---|")
        for row in multi:
            lines.append(
                f"| {row['spot_id']} | {row['n_voxels']} | "
                f"{row['n_probes']} | {row['probe_types']} |")
        lines.append("")

    lines.append("## FF join availability (all `run=machinery_null`)")
    lines.append("")
    lines.append(
        "Per-probe FF joins use that probe's own pre-merge hotspot residue "
        "table, exactly as in M4; they are not joins to the merged table.  "
        "The admitted pre-filter is primary (D-14); the unfiltered join is "
        "the sidecar.  Zero-count hotspots are retained with Count=Ave=Cor=0.")
    lines.append("")
    lines.append(
        "| lig | status | source | hotspots | scored | admitted | "
        "retained U/A | nonzero FF U/A | total Count U/A |")
    lines.append("|---|---|---|---:|---:|---:|---:|---:|---:|")
    for row in ff_rows:
        if row["status"] != "ok":
            lines.append(
                f"| {row['lig']} | {row['status']} | {row['source']} | "
                f"{row.get('n_hotspots', 'NA')} | NA | NA | NA | NA | NA |")
            continue
        lines.append(
            f"| {row['lig']} | ok | {row['source']} | "
            f"{row['n_hotspots']} | {row['n_scored']} | "
            f"{row['n_admitted']} | {row['n_retained_unfiltered']}/"
            f"{row['n_retained_admitted']} | "
            f"{row['n_nonzero_ff_unfiltered']}/"
            f"{row['n_nonzero_ff_admitted']} | "
            f"{row['total_count_unfiltered']}/"
            f"{row['total_count_admitted']} |")
    lines.append("")
    n_ok = sum(1 for row in ff_rows if row["status"] == "ok")
    lines.append(
        f"FF coverage: **{n_ok}/{len(ALL_LIGS)} probes** (lig1 M4 reuse + "
        f"{n_ok - 1} new fullset joins); lig8 is N/A, not zero.  "
        "Per-probe tables: `adapted/out/pilot/fullset/ligN/ff_admitted/` "
        "and `ff_unfiltered/`; lig1 tables remain under "
        "`adapted/out/pilot/lig1/`.")
    lines.append("")

    lines.append("## DAIS arm runtimes (machinery plumbing)")
    lines.append("")
    lines.append(
        "| lig | arm | status | frames | offset | C-alpha | anchors | "
        "PH features | PH wall s | arm wall s | workers |")
    lines.append("|---|---|---|---|---:|---:|---:|---:|---:|---:|")
    for row in dais_rows:
        if row["status"] != "ok":
            lines.append(
                f"| {row['lig']} | {row['system']} | {row['status']} | "
                "NA | NA | NA | NA | NA | NA | NA | NA |")
            continue
        lines.append(
            f"| {row['lig']} | {row['system']} | {row['status']} | "
            f"{row['n_frames']} | {row['frame_offset']} | {row['n_ca']} | "
            f"{row['n_anchor_series']} | {row['n_features']} | "
            f"{_fmt(row['ph_wall_seconds'])} | "
            f"{_fmt(row['arm_wall_seconds'])} | {row['ph_workers']} |")
    lines.append("")

    lines.append("## Viewer outputs and PyMOL check")
    lines.append("")
    lines.append(
        "- Merged: `adapted/out/pilot/fullset/fullset_out.pdb` + "
        "`fullset.pml` (protein scaffold from the M4 lig1 APOL output; "
        "STPs use merged spot ids).")
    lines.append(
        "- Per probe: `ligN_out.pdb`, `ligN.pml`, and `spots/spot*.pdb` "
        "under each probe's hotspot directory.")
    for row in viewer_checks:
        if row["lig"] in ("lig2", "fullset"):
            lines.append(
                f"- Pure command-language check `{row['path']}`: "
                f"**{'PASS' if row['pure_pml'] else 'FAIL'}** "
                "(no `python` lines).")
    lines.append(
        f"- All {len(viewer_checks)} .pml files (10 per-probe + fullset) "
        "were checked; every one is pure command language.")
    lines.append("")

    lines.append("## Runtimes")
    lines.append("")
    lines.append("| stage | seconds |")
    lines.append("|---|---:|")
    for key, value in runtimes.items():
        lines.append(f"| {key} | {_fmt(value)} |")
    lines.append("")

    lines.append("## Rerun-safe verification")
    lines.append("")
    if rerun_check is None:
        lines.append(
            "- Not present at report time.  Run `--verify-rerun lig2` then "
            "`--finalize`.")
    else:
        lines.append(
            f"- Probe: **{rerun_check['lig']}**; full grid rebuild: "
            f"**{rerun_check['n_frames']} frames**.")
        lines.append(
            f"- Source grid: `{rerun_check['source_grid']}`")
        lines.append(
            f"- Rebuild grid: `{rerun_check['rerun_grid']}`")
        lines.append(
            f"- SHA-256 source: `{rerun_check['source_sha256']}`")
        lines.append(
            f"- SHA-256 rebuild: `{rerun_check['rerun_sha256']}`")
        lines.append(
            f"- Byte-identical grid: **{rerun_check['identical']}** "
            f"(rebuild {rerun_check['wall_seconds']:.1f} s).")
    lines.append("")

    lines.append("## CLI/composition gaps (reported, not hacked)")
    lines.append("")
    for gap in gaps:
        lines.append(f"- **{gap['kind']}**: {gap['detail']}")
    lines.append("")
    lines.append(
        "No module source was edited.  `tmp/LFS-hrex/` remained read-only; "
        "fenced originals were untouched; no installs, deletions, or "
        "commits were made.")
    lines.append("")
    parent = os.path.dirname(os.path.abspath(path))
    os.makedirs(parent, exist_ok=True)
    with open(path, "w") as handle:
        handle.write("\n".join(lines))
    logger.info("Wrote fullset report to %s", path)
    return path


def _fmt(value):
    if value is None:
        return "NA"
    if isinstance(value, (float, np.floating)):
        return f"{float(value):.4g}"
    return str(value)


def merge_and_report():
    """Compose all-10 merge, viewer, report, and params (written last)."""
    os.makedirs(FULLSET_ROOT, exist_ok=True)
    setup_logging(os.path.join(FULLSET_ROOT, "fullset.log"), quiet=False)
    t0 = time.perf_counter()
    grid_rows = build_grid_summary()
    write_json(os.path.join(FULLSET_ROOT, "per_probe_summary.json"),
               grid_rows)
    merge = merge_all_probes()
    viewer = write_fullset_viewer(
        merge["merged"], merge["bundles"][ALL_LIGS[0]]["grid"])
    viewer_checks = collect_viewer_checks()
    ff_rows = collect_ff_summary()
    dais_rows = collect_dais_summary()
    rerun_path = os.path.join(FULLSET_ROOT, "rerun_check.json")
    rerun_check = read_json(rerun_path) if os.path.exists(rerun_path) else None
    gaps = composition_gaps(grid_rows, merge["summary"])
    runtimes = {
        "merge_and_patch": merge["runtime_s"],
        "grid_sum_all_10": sum(
            float(row["runtime_s"] or 0.0) for row in grid_rows),
        "dais_arm_sum_new": sum(
            float(row.get("arm_wall_seconds") or 0.0)
            for row in dais_rows
            if row["status"] == "ok" and row.get("source") == "fullset"),
        "ff_scoring_sum_new": sum(
            float(read_json(os.path.join(
                FULLSET_ROOT, lig, "ff_admitted",
                "params_pyffscore.json")).get("runtime_s", 0.0))
            + float(read_json(os.path.join(
                FULLSET_ROOT, lig, "ff_unfiltered",
                "params_pyffscore.json")).get("runtime_s", 0.0))
            for lig in NEW_LIGS),
        "merge_report_stage": time.perf_counter() - t0,
    }
    report_path = os.path.join(FULLSET_ROOT, "fullset_report.md")
    render_report(
        report_path, grid_rows, merge["tables"]["hotspots"],
        merge["summary"], ff_rows, dais_rows, viewer_checks, rerun_check,
        runtimes, gaps)

    input_paths = {}
    for lig in ALL_LIGS:
        inputs = lig_inputs(lig)
        input_paths[f"{lig}_topology"] = inputs["top"]
        input_paths[f"{lig}_trajectory"] = inputs["trj"]
        input_paths[f"{lig}_weights"] = inputs["weights"]
    params = base_run_params(
        stage="fullset-extension",
        input_paths=input_paths,
        output_dir=FULLSET_ROOT,
        constants_dict={
            "OCC_THRESHOLD_LFS": constants.OCC_THRESHOLD_LFS,
            "MERGE_OVERLAP_FRACTION": constants.MERGE_OVERLAP_FRACTION,
            "VOXEL_ADMITTANCE_RADIUS_A":
                constants.VOXEL_ADMITTANCE_RADIUS_A,
            "PATCH_RESIDUE_RADIUS_A": constants.PATCH_RESIDUE_RADIUS_A,
            "DBSCAN_EPS_A": constants.DBSCAN_EPS_A,
            "DBSCAN_MIN_SAMPLES": constants.DBSCAN_MIN_SAMPLES,
            "N_ARM_FRAMES": constants.N_ARM_FRAMES,
            "ID_RETENTION_MIN": constants.ID_RETENTION_MIN,
            "ADMIT_GATE": constants.ADMIT_GATE,
            "RUN_LABEL": RUN_LABEL,
        },
        extra={
            "task": "M4 checkpoint D-14(i): fullset extension",
            "label": MACHINERY_LABEL,
            "probes": list(ALL_LIGS),
            "excluded": ["ligMQO (D-1)"],
            "new_probes": list(NEW_LIGS),
            "m4_reuse": {
                "lig1_hotspot": EXISTING_HOTSPOT_DIRS["lig1"],
                "lig8_hotspot": EXISTING_HOTSPOT_DIRS["lig8"],
                "lig1_dais_pair": EXISTING_DAIS["lig1_null"],
                "lig1_ff": M4_LIG1_FF,
                "lig8_t0a": EXISTING_DAIS["lig8_t0a"],
            },
            "frame_weight_checks": {
                row["lig"]: row["frame_weight_assert"]
                for row in grid_rows},
            "grid_summary": grid_rows,
            "raw_cluster_counts": merge["summary"]["raw_counts_by_probe"],
            "merged": merge["summary"],
            "ff_summary": ff_rows,
            "dais_summary": dais_rows,
            "viewer": viewer,
            "viewer_checks": viewer_checks,
            "rerun_check": rerun_check,
            "runtimes_s": runtimes,
            "gaps": gaps,
            "outputs": {
                "report": report_path,
                "hotspots_csv": os.path.join(
                    FULLSET_ROOT, "hotspots.csv"),
                "hotspot_residues_csv": os.path.join(
                    FULLSET_ROOT, "hotspot_residues.csv"),
                "hotspot_voxels_npz": os.path.join(
                    FULLSET_ROOT, "hotspot_voxels.npz"),
                "spot_probe_csv": os.path.join(
                    FULLSET_ROOT, "spot_probe.csv"),
                "spot_probe_toml": os.path.join(
                    FULLSET_ROOT, "spot_probe.toml"),
                "fullset_pdb": viewer["pdb"],
                "fullset_pml": viewer["pml"],
                "ff_join_summary": os.path.join(
                    FULLSET_ROOT, "ff_join_summary.csv"),
                "dais_arm_summary": os.path.join(
                    FULLSET_ROOT, "dais_arm_summary.csv"),
                "merged_membership": os.path.join(
                    FULLSET_ROOT, "merged_membership.csv"),
            },
            "caveats": [
                "D-2: all ID/FF outputs are machinery_null pseudo-null; no "
                "water control and no t1 repeat exist.",
                "M2 short tracks (median length 1 on lig1) make ID/FF "
                "sparse; no matcher change was made.",
                "Ave.Score is the unweighted per-residue mean (M3 plan "
                "text); the original R is Count-weighted.",
                "Merged hotspot tables are analysis outputs, not biological "
                "validation.",
                "lig8 FF is not available: only one M4 arm exists; no "
                "lig8_t0b was created.",
            ],
        },
    )
    params_path = os.path.join(FULLSET_ROOT, "params_fullset.json")
    write_params_json(params_path, params)
    logger.info(
        "Fullset finalize complete in %.1f s: %d merged hotspots -> %s",
        time.perf_counter() - t0, len(merge["merged"]), FULLSET_ROOT)
    return {"report": report_path, "params": params_path,
            "merged_summary": merge["summary"],
            "ff_summary": ff_rows, "grid_summary": grid_rows}


def verify_rerun(lig):
    """Independent full-grid rebuild for one new probe; compare DX SHA."""
    from adapted.pyhotspot.run import run_mode_a

    if lig not in NEW_LIGS:
        raise ValueError(
            f"--verify-rerun is restricted to new probes {NEW_LIGS}; "
            "lig1/lig8 are M4-reuse inputs and must not be rebuilt")
    source = grid_path(lig)
    if not os.path.exists(source):
        raise FileNotFoundError(
            f"{lig}: source grid missing; run --all/--grids-only first")
    outdir = os.path.join(FULLSET_ROOT, "rerun_check", lig)
    inputs = lig_inputs(lig)
    t0 = time.perf_counter()
    run_mode_a(argparse.Namespace(
        top=inputs["top"], trj=inputs["trj"],
        weights=inputs["weights"], probe_name=lig, probe_resname=None,
        start=None, stop=None, stride=None,
        exposure_frames=constants.EXPOSURE_N_FRAMES,
        occ_threshold=float(constants.OCC_THRESHOLD_LFS),
        sweep_candidates=12, no_pbc=False, out=outdir, quiet=False))
    wall = time.perf_counter() - t0
    rerun_grid = os.path.join(outdir, "grids", f"{lig}_OCC.dx")
    source_sha = sha256_file(source)
    rerun_sha = sha256_file(rerun_grid)
    params = read_json(os.path.join(outdir, "params_pyhotspot.json"))
    result = {
        "lig": lig,
        "n_frames": params.get("n_frames_full"),
        "source_grid": source,
        "rerun_grid": rerun_grid,
        "source_sha256": source_sha,
        "rerun_sha256": rerun_sha,
        "identical": bool(source_sha == rerun_sha),
        "wall_seconds": wall,
        "threshold": constants.OCC_THRESHOLD_LFS,
        "note": ("Independent second invocation; full frame selection, "
                 "same module path and locked threshold.  Only the DX grid "
                 "SHA is compared; params/timings are expected to differ."),
    }
    write_json(os.path.join(FULLSET_ROOT, "rerun_check.json"), result)
    if not result["identical"]:
        raise AssertionError(
            f"{lig}: rerun grid SHA differs: {source_sha} vs {rerun_sha}")
    print(f"RERUN CHECK {lig}: identical={result['identical']} "
          f"sha256={rerun_sha} ({wall:.1f} s)")
    return result


def build_parser():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument(
        "--all", action="store_true",
        help="build/reuse new grids + DAIS/FF, then merge/report all 10")
    mode.add_argument(
        "--grids-only", action="store_true",
        help="only build/reuse selected new mode-A grids")
    mode.add_argument(
        "--dais-only", action="store_true",
        help="only run/reuse DAIS arms + FF for selected new probes")
    mode.add_argument(
        "--finalize", action="store_true",
        help="re-compose merge/report/params from existing artifacts")
    mode.add_argument(
        "--verify-rerun", metavar="LIG",
        help="independent full-grid rebuild + SHA check for one new probe")
    parser.add_argument(
        "--ligs", nargs="+", default=list(NEW_LIGS),
        help="new probes for --all/--grids-only/--dais-only "
             f"(default: {' '.join(NEW_LIGS)})")
    parser.add_argument(
        "--force", action="store_true",
        help="rebuild new grids/arms even if complete outputs exist")
    return parser


def main(argv=None):
    args = build_parser().parse_args(argv)
    if args.verify_rerun:
        return verify_rerun(args.verify_rerun)
    unknown = [lig for lig in args.ligs if lig not in NEW_LIGS]
    if unknown:
        raise SystemExit(
            f"--ligs accepts new probes only {NEW_LIGS}; got {unknown}")
    if args.grids_only:
        results = {}
        for lig in args.ligs:
            result = ensure_new_grid(lig, force=args.force)
            results[lig] = result
            print(f"{lig}: {result['action']}; "
                  f"{result['params']['hotspots']['n_raw_clusters']} raw "
                  f"clusters -> {hotspot_dir(lig)}")
        return results
    if args.dais_only:
        results = {}
        for lig in args.ligs:
            results[lig] = run_dais_ff_for_new_lig(
                lig, force=args.force)
            print(f"{lig}: DAIS/FF complete -> "
                  f"{os.path.join(FULLSET_ROOT, lig)}")
        return results
    if args.finalize:
        return merge_and_report()
    if args.all:
        t0 = time.perf_counter()
        grid_results = {}
        for lig in args.ligs:
            grid_results[lig] = ensure_new_grid(lig, force=args.force)
        dais_results = {}
        for lig in args.ligs:
            dais_results[lig] = run_dais_ff_for_new_lig(
                lig, force=args.force)
        result = merge_and_report()
        print(
            f"FULLSET COMPLETE: {result['merged_summary']['n_merged_hotspots']} "
            f"merged hotspots across {len(ALL_LIGS)} probes; "
            f"{result['merged_summary']['n_spots_ge_2_probes']} spots with "
            f">=2 probes; report {result['report']} "
            f"({time.perf_counter() - t0:.1f} s total)")
        return {"grids": grid_results, "dais": dais_results,
                "merge": result}
    raise SystemExit("select a mode")


if __name__ == "__main__":
    main()