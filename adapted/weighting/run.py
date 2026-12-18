"""M5 weighted-arm orchestration: lig1 + lig8 (pure composition).

``adapted/pydais/run.py`` is NOT edited.  The M2 library functions are
composed here to build two WHAM-weighted pseudo-null arms per ligand:

* ``w0a``: equal-cumulative-weight stratified picks (phase 0);
* ``w0b``: complement-phase picks (strata shifted by half a stride),
  with a hard ``w0a & w0b == empty`` guarantee.

Pipeline per arm: C-alpha extraction (``ca_frames``) -> persistence
(``ph_gudhi``) -> tracking (``track``) -> pairing (``pair``) -> ID scores
(``idscore``) -> admitted pre-filter (M4 semantics) -> acceptance-weighted
FF (``weighted_ff``).  All artifacts live under
``adapted/out/weighting/``; the run label is ``machinery_null_weighted``
because no water controls exist (variant comparison, NOT method
validation).
"""

import argparse
import json
import logging
import os
import time

import numpy as np
import pandas as pd

from adapted.common import io, provenance
from adapted.common.constants import (
    ID_RETENTION_MIN,
    MULTIRUN_SD_DROP,
    N_ARM_FRAMES,
)
from adapted.common.weights import load_weights, subset_weights
from adapted.pydais import ca_frames, idscore, pair as pair_mod
from adapted.pydais import ph_gudhi, residues as residues_mod, track
from adapted.pyffscore.join import build_residue_table, per_residue_stats
from adapted.pyffscore.scores import (
    compute_ff_scores,
    read_hotspot_residues,
    write_ff_scores,
)
from adapted.weighting import subsample
from adapted.weighting.weighted_ff import (
    RUN_LABEL,
    ffScoresWeighted,
    write_ff_scores_weighted,
    write_weighted_multirun_csv,
)

logger = logging.getLogger(__name__)

LIGANDS = ("lig1", "lig8")
DATA_ROOT = os.path.join("tmp", "LFS-hrex")
OUT_ROOT = os.path.join("adapted", "out", "weighting")
UNIFORM_RUN_LABEL = "machinery_null_uniform_same_picks"
MACHINERY_LABEL = (
    "MACHINERY / VARIANT COMPARISON -- weighted extension (D-5); "
    "NOT method validation (no water control, no t1 repeat)")


def data_paths(lig):
    """Topology, trajectory and WHAM weights for one ligand."""
    base = os.path.join(DATA_ROOT, lig)
    return {
        "top": os.path.join(base, "v1.pdb"),
        "trj": os.path.join(base, "v1.xtc"),
        "weights": os.path.join(base, "weights.xvg"),
    }


def trajectory_n_frames(top, trj):
    """Data-derived trajectory length (D-12; never hardcoded)."""
    import MDAnalysis as mda

    universe = mda.Universe(top, trj)
    return int(len(universe.trajectory))


def arm_paths(out_root, system):
    """Mirror pydais ``_arm_paths`` so pydais loaders work unchanged."""
    out_dir = os.path.join(out_root, system)
    return {
        "out_dir": out_dir,
        "frames": os.path.join(out_dir, "dais_frames", f"{system}.npz"),
        "features_csv": os.path.join(out_dir, "dais_features.csv"),
        "feature_atoms": os.path.join(out_dir, "feature_atoms.npz"),
        "series": os.path.join(out_dir, "dais_series.npz"),
        "params": os.path.join(out_dir, "params_pydais.json"),
        "log": os.path.join(out_dir, "pydais.log"),
    }


def pair_paths(out_root, lig):
    out_dir = os.path.join(out_root, f"{lig}_w0_pair")
    return {
        "out_dir": out_dir,
        "pairs": os.path.join(out_dir, "dais_pairs.csv"),
        "id_features": os.path.join(out_dir, "id_features.csv"),
        "id_residues": os.path.join(out_dir, "id_residues.csv"),
        "id_series": os.path.join(out_dir, "id_series.npz"),
        "report": os.path.join(out_dir, "pair_report.json"),
        "params": os.path.join(out_dir, "params_pydais.json"),
        "log": os.path.join(out_dir, "pydais_pair.log"),
        "admitted_dir": os.path.join(out_dir, "dais_admitted"),
    }


def hotspot_residues_path(lig):
    """Resolve per-ligand hotspot residues (M4 layout)."""
    candidates = [
        os.path.join("adapted", "out", "hotspot", lig,
                     "hotspot_residues.csv"),
        os.path.join("adapted", "out", "pilot", lig, "hotspot",
                     "hotspot_residues.csv"),
    ]
    if lig == "lig1":
        candidates.append(os.path.join(
            "adapted", "out", "pilot", "fullset", "hotspot_residues.csv"))
    for path in candidates:
        if os.path.exists(path):
            return path
    raise FileNotFoundError(
        f"no hotspot_residues.csv for {lig}; tried {candidates}")


def existing_uniform_ff_path(lig):
    """Existing M4 uniform FF table, if this ligand has one."""
    candidates = [
        os.path.join("adapted", "out", "pilot", lig, "ff_scores.csv"),
        os.path.join("adapted", "out", "pilot", "fullset", lig,
                     "ff_scores.csv"),
    ]
    for path in candidates:
        if os.path.exists(path):
            return path
    return None


def existing_uniform_pair_report(lig):
    """Existing M2/M4 uniform pseudo-null pair report, if available."""
    candidates = [
        os.path.join("adapted", "out", "dais", f"{lig}_null",
                     "pair_report.json"),
        os.path.join("adapted", "out", "pilot", "fullset", lig,
                     "dais_pair", "pair_report.json"),
    ]
    for path in candidates:
        if os.path.exists(path):
            return path
    return None


def existing_uniform_unfiltered_ff_path(lig):
    """Existing M4 unfiltered FF sidecar, if this ligand has one."""
    candidates = [
        os.path.join("adapted", "out", "pilot", lig,
                     "ff_scores_unfiltered.csv"),
        os.path.join("adapted", "out", "pilot", "fullset", lig,
                     "ff_scores_unfiltered.csv"),
    ]
    for path in candidates:
        if os.path.exists(path):
            return path
    return None


def run_weighted_arm(lig, arm, frame_indices, out_root=OUT_ROOT,
                     n_workers=None, quiet=False):
    """Extraction -> PH -> tracking for one weighted arm."""
    paths_data = data_paths(lig)
    system = f"{lig}_{arm}"
    paths = arm_paths(out_root, system)
    os.makedirs(paths["out_dir"], exist_ok=True)
    provenance.setup_logging(paths["log"], quiet=quiet)
    t_start = time.perf_counter()

    extraction = ca_frames.extract_ca_frames(
        top=paths_data["top"], trj=paths_data["trj"],
        out_path=paths["frames"], system=system,
        frame_indices=np.asarray(frame_indices, dtype=np.int64))
    coords = extraction["coords"]

    ph_stats = ph_gudhi.run_persistence(
        coords, paths["features_csv"], paths["feature_atoms"],
        system=system, n_workers=n_workers)
    features = ph_gudhi.read_feature_store(paths["feature_atoms"])
    grouped = ph_gudhi.group_features_by_frame(
        features, n_frames=len(coords))
    series = track.track_system(grouped)
    track.save_series(paths["series"], system, series,
                      n_frames=len(coords),
                      frame_indices=extraction["frame_indices"])
    wall = time.perf_counter() - t_start

    # M5-PLAN Task 1: store ESS per arm in provenance.
    arm_weights = load_weights(paths_data["weights"],
                               extraction["n_frames_total"])
    ess_full = subsample.ess(arm_weights)
    ess_picked = subsample.ess(arm_weights[extraction["frame_indices"]])
    ess_info = {
        "ess_full_stream": ess_full,
        "ess_picked_subset": ess_picked,
        "n_frames_full": int(extraction["n_frames_total"]),
        "n_frames_picked": int(len(extraction["frame_indices"])),
        "weight_mass_picked": float(
            arm_weights[extraction["frame_indices"]].sum()),
    }

    params = provenance.base_run_params(
        stage="weighting_arm",
        input_paths={
            "top": paths_data["top"],
            "trj": paths_data["trj"],
            "weights": paths_data["weights"],
        },
        output_dir=paths["out_dir"],
        constants_dict={
            "N_ARM_FRAMES": int(N_ARM_FRAMES),
            "ID_RETENTION_MIN": float(ID_RETENTION_MIN),
            "MULTIRUN_SD_DROP": float(MULTIRUN_SD_DROP),
        },
        extra={
            "system": system,
            "ligand": lig,
            "arm": arm,
            "variant": RUN_LABEL,
            "subsample_mode": "weighted",
            "subsample_module": "adapted.weighting.subsample",
            "n_frames": int(len(coords)),
            "n_frames_total": int(extraction["n_frames_total"]),
            "n_ca": int(coords.shape[1]),
            "frame_indices": [int(i) for i in
                              extraction["frame_indices"]],
            "n_anchor_series": int(len(series)),
            "n_features": int(ph_stats["n_features"]),
            "ess": ess_info,
            "ph": ph_stats,
            "wall_seconds": float(wall),
            "label": MACHINERY_LABEL,
        },
    )
    provenance.write_params_json(paths["params"], params)
    logger.info("weighted arm %s done in %.2f s -> %s", system, wall,
                paths["out_dir"])
    return {"system": system, "paths": paths, "params": params,
            "series": series, "extraction": extraction,
            "wall_seconds": wall}


def _feature_atom_map(feature_atoms_path):
    features = ph_gudhi.read_feature_store(feature_atoms_path)
    return {(int(f.frame_t), int(f.feature_id)): tuple(int(a)
            for a in f.atoms) for f in features}


def _series_residue_sets(series_entry, atom_map, resids):
    """Per-tracked-frame participating residue sets for one series."""
    resid_vector = np.asarray(resids, dtype=np.int64)
    sets = []
    for frame_t, feature_id in zip(series_entry["frame_t"],
                                   series_entry["feature_id"]):
        atoms = atom_map.get((int(frame_t), int(feature_id)), ())
        if not atoms:
            sets.append(set())
            continue
        idx = np.asarray(atoms, dtype=np.int64)
        if idx.min() < 0 or idx.max() >= resid_vector.size:
            raise ValueError(
                f"feature atoms [{idx.min()}, {idx.max()}] outside resid "
                f"vector of length {resid_vector.size}")
        sets.append({int(r) for r in np.unique(resid_vector[idx])})
    return sets


def compute_hit_weights(pairs, id_residue_rows, case_atom_map,
                        control_atom_map, resids, case_picks,
                        control_picks, weights):
    """Attach ``w_h`` to every retained ``(pair_id, resid)`` hit.

    ``w_h`` is the mean WHAM weight of the arm frames whose participating
    C-alpha set (from the PH/tracking atom sets) includes the residue.
    The case arm is used; residues present only through the control
    anchor fall back to the control arm's weighted frames.  Returns
    ``(hit_weights, info)`` with ``hit_weights[(pair_id, resid)] = w_h``.
    """
    weights = np.asarray(weights, dtype=np.float64)
    case_picks = np.asarray(case_picks, dtype=np.int64)
    control_picks = np.asarray(control_picks, dtype=np.int64)
    case_frame_w = weights[case_picks]
    control_frame_w = weights[control_picks]
    pair_by_id = {int(p.pair_id): p for p in pairs}
    cache = {}
    hit_weights = {}
    n_case = n_control = n_fallback = 0

    for row in id_residue_rows:
        pair_id = int(row["pair_id"])
        resid = int(row["resid"])
        key = (pair_id, resid)
        if key in hit_weights:
            continue
        if pair_id not in pair_by_id:
            raise KeyError(f"id_residues pair_id {pair_id} has no pair")
        if pair_id not in cache:
            pair = pair_by_id[pair_id]
            case_sets = _series_residue_sets(
                pair.case_series, case_atom_map, resids)
            control_sets = []
            if pair.control_series is not None:
                control_sets = _series_residue_sets(
                    pair.control_series, control_atom_map, resids)
            cache[pair_id] = (case_sets, control_sets)
        case_sets, control_sets = cache[pair_id]

        case_values = [float(case_frame_w[i])
                       for i, residues in enumerate(case_sets)
                       if resid in residues]
        if case_values:
            hit_weights[key] = float(np.mean(case_values))
            n_case += 1
            continue
        control_values = [float(control_frame_w[i])
                          for i, residues in enumerate(control_sets)
                          if resid in residues]
        if control_values:
            hit_weights[key] = float(np.mean(control_values))
            n_control += 1
            continue
        # Defensive: anchor-derived residue should occur in frame 1 of one
        # arm.  Never emit a zero/NaN weight silently.
        hit_weights[key] = float(np.mean(case_frame_w))
        n_fallback += 1
        logger.warning("hit weight fallback for pair %d resid %d: residue "
                       "absent from all tracked participating sets; using "
                       "mean case-arm weight", pair_id, resid)

    info = {
        "n_hits": len(hit_weights),
        "n_case_arm": int(n_case),
        "n_control_arm_fallback": int(n_control),
        "n_mean_weight_fallback": int(n_fallback),
        "definition": (
            "w_h = mean WHAM weight of arm frames whose participating "
            "C-alpha set includes the residue (case arm; control-arm "
            "fallback for control-only anchor residues)"),
    }
    logger.info("hit weights: %d hits (%d case, %d control fallback, "
                "%d mean-weight fallback)", len(hit_weights), n_case,
                n_control, n_fallback)
    return hit_weights, info


def filter_admitted(id_features_path, id_residues_path, outdir):
    """M4-semantics admitted pre-filter (id_residues by the same keys)."""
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
        "label": MACHINERY_LABEL,
        "filter": "admitted == True on id_features; id_residues restricted "
                  "to the same (case, pair_id) keys",
        "source_id_features": id_features_path,
        "source_id_residues": id_residues_path,
        "n_id_features_before": len(features),
        "n_id_features_after": len(admitted),
        "n_id_residues_before": len(residue_rows),
        "n_id_residues_after": len(filtered_residues),
        "admitted_pair_ids": sorted(row["pair_id"] for row in admitted),
        "id_features_csv": features_out,
        "id_residues_csv": residues_out,
    }
    report_path = os.path.join(outdir, "admitted_filter_report.json")
    with open(report_path, "w") as handle:
        json.dump(report, handle, indent=2, sort_keys=True)
        handle.write("\n")
    logger.info("admitted pre-filter: id_features %d -> %d; id_residues "
                "%d -> %d", len(features), len(admitted),
                len(residue_rows), len(filtered_residues))
    return report


def run_weighted_pair(lig, out_root=OUT_ROOT, quiet=False):
    """Pair w0a/w0b, score IDs and write the admitted copies."""
    case_system = f"{lig}_w0a"
    control_system = f"{lig}_w0b"
    paths = pair_paths(out_root, lig)
    os.makedirs(paths["out_dir"], exist_ok=True)
    provenance.setup_logging(paths["log"], quiet=quiet)
    t_start = time.perf_counter()

    case_paths = arm_paths(out_root, case_system)
    ctrl_paths = arm_paths(out_root, control_system)
    case_frames = ca_frames.load_ca_frames(case_paths["frames"])
    ctrl_frames = ca_frames.load_ca_frames(ctrl_paths["frames"])
    case_series_data = track.load_series(case_paths["series"])
    ctrl_series_data = track.load_series(ctrl_paths["series"])
    if not np.array_equal(case_frames["resids"], ctrl_frames["resids"]):
        raise ValueError(f"{lig}: case/control resid vectors differ (D-12)")

    pairs = pair_mod.pair_systems(
        case_system, control_system,
        case_series_data["series"], ctrl_series_data["series"])
    scores, skipped = idscore.score_pairs(
        pairs, n_frames=case_series_data["n_frames"])
    pair_mod.write_pairs_csv(paths["pairs"], pairs)
    id_paths = idscore.write_id_outputs(paths["out_dir"], scores, skipped)
    residues_mod.write_id_residues(
        paths["id_residues"], pairs, case_frames["resids"], mode="union")

    summary = idscore.distribution_summary(scores)
    n_matched = sum(1 for p in pairs if p.matched)
    summary.update({
        "case": case_system,
        "control": control_system,
        "n_case_anchors": len(pairs),
        "n_matched": int(n_matched),
        "n_unmatched_novel": int(len(pairs) - n_matched),
        "n_scored": len(scores),
        "n_skipped": len(skipped),
        "skipped": skipped,
        "pseudo_null": True,
        "variant": RUN_LABEL,
        "label": MACHINERY_LABEL,
    })
    with open(paths["report"], "w") as handle:
        json.dump(summary, handle, indent=2, sort_keys=True)
        handle.write("\n")

    admitted_report = filter_admitted(
        paths["id_features"], paths["id_residues"],
        paths["admitted_dir"])
    wall = time.perf_counter() - t_start

    params = provenance.base_run_params(
        stage="weighting_pair",
        input_paths={
            "case_arm": case_paths["out_dir"],
            "control_arm": ctrl_paths["out_dir"],
        },
        output_dir=paths["out_dir"],
        constants_dict={
            "ID_RETENTION_MIN": float(ID_RETENTION_MIN),
            "ADMIT_GATE": 0.05,
        },
        extra={
            "case": case_system,
            "control": control_system,
            "variant": RUN_LABEL,
            "label": MACHINERY_LABEL,
            "pseudo_null": True,
            "n_pairs": len(pairs),
            "n_matched": int(n_matched),
            "n_scored": len(scores),
            "n_admitted": int(summary["n_admitted"]),
            "n_skipped": len(skipped),
            "distribution": summary,
            "admitted_filter": admitted_report,
            "wall_seconds": float(wall),
        },
    )
    provenance.write_params_json(paths["params"], params)
    logger.info("weighted pair %s vs %s done in %.2f s -> %s",
                case_system, control_system, wall, paths["out_dir"])
    return {"paths": paths, "pairs": pairs, "scores": scores,
            "skipped": skipped, "summary": summary,
            "admitted": admitted_report, "params": params}


def run_weighted_ff(lig, weights, case_picks, control_picks,
                    out_root=OUT_ROOT, pair_result=None, quiet=False):
    """Admitted retained hits -> acceptance-weighted FF for one ligand."""
    paths = pair_paths(out_root, lig)
    lig_out = os.path.join(out_root, lig)
    os.makedirs(lig_out, exist_ok=True)
    log_path = os.path.join(lig_out, "weighted_ff.log")
    provenance.setup_logging(log_path, quiet=quiet)

    if pair_result is None:
        case_paths = arm_paths(out_root, f"{lig}_w0a")
        ctrl_paths = arm_paths(out_root, f"{lig}_w0b")
        case_series = track.load_series(case_paths["series"])
        ctrl_series = track.load_series(ctrl_paths["series"])
        pairs = pair_mod.pair_systems(
            f"{lig}_w0a", f"{lig}_w0b",
            case_series["series"], ctrl_series["series"])
    else:
        pairs = pair_result["pairs"]
        case_paths = arm_paths(out_root, f"{lig}_w0a")
        ctrl_paths = arm_paths(out_root, f"{lig}_w0b")

    case_frames = ca_frames.load_ca_frames(case_paths["frames"])
    case_atom_map = _feature_atom_map(case_paths["feature_atoms"])
    control_atom_map = _feature_atom_map(ctrl_paths["feature_atoms"])

    admitted_features = os.path.join(paths["admitted_dir"],
                                    "id_features.csv")
    admitted_residues = os.path.join(paths["admitted_dir"],
                                     "id_residues.csv")
    residue_stats, retained, expanded = build_residue_table(
        admitted_features, admitted_residues, id_min=ID_RETENTION_MIN)

    # Hit weights are computed once for the full (unfiltered) residue
    # handoff and reused by the admitted subset.
    full_id_residue_rows = io.read_table(paths["id_residues"],
                                         "id_residues")
    hit_weights, hit_info = compute_hit_weights(
        pairs, full_id_residue_rows, case_atom_map, control_atom_map,
        case_frames["resids"], case_picks, control_picks, weights)

    def _hits_from(expanded_frame):
        if expanded_frame.empty:
            return pd.DataFrame({
                "resid": pd.Series(dtype="int64"),
                "abs_id": pd.Series(dtype="float64"),
                "hit_weight": pd.Series(dtype="float64"),
            })
        frame = expanded_frame[["resid", "abs_id"]].copy()
        keys = list(zip(expanded_frame["pair_id"].astype(int),
                        expanded_frame["resid"].astype(int)))
        frame["hit_weight"] = [hit_weights[(int(p), int(r))]
                               for p, r in keys]
        return frame.reset_index(drop=True)

    hits = _hits_from(expanded)
    hotspot_csv = hotspot_residues_path(lig)
    hotspot_residues = read_hotspot_residues(hotspot_csv)
    weighted = ffScoresWeighted(
        hotspot_residues, residue_stats, hits, run=RUN_LABEL)
    weighted_path = os.path.join(lig_out, "ff_scores_weighted.csv")
    write_ff_scores_weighted(weighted_path, weighted)

    # Same-picks uniform baseline: exact M3 numbers, separate file, never
    # overwrites the weighted output.
    uniform = compute_ff_scores(
        residue_stats, hotspot_residues, run=UNIFORM_RUN_LABEL)
    uniform_path = os.path.join(lig_out, "ff_scores_uniform.csv")
    write_ff_scores(uniform_path, uniform)

    # M4-style unfiltered sidecar: exercises the weighted formula on all
    # retained hits (the admitted-only primary can be empty when high-|ID|
    # features fail the first-grid-value admission gate).
    full_stats, full_retained, full_expanded = build_residue_table(
        paths["id_features"], paths["id_residues"],
        id_min=ID_RETENTION_MIN)
    full_hits = _hits_from(full_expanded)
    weighted_unfiltered = ffScoresWeighted(
        hotspot_residues, full_stats, full_hits, run=RUN_LABEL)
    weighted_unfiltered_path = os.path.join(
        lig_out, "ff_scores_weighted_unfiltered.csv")
    write_ff_scores_weighted(weighted_unfiltered_path,
                             weighted_unfiltered)
    uniform_unfiltered = compute_ff_scores(
        full_stats, hotspot_residues, run=UNIFORM_RUN_LABEL)
    uniform_unfiltered_path = os.path.join(
        lig_out, "ff_scores_uniform_unfiltered.csv")
    write_ff_scores(uniform_unfiltered_path, uniform_unfiltered)

    # Schema-valid hand-offs so the unchanged M3 multi-run rule can consume
    # either variant (score column parameterized; Tot.Count comparable).
    multirun_weighted_path = os.path.join(
        lig_out, "ff_scores_weighted_for_multirun.csv")
    write_weighted_multirun_csv(multirun_weighted_path, weighted, uniform)
    multirun_weighted_unf_path = os.path.join(
        lig_out, "ff_scores_weighted_unfiltered_for_multirun.csv")
    write_weighted_multirun_csv(multirun_weighted_unf_path,
                                weighted_unfiltered, uniform_unfiltered)

    params = provenance.base_run_params(
        stage="weighting_ff",
        input_paths={
            "id_features_csv": admitted_features,
            "id_residues_csv": admitted_residues,
            "hotspot_residues_csv": hotspot_csv,
            "weights": data_paths(lig)["weights"],
        },
        output_dir=lig_out,
        constants_dict={
            "ID_RETENTION_MIN": float(ID_RETENTION_MIN),
            "MULTIRUN_SD_DROP": float(MULTIRUN_SD_DROP),
        },
        extra={
            "ligand": lig,
            "variant": RUN_LABEL,
            "label": MACHINERY_LABEL,
            "run": RUN_LABEL,
            "n_retained_feature_rows": int(len(retained)),
            "n_feature_residue_incidences": int(len(expanded)),
            "n_residues_with_retained_features": int(len(residue_stats)),
            "n_retained_feature_rows_unfiltered": int(len(full_retained)),
            "n_feature_residue_incidences_unfiltered": int(
                len(full_expanded)),
            "hit_weights": hit_info,
            "n_hotspots": int(len(weighted)),
            "outputs": {
                "ff_scores_weighted_csv": "ff_scores_weighted.csv",
                "ff_scores_uniform_csv": "ff_scores_uniform.csv",
                "ff_scores_weighted_unfiltered_csv":
                    "ff_scores_weighted_unfiltered.csv",
                "ff_scores_uniform_unfiltered_csv":
                    "ff_scores_uniform_unfiltered.csv",
                "ff_scores_weighted_for_multirun_csv":
                    "ff_scores_weighted_for_multirun.csv",
                "ff_scores_weighted_unfiltered_for_multirun_csv":
                    "ff_scores_weighted_unfiltered_for_multirun.csv",
            },
            "uniform_baseline": (
                "same weighted-arm picks with equal hit weights; the "
                "published-method mirror is the existing M4 t0a/t0b FF "
                "table where available"),
            "sidecar_note": (
                "unfiltered = M4-style sidecar (no admitted pre-filter); "
                "primary weighted FF uses admitted=true copies exactly "
                "like M4"),
        },
    )
    provenance.write_params_json(
        os.path.join(lig_out, "params_weighting_ff.json"), params)
    logger.info("weighted FF %s: %d hotspots -> %s (unfiltered sidecar %s)",
                lig, len(weighted), weighted_path,
                weighted_unfiltered_path)
    return {"weighted": weighted, "uniform": uniform,
            "weighted_path": weighted_path, "uniform_path": uniform_path,
            "weighted_unfiltered": weighted_unfiltered,
            "uniform_unfiltered": uniform_unfiltered,
            "weighted_unfiltered_path": weighted_unfiltered_path,
            "uniform_unfiltered_path": uniform_unfiltered_path,
            "multirun_weighted_path": multirun_weighted_path,
            "multirun_weighted_unfiltered_path":
                multirun_weighted_unf_path,
            "hit_info": hit_info, "params": params}


def compute_picks(lig, n_picks=N_ARM_FRAMES):
    """Load weights, assert frame count/normalization, build both arms."""
    paths = data_paths(lig)
    n_frames = trajectory_n_frames(paths["top"], paths["trj"])
    weights = load_weights(paths["weights"], n_frames)
    if len(weights) != n_frames:
        raise ValueError(
            f"{lig}: n_frames={n_frames} != len(weights)={len(weights)}")
    if abs(float(weights.sum()) - 1.0) >= 1.0e-6:
        raise ValueError(f"{lig}: weights do not sum to 1")
    picks_a = subsample.pick_weighted_frames(weights, n_picks, phase=0.0)
    picks_b = subsample.complement_phase_picks(
        weights, n_picks, exclude=picks_a, phase=0.5)
    if np.intersect1d(picks_a, picks_b).size:
        raise ValueError(f"{lig}: weighted arms are not disjoint")
    info = {
        "ligand": lig,
        "n_frames": int(n_frames),
        "n_weights": int(len(weights)),
        "weight_sum": float(weights.sum()),
        "n_picks_per_arm": int(n_picks),
        "ess_full": subsample.ess(weights),
        "ess_picked_w0a": subsample.ess(weights[picks_a]),
        "ess_picked_w0b": subsample.ess(weights[picks_b]),
        "picks_w0a": [int(i) for i in picks_a],
        "picks_w0b": [int(i) for i in picks_b],
    }
    logger.info("%s: frames=%d ESS full=%.3f picked a=%.3f b=%.3f",
                lig, n_frames, info["ess_full"],
                info["ess_picked_w0a"], info["ess_picked_w0b"])
    return weights, picks_a, picks_b, info


def run_ligand(lig, out_root=OUT_ROOT, n_picks=N_ARM_FRAMES,
               n_workers=None, quiet=False, reuse_arms=False):
    """Full M5 pipeline for one ligand (picks -> arms -> pair -> FF)."""
    weights, picks_a, picks_b, pick_info = compute_picks(lig, n_picks)
    if not reuse_arms:
        run_weighted_arm(lig, "w0a", picks_a, out_root=out_root,
                         n_workers=n_workers, quiet=quiet)
        run_weighted_arm(lig, "w0b", picks_b, out_root=out_root,
                         n_workers=n_workers, quiet=quiet)
    pair_result = run_weighted_pair(lig, out_root=out_root, quiet=quiet)
    ff_result = run_weighted_ff(
        lig, weights, picks_a, picks_b, out_root=out_root,
        pair_result=pair_result, quiet=quiet)

    lig_out = os.path.join(out_root, lig)
    os.makedirs(lig_out, exist_ok=True)
    with open(os.path.join(lig_out, "picks.json"), "w") as handle:
        json.dump(pick_info, handle, indent=2, sort_keys=True)
        handle.write("\n")
    return {"picks": pick_info, "pair": pair_result, "ff": ff_result}


def build_parser():
    parser = argparse.ArgumentParser(
        description="M5 WHAM-weighted DAIS/FF variant (pure composition)")
    parser.add_argument("--ligs", nargs="+", default=list(LIGANDS),
                        choices=list(LIGANDS))
    parser.add_argument("--out", default=OUT_ROOT)
    parser.add_argument("--n-picks", type=int, default=N_ARM_FRAMES)
    parser.add_argument("--n-workers", type=int, default=None)
    parser.add_argument("--reuse-arms", action="store_true",
                        help="skip arm recomputation (pair/FF only)")
    parser.add_argument("--quiet", action="store_true")
    return parser


def main(argv=None):
    args = build_parser().parse_args(argv)
    logging.basicConfig(level=logging.INFO)
    results = {}
    for lig in args.ligs:
        logger.info("=== M5 weighted run: %s ===", lig)
        results[lig] = run_ligand(
            lig, out_root=args.out, n_picks=args.n_picks,
            n_workers=args.n_workers, quiet=args.quiet,
            reuse_arms=args.reuse_arms)
    return results


if __name__ == "__main__":
    main()
