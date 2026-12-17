"""Mode-A WHAM-weighted occupancy grid builder (M1 Task 6).

Builds a per-heavy-atom probe occupancy grid end-to-end from an LFS-HREX
triplet (``v1.pdb`` / ``v1.xtc`` / ``weights.xvg``):

* probe identification follows the user's ``sdf_receptors.py``
  conventions: MDAnalysis ``protein`` selection for the receptor and
  per-resname non-protein selection for the probe copies.  There is **no
  HETATM assumption** (D-12); water/ion resnames are excluded explicitly;
* per-residue PBC wrapping of each probe copy (``DEFAULT_PBC=True``
  convention; ``compound='residues'``, ``center='com'``);
* per-frame fractional binning on the current box
  (``bin_positions_to_voxel`` pattern) with WHAM weights applied at
  accumulation;
* normalization = per heavy atom: the grid stores the fraction of
  (weighted-frame, heavy-atom) instances in each voxel (sum 1), the PMAP
  analog.  **Aggregation deviation**: a WHAM-weighted mean over the single
  merged HREX stream replaces the original ``aggregation: max`` over
  independent MSMD runs (D-12);
* memory guard before allocation (``check_grid_memory`` pattern);
* ``n_frames == len(weights)`` and ``|sum(weights)-1| < 1e-6`` asserted by
  the loader (D-12 / DATA-INVENTORY section 4).

``OCC_THRESHOLD_LFS`` is deliberately ``None`` (D-8): the mode-A hotspot
stage refuses to run until M4 supplies a calibrated threshold.  This
module always emits the threshold-sweep helper (cluster counts at
candidate thresholds) so M4 can lock the value.

Rotated-fit handling: the trajectories are aligned upstream by the user
(D-12), so no additional receptor alignment is applied here; the user's
per-residue probe-wrap path is inherited.  Probe identification is
per-resname over non-protein residues (no HETATM assumption).

References: Koseki et al. 2025 (JCIM 65:5567,
doi:10.1021/acs.jcim.4c02111) and the DAIS paper (CSBJ 21:2950,
doi:10.1016/j.csbj.2023.05.009).  Clean-room implementation; no AGPL
source text copied.  Patterns ported from the user's own
``sdf_receptors.py`` (user-authorized).
Deviations (binding, DECISIONS D-4/D-12): 3.5 A admittance/patch radii
(paper value, not the original code's 5.0 A); exposure is a
Shrake-Rupley SASA approximation (64 points/atom, heavy atoms, max over
pooled frames) of the original geometric test; mode-A occupancy uses a
WHAM-weighted mean over the single merged HREX stream, replacing the
original max-over-independent-runs aggregation; LOWESS (statsmodels)
replaces MARS earth() only in M2 and is not used in M1.
"""

import csv
import logging
import os
import resource
import time
from dataclasses import dataclass

import numpy as np

from adapted.common import constants
from adapted.common.grids import (
    bin_positions_to_voxel,
    check_grid_memory,
    grid_geometry_from_box,
    linear_indices,
    read_dx,
    write_dx,
)
from adapted.common.provenance import base_run_params, write_params_json
from adapted.common.weights import load_weights, subset_weights
from adapted.pyhotspot.exposure import compute_exposure, select_frame_indices
from adapted.pyhotspot.hotspot_stage import (
    candidate_thresholds,
    detect_probe_clusters,
    merge_clusters,
    threshold_sweep,
)
from adapted.pyhotspot.patches import compute_patches
from adapted.pyhotspot.read_pmap import ProbeSample, heavy_mask

logger = logging.getLogger(__name__)


@dataclass
class ProbeSelection:
    """Per-resname probe selection (no HETATM assumption)."""

    resname: str
    residue_indices: np.ndarray
    atom_indices: np.ndarray
    heavy_atom_indices: np.ndarray
    heavy_local_indices: np.ndarray
    n_copies: int
    n_heavy_total: int
    heavy_per_copy: list


def identify_probe_types(universe):
    """Identify probe residue types among non-protein residues.

    Returns an insertion-ordered dict ``resname -> ProbeSelection``.
    Water/ion resnames (``SOLVENT_ION_RESNAMES``) are excluded.  The
    selection is based on MDAnalysis residue/atom records only, never on
    the PDB HETATM flag (D-12).
    """
    non_protein = universe.select_atoms("not protein")
    groups = {}
    order = []
    for residue in non_protein.residues:
        resname = str(residue.resname).strip()
        if resname.upper() in constants.SOLVENT_ION_RESNAMES:
            continue
        if resname not in groups:
            groups[resname] = []
            order.append(resname)
        groups[resname].append(residue)

    selections = {}
    for resname in order:
        residues = groups[resname]
        atom_indices = np.concatenate(
            [np.asarray(res.atoms.indices, dtype=np.int64)
             for res in residues])
        atoms = universe.atoms[atom_indices]
        local_heavy = np.where(heavy_mask(atoms.elements, atoms.names))[0]
        if local_heavy.size == 0:
            logger.warning("Probe type %s has no heavy atoms; skipping",
                           resname)
            continue
        heavy_atom_indices = atom_indices[local_heavy]
        per_copy = [int(np.count_nonzero(heavy_mask(
            res.atoms.elements, res.atoms.names))) for res in residues]
        if len(set(per_copy)) > 1:
            logger.warning("Probe %s copies have differing heavy-atom "
                           "counts %s", resname, sorted(set(per_copy)))
        selections[resname] = ProbeSelection(
            resname=resname,
            residue_indices=np.asarray([res.ix for res in residues],
                                       dtype=np.int64),
            atom_indices=atom_indices,
            heavy_atom_indices=heavy_atom_indices,
            heavy_local_indices=local_heavy.astype(np.int64),
            n_copies=len(residues),
            n_heavy_total=int(heavy_atom_indices.size),
            heavy_per_copy=per_copy,
        )
        logger.info(
            "Probe type %s: %d copies, %d atoms, %d heavy atoms/frame "
            "(per copy %s)", resname, len(residues), atom_indices.size,
            heavy_atom_indices.size, per_copy[:3])
    return selections


def select_probe_type(universe, resname=None):
    """Select one probe type (auto when only one is present)."""
    selections = identify_probe_types(universe)
    if not selections:
        raise ValueError(
            "No probe residues found (non-protein, non-solvent/ion). "
            f"Non-protein resnames: "
            f"{sorted(set(universe.select_atoms('not protein').resnames))}")
    if resname is not None:
        if resname not in selections:
            raise ValueError(
                f"Probe resname {resname!r} not found; available: "
                f"{sorted(selections)}")
        return selections[resname]
    if len(selections) > 1:
        raise ValueError(
            f"Multiple probe types present {sorted(selections)}; pass "
            f"--probe-resname to choose one")
    return next(iter(selections.values()))


def protein_heavy_selection(universe):
    """Return (global heavy indices, elements, names, resids, resnames,
    chainids) for the receptor."""
    protein = universe.select_atoms("protein")
    if protein.n_atoms == 0:
        raise ValueError("Protein selection is empty")
    local_heavy = np.where(heavy_mask(protein.elements, protein.names))[0]
    heavy = protein[local_heavy]
    return {
        "indices": np.asarray(heavy.indices, dtype=np.int64),
        "elements": np.asarray([str(e) for e in heavy.elements]),
        "names": np.asarray([str(n) for n in heavy.names]),
        "resids": np.asarray(heavy.resids, dtype=np.int64),
        "resnames": np.asarray([str(r) for r in heavy.resnames]),
        "chainids": np.asarray([str(c) for c in heavy.chainIDs]),
    }


def pre_scan_average_box(universe, start, stop, stride):
    """Average box over the selected frames (user sdf_receptors pattern)."""
    box_sum = np.zeros(3, dtype=np.float64)
    box_min = np.full(3, np.inf)
    box_max = np.full(3, -np.inf)
    n = 0
    for ts in universe.trajectory[start:stop:stride]:
        dims = ts.dimensions
        if dims is None:
            raise ValueError(f"Frame {ts.frame} has no box dimensions")
        box = np.asarray(dims, dtype=np.float64)[:3]
        if not np.all(box > 0.0):
            raise ValueError(
                f"Frame {ts.frame} has non-positive box {box.tolist()}")
        box_sum += box
        np.minimum(box_min, box, out=box_min)
        np.maximum(box_max, box, out=box_max)
        n += 1
    if n == 0:
        raise ValueError("Frame selection is empty")
    avg_box = box_sum / n
    rel_dev = np.maximum((avg_box - box_min) / avg_box,
                         (box_max - avg_box) / avg_box)
    logger.info(
        "Box pre-scan: %d frames, avg box %s A (min %s, max %s; max "
        "deviation %.3f%%)", n, np.round(avg_box, 4).tolist(),
        np.round(box_min, 4).tolist(), np.round(box_max, 4).tolist(),
        100.0 * float(rel_dev.max()))
    return avg_box, {
        "n_frames": n,
        "box_min": box_min,
        "box_max": box_max,
        "max_relative_deviation": float(rel_dev.max()),
    }


def build_weighted_occupancy(universe, probe, protein_heavy_indices,
                            weights, start, stop, stride,
                            spacing=constants.GRID_SPACING_A,
                            exposure_frames=constants.EXPOSURE_N_FRAMES,
                            pbc=constants.DEFAULT_PBC):
    """Stream the trajectory and accumulate the weighted occupancy grid."""
    n_selected = len(range(start, stop, stride))
    if n_selected < 1:
        raise ValueError("Frame selection is empty")
    w_sel = subset_weights(weights, range(start, stop, stride))

    avg_box, box_stats = pre_scan_average_box(universe, start, stop, stride)
    grid_counts, delta, origin = grid_geometry_from_box(avg_box, spacing)
    check_grid_memory(*grid_counts)
    n_voxels = int(np.prod(grid_counts))
    logger.info(
        "Mode-A grid: counts=%s delta=%s origin=%s (avg box %s A)",
        grid_counts.tolist(), np.round(delta, 6).tolist(),
        np.round(origin, 6).tolist(), np.round(avg_box, 4).tolist())

    exp_rel = select_frame_indices(n_selected, exposure_frames)
    exp_set = set(int(i) for i in exp_rel)
    exp_frame_numbers = np.arange(start, stop, stride,
                                  dtype=np.int64)[exp_rel]
    logger.info("Exposure frames: %d selected (first %s, last %s)",
                exp_rel.size, exp_frame_numbers[:3].tolist(),
                exp_frame_numbers[-3:].tolist())

    probe_atoms = universe.atoms[probe.atom_indices]
    heavy_local = probe.heavy_local_indices
    n_heavy = probe.n_heavy_total

    hist = np.zeros(n_voxels, dtype=np.float64)
    exposure_positions = []
    exposure_labels = []
    weighted_instances = 0.0
    outside_weight = 0.0
    chunk_flat = []
    chunk_weights = []
    chunk_frames = 500
    t_loop = time.perf_counter()

    def flush_chunk():
        if not chunk_flat:
            return
        flat = np.concatenate(chunk_flat)
        wts = np.concatenate(chunk_weights)
        hist[:] += np.bincount(flat, weights=wts, minlength=n_voxels)
        chunk_flat.clear()
        chunk_weights.clear()

    for i, ts in enumerate(universe.trajectory[start:stop:stride]):
        if pbc:
            # User convention: wrap each probe COPY (residue) as a rigid
            # unit; a copy straddling a face is never torn apart.
            probe_atoms.wrap(compound="residues", center="com",
                             box=ts.dimensions)
        pos = np.asarray(probe_atoms.positions, dtype=np.float64)[heavy_local]
        box = np.asarray(ts.dimensions, dtype=np.float64)[:3]
        outside = int(np.count_nonzero(np.any((pos < 0.0) | (pos >= box),
                                              axis=1)))
        if outside:
            outside_weight += w_sel[i] * outside / n_heavy
        bins = bin_positions_to_voxel(pos, box, grid_counts)
        flat = linear_indices(bins, grid_counts)
        chunk_flat.append(flat)
        chunk_weights.append(np.full(flat.shape, w_sel[i], dtype=np.float64))
        weighted_instances += w_sel[i] * n_heavy
        if i in exp_set:
            exposure_positions.append(
                np.asarray(universe.atoms.positions, dtype=np.float64)[
                    protein_heavy_indices])
            exposure_labels.append(int(ts.frame))
        if len(chunk_flat) >= chunk_frames:
            flush_chunk()
        if n_selected >= 1000 and (i + 1) % 2000 == 0:
            logger.info("  grid accumulation: %d/%d frames (%.1f s)",
                        i + 1, n_selected, time.perf_counter() - t_loop)
    flush_chunk()
    loop_s = time.perf_counter() - t_loop

    hist_sum = float(hist.sum())
    if abs(hist_sum - weighted_instances) > 1e-6 * max(1.0,
                                                       weighted_instances):
        raise ValueError(
            f"Weighted histogram sum {hist_sum} != expected weighted "
            f"(frame, heavy-atom) instances {weighted_instances}")
    occupancy = hist / weighted_instances
    occ_sum = float(occupancy.sum())
    if abs(occ_sum - 1.0) >= 1e-9:
        raise ValueError(f"Normalized occupancy sums to {occ_sum}, not 1")
    logger.info(
        "Grid accumulation done: %d frames in %.1f s; weighted instances "
        "%.6f; occupancy sum %.12f; weighted outside-atom fraction %.3e",
        n_selected, loop_s, weighted_instances, occ_sum,
        outside_weight / float(w_sel.sum()))

    return {
        "occupancy": occupancy.reshape(tuple(int(c) for c in grid_counts)),
        "grid_counts": grid_counts,
        "delta": delta,
        "origin": origin,
        "avg_box": avg_box,
        "box_stats": box_stats,
        "n_selected": n_selected,
        "weighted_instances": weighted_instances,
        "hist_sum": hist_sum,
        "occupancy_sum": occ_sum,
        "outside_weight_fraction": outside_weight / float(w_sel.sum()),
        "exposure_positions": exposure_positions,
        "exposure_frame_numbers": np.asarray(exposure_labels,
                                              dtype=np.int64),
        "loop_s": loop_s,
        "w_sel": w_sel,
    }


def write_occupancy_dx(outdir, probe_name, result, weights_path,
                       start, stop, stride, n_frames_full, probe):
    """Write ``grids/<probe>_OCC.dx`` with normalization comments."""
    grids_dir = os.path.join(outdir, "grids")
    os.makedirs(grids_dir, exist_ok=True)
    path = os.path.join(grids_dir, f"{probe_name}_OCC.dx")
    comments = [
        "normalization: WHAM-weighted fraction of (frame, heavy-atom) "
        "instances per voxel; sum(grid)=1",
        "aggregation: WHAM-weighted mean over the single merged HREX "
        "stream (D-12); replaces original aggregation=max over runs",
        f"weights: {weights_path}",
        f"frames: {start}:{stop}:{stride} of {n_frames_full} "
        f"({result['n_selected']} selected)",
        f"probe: {probe.resname}, {probe.n_copies} copies, "
        f"{probe.n_heavy_total} heavy atoms/frame",
        f"grid_counts: {result['grid_counts'].tolist()}",
        f"avg_box_A: {np.round(result['avg_box'], 6).tolist()}",
        "voxel positions: gridData edges (cell lower corners), matching "
        "the original convention",
    ]
    write_dx(path, result["occupancy"], result["origin"],
             result["delta"], comments=comments)
    return path


def write_threshold_sweep(outdir, results):
    """Write the threshold-sweep helper table (CSV + JSON)."""
    os.makedirs(outdir, exist_ok=True)
    csv_path = os.path.join(outdir, "threshold_sweep.csv")
    fields = ["threshold", "n_voxels_above", "n_admissible", "n_clusters"]
    with open(csv_path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for row in results:
            writer.writerow({k: row[k] for k in fields})
    import json
    json_path = os.path.join(outdir, "threshold_sweep.json")
    with open(json_path, "w") as handle:
        json.dump(results, handle, indent=2)
        handle.write("\n")
    logger.info("Wrote threshold sweep (%d candidates) to %s", len(results),
                csv_path)
    return csv_path, json_path


def _mode_a_frame_set(protein_info, reference_positions, grid):
    """Minimal ProbeSample-like object for the APOL writers."""
    return ProbeSample(
        name="modeA",
        grid=grid,
        frame_pdbs=[],
        n_frames=1,
        probe_resname="",
        n_probe_heavy_atoms=0,
        protein_heavy_resids=protein_info["resids"],
        protein_heavy_resnames=protein_info["resnames"],
        protein_heavy_names=protein_info["names"],
        protein_heavy_elements=protein_info["elements"],
        protein_heavy_chainids=protein_info["chainids"],
        protein_heavy_serials=np.arange(
            1, protein_info["resids"].size + 1, dtype=np.int64),
        protein_positions=np.asarray(reference_positions)[None, :, :],
        probe_positions=np.zeros((1, 0, 3), dtype=np.float64),
    )


def run_mode_a(args):
    """Mode-A entry point (called from ``adapted.pyhotspot.run``)."""
    from adapted.common.provenance import setup_logging
    from adapted.pyhotspot.apol import write_probe_outputs, write_run_tables

    outdir = os.path.normpath(args.out)
    os.makedirs(outdir, exist_ok=True)
    setup_logging(os.path.join(outdir, "pyhotspot_grid.log"), args.quiet)
    t0 = time.perf_counter()
    logger.info("Mode A run: top=%s trj=%s weights=%s probe=%s out=%s",
                args.top, args.trj, args.weights, args.probe_name, outdir)

    import MDAnalysis as mda

    universe = mda.Universe(args.top, args.trj)
    n_frames_full = len(universe.trajectory)
    logger.info("Trajectory: %d frames", n_frames_full)

    weights = load_weights(args.weights, n_frames_full)
    probe = select_probe_type(universe, args.probe_resname)
    protein_info = protein_heavy_selection(universe)
    logger.info(
        "Probe %s: %d copies, %d heavy atoms/frame; protein heavy atoms %d",
        probe.resname, probe.n_copies, probe.n_heavy_total,
        protein_info["indices"].size)

    start = args.start if args.start is not None else 0
    stop = args.stop if args.stop is not None else n_frames_full
    stride = args.stride if args.stride is not None else 1
    if start < 0 or stop < 0:
        raise ValueError("--start/--stop must be >= 0")
    if stride < 1:
        raise ValueError("--stride must be >= 1")
    if stop > n_frames_full:
        logger.info("Clamping --stop %d to n_frames %d", stop, n_frames_full)
        stop = n_frames_full
    if start >= stop:
        raise ValueError(f"Empty frame selection [{start}, {stop})")

    result = build_weighted_occupancy(
        universe, probe, protein_info["indices"], weights,
        start, stop, stride,
        spacing=constants.GRID_SPACING_A,
        exposure_frames=args.exposure_frames,
        pbc=not args.no_pbc,
    )
    dx_path = write_occupancy_dx(
        outdir, args.probe_name, result, args.weights,
        start, stop, stride, n_frames_full, probe)
    grid = read_dx(dx_path)

    # Exposure from the evenly spaced frame subset collected in-loop.
    exposure = compute_exposure(
        result["exposure_positions"], protein_info["elements"],
        frame_indices=result["exposure_frame_numbers"])
    exp_dir = os.path.join(outdir, "exposure")
    os.makedirs(exp_dir, exist_ok=True)
    np.savez_compressed(
        os.path.join(exp_dir, f"{args.probe_name}_exposure.npz"),
        sasa_max=exposure.sasa_max,
        exposed_mask=exposure.exposed_mask,
        exposed_indices=exposure.exposed_indices,
        frame_numbers=result["exposure_frame_numbers"],
    )

    # Threshold-sweep helper (always emitted; D-8 calibration input).
    thresholds = candidate_thresholds(
        result["occupancy"], n_candidates=args.sweep_candidates)
    sweep = threshold_sweep(grid, exposure, thresholds,
                            probe_name=args.probe_name)
    sweep_csv, sweep_json = write_threshold_sweep(outdir, sweep)

    threshold = (args.occ_threshold if args.occ_threshold is not None
                 else constants.OCC_THRESHOLD_LFS)
    hotspot_summary = {"ran": False, "reason": None, "n_hotspots": 0}
    if threshold is None:
        hotspot_summary["reason"] = (
            "OCC_THRESHOLD_LFS is None (DECISIONS D-8): mode-A hotspot "
            "stage refuses until M4 supplies a calibrated threshold. "
            "Grid + threshold sweep written.")
        logger.warning(hotspot_summary["reason"])
    else:
        logger.info("Running mode-A hotspot stage at threshold %.6g",
                    threshold)
        clusters = detect_probe_clusters(
            args.probe_name, grid, threshold, exposure)
        hotspots = merge_clusters({args.probe_name: clusters}, grid)
        patches = compute_patches(
            hotspots, exposure, protein_info["resids"],
            protein_info["resnames"])
        frame_set = _mode_a_frame_set(
            protein_info, result["exposure_positions"][-1], grid)
        write_probe_outputs(outdir, args.probe_name, frame_set, hotspots,
                            patches)
        write_run_tables(outdir, hotspots, {args.probe_name: patches},
                         [args.probe_name])
        hotspot_summary = {
            "ran": True,
            "threshold": float(threshold),
            "n_raw_clusters": len(clusters),
            "n_hotspots": len(hotspots),
            "hotspot_sizes": [h.n_voxels for h in hotspots],
        }

    runtime_s = time.perf_counter() - t0
    maxrss_kb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    params = base_run_params(
        stage="pyhotspot-modeA",
        input_paths={
            "topology": args.top,
            "trajectory": args.trj,
            "weights": args.weights,
        },
        output_dir=outdir,
        constants_dict={
            "GRID_SPACING_A": constants.GRID_SPACING_A,
            "VOXEL_ADMITTANCE_RADIUS_A":
                constants.VOXEL_ADMITTANCE_RADIUS_A,
            "PATCH_RESIDUE_RADIUS_A": constants.PATCH_RESIDUE_RADIUS_A,
            "DBSCAN_EPS_A": constants.DBSCAN_EPS_A,
            "DBSCAN_MIN_SAMPLES": constants.DBSCAN_MIN_SAMPLES,
            "MERGE_OVERLAP_FRACTION": constants.MERGE_OVERLAP_FRACTION,
            "OCC_THRESHOLD_LFS": constants.OCC_THRESHOLD_LFS,
            "SAS_PROBE_RADIUS_A": constants.SAS_PROBE_RADIUS_A,
            "SASA_N_POINTS": constants.SASA_N_POINTS,
            "EXPOSED_SASA_MIN_A2": constants.EXPOSED_SASA_MIN_A2,
            "EXPOSURE_N_FRAMES": constants.EXPOSURE_N_FRAMES,
            "WEIGHT_SUM_TOL": constants.WEIGHT_SUM_TOL,
            "DEFAULT_PBC": constants.DEFAULT_PBC,
        },
        extra={
            "mode": "A",
            "probe_name": args.probe_name,
            "probe_resname": probe.resname,
            "n_probe_copies": probe.n_copies,
            "n_probe_heavy_atoms_per_frame": probe.n_heavy_total,
            "n_frames_full": n_frames_full,
            "frame_selection": {
                "start": start, "stop": stop, "stride": stride,
                "n_selected": result["n_selected"],
            },
            "weights": {
                "path": os.path.normpath(args.weights),
                "n_weights": int(len(weights)),
                "sum": float(weights.sum()),
                "min": float(weights.min()),
                "max": float(weights.max()),
                "subset_sum": float(result["w_sel"].sum()),
            },
            "grid": {
                "counts": result["grid_counts"].tolist(),
                "delta_A": result["delta"].tolist(),
                "origin_A": result["origin"].tolist(),
                "avg_box_A": result["avg_box"].tolist(),
                "box_stats": result["box_stats"],
                "normalization": (
                    "fraction of (weighted-frame, heavy-atom) instances "
                    "per voxel; sum=1"),
                "weighted_instances": result["weighted_instances"],
                "hist_sum": result["hist_sum"],
                "occupancy_sum": result["occupancy_sum"],
                "outside_weight_fraction":
                    result["outside_weight_fraction"],
                "dx_path": dx_path,
            },
            "exposure": {
                "n_frames": int(result["exposure_frame_numbers"].size),
                "frame_numbers": result["exposure_frame_numbers"],
                "n_exposed_atoms": exposure.n_exposed_atoms,
                "n_protein_heavy_atoms": int(protein_info["indices"].size),
            },
            "threshold_sweep": {
                "csv": sweep_csv,
                "json": sweep_json,
                "candidates": sweep,
            },
            "hotspots": hotspot_summary,
            "runtime_s": runtime_s,
            "grid_loop_s": result["loop_s"],
            "maxrss_kb": int(maxrss_kb),
            "maxrss_gb": float(maxrss_kb) / 1024.0 / 1024.0,
        },
    )
    write_params_json(os.path.join(outdir, "params_pyhotspot.json"), params)
    logger.info(
        "Mode A done in %.1f s (grid loop %.1f s, maxrss %.2f GB): "
        "grid=%s hotspots_ran=%s",
        runtime_s, result["loop_s"], maxrss_kb / 1024.0 / 1024.0,
        dx_path, hotspot_summary["ran"])
    return {
        "result": result,
        "grid": grid,
        "exposure": exposure,
        "sweep": sweep,
        "hotspots": hotspot_summary,
        "params": params,
    }
