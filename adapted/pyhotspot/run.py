"""CLI for the pyhotspot stage (M1 Tasks 4 and 6).

Mode B (validation)::

    python -m adapted.pyhotspot.run \
        --sample cosmdanalyzer/sample_input/multi \
        --probes A00 A01 \
        --out adapted/out/hotspot/sample

Mode A (production; M1 Task 6)::

    python -m adapted.pyhotspot.run \
        --top tmp/LFS-hrex/lig1/v1.pdb \
        --trj tmp/LFS-hrex/lig1/v1.xtc \
        --weights tmp/LFS-hrex/lig1/weights.xvg \
        --probe-name lig1 \
        --out adapted/out/hotspot/lig1

Mode A writes the WHAM-weighted occupancy grid + provenance.  The hotspot
stage runs only when a threshold is supplied (``--occ-threshold`` or
``OCC_THRESHOLD_LFS``); otherwise the threshold-sweep helper is emitted
and the stage refuses, per DECISIONS D-8 / M1-PLAN Task 6.

References: Koseki et al. 2025 (JCIM 65:5567,
doi:10.1021/acs.jcim.4c02111) and the DAIS paper (CSBJ 21:2950,
doi:10.1016/j.csbj.2023.05.009).  Clean-room implementation; no AGPL
source text copied.

Deviations: 3.5 A radii (D-4); Shrake-Rupley exposure approximation;
WHAM-weighted-mean aggregation replacing max-over-runs; LOWESS is
M2-only (n/a here).
"""

import argparse
import logging
import os
import time

import numpy as np

from adapted.common import constants
from adapted.common.provenance import (
    base_run_params,
    setup_logging,
    write_params_json,
)

logger = logging.getLogger(__name__)


def build_parser():
    parser = argparse.ArgumentParser(
        description="pyhotspot: occupancy grids -> hotspots -> patches -> "
                    "APOL markers (pure-Python CrypToth adaptation)")
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--sample", help="mode B: sample root containing "
                                       "A00/A01 output dirs")
    mode.add_argument("--trj", help="mode A: trajectory (xtc)")
    parser.add_argument("--top", help="mode A: topology (pdb)")
    parser.add_argument("--weights", help="mode A: WHAM weights (xvg)")
    parser.add_argument("--probe-name", help="mode A: probe/run name")
    parser.add_argument("--probe-resname", default=None,
                        help="mode A: probe residue name (auto when only "
                             "one non-protein type is present)")
    parser.add_argument("--probes", nargs="+", default=["A00", "A01"],
                        help="mode B probe dir names (default A00 A01)")
    parser.add_argument("--out", required=True, help="output directory")
    parser.add_argument("--start", type=int, default=None,
                        help="mode A: first frame (0-based)")
    parser.add_argument("--stop", type=int, default=None,
                        help="mode A: stop frame (exclusive)")
    parser.add_argument("--stride", type=int, default=None,
                        help="mode A: frame stride")
    parser.add_argument("--exposure-frames", type=int,
                        default=constants.EXPOSURE_N_FRAMES,
                        help="mode A: evenly spaced exposure frames")
    parser.add_argument("--occ-threshold", type=float, default=None,
                        help="mode A: occupancy threshold on the weighted "
                             "fraction grid (default: OCC_THRESHOLD_LFS; "
                             "None -> sweep only, hotspot stage refuses)")
    parser.add_argument("--sweep-candidates", type=int, default=12,
                        help="mode A: number of threshold-sweep candidates")
    parser.add_argument("--no-pbc", action="store_true",
                        help="mode A: disable per-residue probe wrapping")
    parser.add_argument("--quiet", action="store_true",
                        help="suppress console logging (file log remains)")
    return parser


def _constants_dict():
    return {
        "GRID_SPACING_A": constants.GRID_SPACING_A,
        "VOXEL_ADMITTANCE_RADIUS_A": constants.VOXEL_ADMITTANCE_RADIUS_A,
        "PATCH_RESIDUE_RADIUS_A": constants.PATCH_RESIDUE_RADIUS_A,
        "DBSCAN_EPS_A": constants.DBSCAN_EPS_A,
        "DBSCAN_MIN_SAMPLES": constants.DBSCAN_MIN_SAMPLES,
        "MERGE_OVERLAP_FRACTION": constants.MERGE_OVERLAP_FRACTION,
        "OCC_THRESHOLD_SAMPLE": constants.OCC_THRESHOLD_SAMPLE,
        "OCC_THRESHOLD_LFS": constants.OCC_THRESHOLD_LFS,
        "SAS_PROBE_RADIUS_A": constants.SAS_PROBE_RADIUS_A,
        "SASA_N_POINTS": constants.SASA_N_POINTS,
        "EXPOSED_SASA_MIN_A2": constants.EXPOSED_SASA_MIN_A2,
        "EXPOSURE_N_FRAMES": constants.EXPOSURE_N_FRAMES,
        "WEIGHT_SUM_TOL": constants.WEIGHT_SUM_TOL,
        "MEMORY_SAFETY_FRACTION": constants.MEMORY_SAFETY_FRACTION,
        "DEFAULT_PBC": constants.DEFAULT_PBC,
    }


def run_mode_b(args):
    """Mode B: shipped 2AM9 sample -> hotspots -> oracle-comparable files."""
    from adapted.pyhotspot.apol import write_probe_outputs, write_run_tables
    from adapted.pyhotspot.exposure import compute_exposure
    from adapted.pyhotspot.hotspot_stage import (
        detect_probe_clusters,
        merge_clusters,
    )
    from adapted.pyhotspot.patches import compute_patches
    from adapted.pyhotspot.read_pmap import load_sample

    outdir = os.path.normpath(args.out)
    os.makedirs(outdir, exist_ok=True)
    setup_logging(os.path.join(outdir, "pyhotspot_sample.log"), args.quiet)
    t0 = time.perf_counter()
    logger.info("Mode B run: sample=%s probes=%s out=%s", args.sample,
                args.probes, outdir)

    samples = load_sample(args.sample, probes=tuple(args.probes))
    exposures = {}
    clusters = {}
    per_probe = {}
    for probe, sample in samples.items():
        logger.info("=== probe %s: %d frames, grid %s, probe resname %s, "
                    "%d probe heavy atoms/frame ===", probe, sample.n_frames,
                    sample.grid.shape, sample.probe_resname,
                    sample.n_probe_heavy_atoms)
        exposure = compute_exposure(
            sample.protein_positions,
            sample.protein_heavy_elements,
            frame_indices=np.arange(sample.n_frames),
        )
        exposures[probe] = exposure
        exp_dir = os.path.join(outdir, "exposure")
        os.makedirs(exp_dir, exist_ok=True)
        np.savez_compressed(
            os.path.join(exp_dir, f"{probe}_exposure.npz"),
            sasa_max=exposure.sasa_max,
            exposed_mask=exposure.exposed_mask,
            exposed_indices=exposure.exposed_indices,
        )
        threshold = constants.OCC_THRESHOLD_SAMPLE * sample.n_probe_heavy_atoms
        probe_clusters = detect_probe_clusters(
            probe, sample.grid, threshold, exposure)
        clusters[probe] = probe_clusters
        per_probe[probe] = {
            "n_frames": sample.n_frames,
            "frame_pdbs": sample.frame_pdbs,
            "probe_resname": sample.probe_resname,
            "n_probe_heavy_atoms": sample.n_probe_heavy_atoms,
            "raw_grid_threshold": threshold,
            "n_raw_clusters": len(probe_clusters),
            "raw_cluster_sizes": [c.n_voxels for c in probe_clusters],
            "n_exposed_atoms": exposure.n_exposed_atoms,
        }

    grid = next(iter(samples.values())).grid
    hotspots = merge_clusters(clusters, grid)
    patches_by_probe = {}
    for probe, sample in samples.items():
        patches_by_probe[probe] = compute_patches(
            hotspots, exposures[probe], sample.protein_heavy_resids,
            sample.protein_heavy_resnames)
        write_probe_outputs(outdir, probe, sample, hotspots,
                            patches_by_probe[probe])
    tables = write_run_tables(outdir, hotspots, patches_by_probe,
                              list(samples))

    runtime_s = time.perf_counter() - t0
    params = base_run_params(
        stage="pyhotspot-modeB",
        input_paths={"sample_root": args.sample},
        output_dir=outdir,
        constants_dict=_constants_dict(),
        extra={
            "mode": "B",
            "probes": per_probe,
            "n_hotspots": len(hotspots),
            "hotspot_sizes": [h.n_voxels for h in hotspots],
            "hotspot_probe_types": [list(h.probe_types) for h in hotspots],
            "runtime_s": runtime_s,
            "outputs": {
                "hotspots_csv": "hotspots.csv",
                "hotspot_residues_csv": "hotspot_residues.csv",
                "hotspot_voxels_npz": "hotspot_voxels.npz",
                "spot_probe_csv": "spot_probe.csv",
                "spot_probe_toml": "spot_probe.toml",
            },
            "notes": (
                "Mode-B threshold = OCC_THRESHOLD_SAMPLE * total probe "
                "heavy atoms/frame (original raw-grid normalization). "
                "Voxel positions use gridData edges (cell lower corners) "
                "to mirror the original."
            ),
        },
    )
    write_params_json(os.path.join(outdir, "params_pyhotspot.json"), params)
    logger.info("Mode B done in %.1f s: %d hotspots -> %s", runtime_s,
                len(hotspots), outdir)
    return {
        "samples": samples,
        "exposures": exposures,
        "clusters": clusters,
        "hotspots": hotspots,
        "patches": patches_by_probe,
        "tables": tables,
        "runtime_s": runtime_s,
    }


def run_mode_a(args):
    """Mode A: LFS-HREX trajectory + WHAM weights -> occupancy grid."""
    from adapted.pyhotspot.build_grid import run_mode_a as _run_mode_a
    return _run_mode_a(args)


def main(argv=None):
    args = build_parser().parse_args(argv)
    if args.sample:
        return run_mode_b(args)
    if not (args.top and args.trj and args.weights and args.probe_name):
        raise SystemExit(
            "mode A requires --top --trj --weights --probe-name")
    return run_mode_a(args)


if __name__ == "__main__":
    main()
