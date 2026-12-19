"""Apo-control and weighted-primary case-arm construction (stage 2, T1/T3).

Arm layout (D-15 section "arm-layout", FINAL): three pairwise-disjoint
500-frame apo arms -- ``apo_ctrl`` (offset 0), ``apo_null_a`` (quarter-
stride offset) and ``apo_null_b`` (half-stride offset) -- so the
machinery null validates exactly the 500-vs-500 geometry of the real
pairs while never sharing frames with the real control.  Two disjoint
500-subsets (not 250+250) were chosen because (a) they match every
established arm convention (``N_ARM_FRAMES = 500``; stage-1
t0a/t0b and M5 w0a/w0b), (b) the common observed-range ID grid then
spans the same arm length as the real comparisons, and (c) the measured
cost is ~15 s per arm at 121 C-alpha (M2), negligible.

Apo provenance (settled wording, D-15 section 6; reproduce verbatim):
"8 independently equilibrated 1 us runs from the same initial structure,
100 ps output stride, concatenated in run order; protein-only (no
HETATM); plain cMD -- uniform sampling, no reweighting (D-15 §6/§7)."
The ASCII "us" spelling is used in file contents; reports keep the
micro sign.

The weighted-primary case arm (D-15 section 1) is an equal-cumulative-
WHAM-weight stratified 500-frame pick (phase 0) from the merged HREX t0
stream.  lig1/lig8 reuse the immutable stage-1 M5 arms; the other eight
probes are built here by pure composition.  The case/control asymmetry
is by design: each arm represents its own system's ensemble.

References: Koseki et al. 2025 (J. Chem. Inf. Model. 65:5567,
doi:10.1021/acs.jcim.4c02111) and the DAIS paper (Comput. Struct.
Biotechnol. J. 21:2950, doi:10.1016/j.csbj.2023.05.009).  Clean-room
implementation; not derived from AGPL sources.  Deviations: weighted
primary vs the unweighted published method (D-5 -> D-15 section 1),
LOWESS smoothing (D-3), 3.5 A radii (D-4), GUDHI backend (D-7), and the
apo cMD control substitution (D-2 un-postpone / D-15 section 6).
"""

import json
import logging
import os

import numpy as np

from adapted.common import provenance
from adapted.common.constants import N_ARM_FRAMES
from adapted.pydais import ca_frames, ph_gudhi, track
from adapted.pydais.run import m2_constants, write_fingerprint

logger = logging.getLogger(__name__)

APO_TOP = os.path.join("tmp", "LFS-hrex", "apo", "apo1us_0_pbc_0.pdb")
APO_TRJ = os.path.join("tmp", "LFS-hrex", "apo",
                       "apo1us_merged_fit.xtc")
APO_SYSTEMS = ("apo_ctrl", "apo_null_a", "apo_null_b")

# User-verified inventory contract (D-15 section 6), assert-ONLY: the
# value is never used to generate indices (D-12).  A mismatch means the
# wrong file/environment is mounted and must fail loudly.
APO_INVENTORY_FRAMES = 80008
APO_INVENTORY_RUNS = 8
APO_INVENTORY_FRAMES_PER_RUN = 10001

APO_PROVENANCE = (
    "8 independently equilibrated 1 us runs from the same initial "
    "structure, 100 ps output stride, concatenated in run order; "
    "protein-only (no HETATM); plain cMD -- uniform sampling, no "
    "reweighting (D-15 section 6/7).")

CONTROL_ROOT = os.path.join("adapted", "out", "control")
REAL_ROOT = os.path.join("adapted", "out", "real")
WEIGHTING_ROOT = os.path.join("adapted", "out", "weighting")
DAIS_ROOT = os.path.join("adapted", "out", "dais")

REAL_COMPARISON = "real_weighted_primary"
UNIFORM_COMPARISON = "uniform_mirror_sidecar"
APO_NULL_COMPARISON = "apo_vs_apo_machinery_null"

CASE_ARM_ORIGIN_REUSE = "stage1_m5_reuse"
CASE_ARM_ORIGIN_BUILD = "stage2_build"
CASE_ARM_ORIGIN_UNIFORM = "stage1_uniform_arm"
CASE_ARM_ORIGIN_NULL = "stage2_build"

REAL_CASE_STAGE = "real_weighted_case_arm"
APO_ARM_STAGE = "apo_control_arm"


def arm_paths(out_root, system):
    """Mirror ``pydais.run._arm_paths`` so stage-1 loaders work unchanged."""
    out_dir = os.path.join(out_root, system)
    return {
        "out_dir": out_dir,
        "frames": os.path.join(out_dir, "dais_frames",
                               f"{system}.npz"),
        "features_csv": os.path.join(out_dir, "dais_features.csv"),
        "feature_atoms": os.path.join(out_dir, "feature_atoms.npz"),
        "series": os.path.join(out_dir, "dais_series.npz"),
        "fingerprint": os.path.join(out_dir, "run_fingerprint.json"),
        "params": os.path.join(out_dir, "params_pydais.json"),
        "log": os.path.join(out_dir, "pydais.log"),
    }


def apo_arm_index_sets(n_frames, count=N_ARM_FRAMES):
    """Return ``(offsets, index_sets)`` for the three apo arms.

    Offsets are data-derived (D-12): quarter stride
    ``n_frames // (4 * count)`` and half stride
    ``n_frames // (2 * count)``.  All three index sets are asserted
    pairwise disjoint; a collision raises.
    """
    n_frames = int(n_frames)
    count = int(count)
    offsets = {
        "apo_ctrl": 0,
        "apo_null_a": n_frames // (4 * count),
        "apo_null_b": n_frames // (2 * count),
    }
    index_sets = {
        name: ca_frames.even_frame_indices(n_frames, count, offset)
        for name, offset in offsets.items()
    }
    names = list(APO_SYSTEMS)
    for i, left in enumerate(names):
        for right in names[i + 1:]:
            shared = np.intersect1d(index_sets[left], index_sets[right])
            if shared.size:
                raise ValueError(
                    f"apo arm frame sets {left}/{right} are not disjoint: "
                    f"{shared[:10]} shared indices (offsets "
                    f"{offsets[left]}/{offsets[right]}, n_frames="
                    f"{n_frames}, count={count})")
    return offsets, index_sets


def _arm_reusable(paths, system):
    """Stage-1 ``_arm_reusable`` idea: products exist and system matches."""
    if not (os.path.exists(paths["series"]) and
            os.path.exists(paths["frames"])):
        return False
    if not os.path.exists(paths["params"]):
        return False
    try:
        with open(paths["params"]) as handle:
            params = json.load(handle)
    except (OSError, ValueError):
        return False
    return params.get("system") == system


def _write_arm_fingerprint(paths, system, frame_indices, n_frames_total,
                           n_ca, n_anchor_series, n_features, extra=None):
    """Static-metadata fingerprint over the four scientific products."""
    metadata = {
        "system": str(system),
        "n_frames": int(len(frame_indices)),
        "n_frames_total": int(n_frames_total),
        "n_ca": int(n_ca),
        "frame_indices": [int(i) for i in frame_indices],
        "constants": m2_constants(),
        "selection": ca_frames.CA_SELECTION,
        "n_anchor_series": int(n_anchor_series),
        "n_features": int(n_features),
    }
    if extra:
        metadata.update(extra)
    return write_fingerprint(paths["fingerprint"], {
        "dais_frames.npz": paths["frames"],
        "dais_features.csv": paths["features_csv"],
        "feature_atoms.npz": paths["feature_atoms"],
        "dais_series.npz": paths["series"],
    }, extra=metadata)


def build_arm_from_indices(system, top, trj, frame_indices, out_root,
                           stage_label, provenance_sentence,
                           fingerprint_extra=None, params_extra=None,
                           n_workers=None, quiet=False):
    """Pure composition: extract -> PH -> track -> fingerprint -> params.

    This deliberately does NOT call ``pydais.run.run_arm``: that
    function's provenance string asserts merged-HREX t0 semantics, which
    is wrong for the apo control and incomplete for a weighted case arm.
    """
    paths = arm_paths(out_root, system)
    os.makedirs(paths["out_dir"], exist_ok=True)
    provenance.setup_logging(paths["log"], quiet=quiet)
    frame_indices = np.asarray(frame_indices, dtype=np.int64)

    extraction = ca_frames.extract_ca_frames(
        top=top, trj=trj, out_path=paths["frames"], system=system,
        frame_indices=frame_indices)
    coords = extraction["coords"]
    n_ca = int(coords.shape[1])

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
    series_lengths = [len(entry["frame_t"]) for entry in series.values()]

    _write_arm_fingerprint(
        paths, system, extraction["frame_indices"],
        extraction["n_frames_total"], n_ca, len(series),
        ph_stats["n_features"], extra=fingerprint_extra)

    extra = {
        "system": system,
        "frame_indices": [int(i) for i in extraction["frame_indices"]],
        "n_frames": int(len(coords)),
        "n_frames_total": int(extraction["n_frames_total"]),
        "n_ca": n_ca,
        "n_anchor_series": int(len(series)),
        "n_features": int(ph_stats["n_features"]),
        "series_length_min": (int(min(series_lengths))
                              if series_lengths else 0),
        "series_length_max": (int(max(series_lengths))
                              if series_lengths else 0),
        "ph": ph_stats,
        "selection": ca_frames.CA_SELECTION,
        "gudhi_version": getattr(ph_gudhi.import_gudhi(), "__version__",
                                 "unknown"),
        "coordinate_semantics": provenance_sentence,
    }
    if params_extra:
        extra.update(params_extra)
    params = provenance.base_run_params(
        stage=stage_label,
        input_paths={"top": top, "trj": trj},
        output_dir=paths["out_dir"],
        constants_dict=m2_constants(),
        extra=extra,
    )
    provenance.write_params_json(paths["params"], params)
    logger.info("arm %s done -> %s", system, paths["out_dir"])
    return {"system": system, "paths": paths, "params": params,
            "series": series, "extraction": extraction,
            "ph_stats": ph_stats, "reused": False}


def apo_construct_check():
    """Assert the apo/case construct contract BEFORE any pairing.

    Compares data-derived C-alpha count, resid vector and C-alpha resname
    sequence between the apo topology and ``lig1/v1.pdb`` (D-12).  The
    user-verified inventory values (121 C-alpha, resid 1-121) are reported
    as measured facts, not used to generate indices.
    """
    import MDAnalysis as mda

    lig1_top = os.path.join("tmp", "LFS-hrex", "lig1", "v1.pdb")
    apo_u = mda.Universe(APO_TOP)
    lig_u = mda.Universe(lig1_top)
    apo_ca = apo_u.select_atoms(ca_frames.CA_SELECTION)
    lig_ca = lig_u.select_atoms(ca_frames.CA_SELECTION)
    apo_resids = ca_frames.validate_ca_resids(apo_ca.resids)
    lig_resids = ca_frames.validate_ca_resids(lig_ca.resids)
    apo_resnames = [str(r) for r in apo_ca.resnames]
    lig_resnames = [str(r) for r in lig_ca.resnames]

    n_hetatm = 0
    with open(APO_TOP) as handle:
        for line in handle:
            if line.startswith("HETATM"):
                n_hetatm += 1

    apo_traj = mda.Universe(APO_TOP, APO_TRJ)
    n_frames_total = int(len(apo_traj.trajectory))
    same_resids = bool(np.array_equal(apo_resids, lig_resids))
    same_resnames = apo_resnames == lig_resnames
    n_ca_apo = int(len(apo_ca))
    n_ca_lig1 = int(len(lig_ca))
    resid_min = int(apo_resids.min()) if apo_resids.size else None
    resid_max = int(apo_resids.max()) if apo_resids.size else None
    frames_match = n_frames_total == APO_INVENTORY_FRAMES
    construct_ok = bool(
        n_ca_apo == n_ca_lig1 and same_resids and same_resnames and
        resid_min == 1 and resid_max == n_ca_apo and n_hetatm == 0)
    matches = bool(construct_ok and frames_match)
    result = {
        "n_ca_apo": n_ca_apo,
        "n_ca_lig1": n_ca_lig1,
        "resid_min": resid_min,
        "resid_max": resid_max,
        "same_resid_sequence": same_resids,
        "same_ca_resname_sequence": same_resnames,
        "n_hetatm_apo": int(n_hetatm),
        "apo_frames_total": n_frames_total,
        "inventory_frames": APO_INVENTORY_FRAMES,
        "inventory_runs": APO_INVENTORY_RUNS,
        "inventory_frames_per_run": APO_INVENTORY_FRAMES_PER_RUN,
        "frames_match_inventory": bool(frames_match),
        "construct_matches_case": construct_ok,
        "matches_inventory": matches,
        "apo_topology": APO_TOP,
        "apo_trajectory": APO_TRJ,
        "case_topology": lig1_top,
        "selection": ca_frames.CA_SELECTION,
    }
    if not matches:
        raise ValueError(
            "apo construct/inventory contract failed: " + json.dumps(
                result, indent=2, sort_keys=True))
    return result


def build_apo_arm(name, out_root=CONTROL_ROOT, n_workers=None,
                  force=False, quiet=False):
    """Build (or reuse) one apo arm with the D-15 disjoint layout."""
    if name not in APO_SYSTEMS:
        raise ValueError(f"unknown apo arm {name!r}; expected {APO_SYSTEMS}")
    paths = arm_paths(out_root, name)
    if not force and _arm_reusable(paths, name):
        logger.info("apo arm %s reused in place", name)
        return {"system": name, "paths": paths, "reused": True,
                "origin": CASE_ARM_ORIGIN_NULL}
    offsets, index_sets = apo_arm_index_sets(
        _apo_frame_count(), N_ARM_FRAMES)
    role = "real_control" if name == "apo_ctrl" else "machinery_null"
    return build_arm_from_indices(
        system=name,
        top=APO_TOP,
        trj=APO_TRJ,
        frame_indices=index_sets[name],
        out_root=out_root,
        stage_label=APO_ARM_STAGE,
        provenance_sentence=APO_PROVENANCE,
        fingerprint_extra={
            "arm_role": role,
            "frame_offset": int(offsets[name]),
            "apo_offsets": offsets,
            "comparison": APO_NULL_COMPARISON,
            "pseudo_null": name != "apo_ctrl",
            "weighted_primary": False,
        },
        params_extra={
            "arm_role": role,
            "frame_offset": int(offsets[name]),
            "apo_offsets": offsets,
            "comparison": APO_NULL_COMPARISON,
            "pseudo_null": name != "apo_ctrl",
            "machinery_validation": name != "apo_ctrl",
            "weighted_primary": False,
            "label": APO_PROVENANCE,
            "apo_provenance": APO_PROVENANCE,
            "weights": None,
        },
        n_workers=n_workers,
        quiet=quiet,
    )


def _apo_frame_count():
    """Data-derived apo trajectory length (D-12)."""
    import MDAnalysis as mda

    universe = mda.Universe(APO_TOP, APO_TRJ)
    return int(len(universe.trajectory))


def stage1_weighted_arm_available(lig, weighting_root=WEIGHTING_ROOT):
    """True when the immutable stage-1 M5 ``<lig>_w0a`` arm loads."""
    paths = arm_paths(weighting_root, f"{lig}_w0a")
    return bool(os.path.exists(paths["frames"]) and
                os.path.exists(paths["series"]))


def build_picks_manifest(lig, weights, n_frames, picks):
    """Static fields for ``adapted/out/real/<lig>/picks.json``."""
    from adapted.weighting import subsample

    weights = np.asarray(weights, dtype=np.float64)
    picks = np.asarray(picks, dtype=np.int64)
    return {
        "ligand": str(lig),
        "n_frames": int(n_frames),
        "n_weights": int(len(weights)),
        "weight_sum": float(weights.sum()),
        "n_picks_per_arm": int(len(picks)),
        "ess_full": subsample.ess(weights),
        "ess_picked_w0a": subsample.ess(weights[picks]),
        "picks_w0a": [int(i) for i in picks],
    }


def build_case_arm(lig, out_root=REAL_ROOT, n_workers=None, force=False,
                   quiet=False, write_picks=True):
    """Return the weighted-primary case arm for ``lig`` (reuse or build).

    lig1/lig8 reuse ``adapted/out/weighting/<lig>_w0a`` in place and are
    NEVER rebuilt.  The other eight probes use
    ``pick_weighted_frames(weights, N_ARM_FRAMES, phase=0)`` and the full
    stage-2 arm composition under ``adapted/out/real/<lig>_w0a/``.
    """
    if lig in ("lig1", "lig8") and stage1_weighted_arm_available(lig):
        system = f"{lig}_w0a"
        paths = arm_paths(WEIGHTING_ROOT, system)
        logger.info("%s: reusing immutable stage-1 M5 weighted arm", lig)
        return {
            "system": system,
            "paths": paths,
            "origin": CASE_ARM_ORIGIN_REUSE,
            "reused": True,
            "picks_path": os.path.join(WEIGHTING_ROOT, lig, "picks.json"),
        }

    from adapted.common.weights import load_weights
    from adapted.weighting import subsample
    from adapted.weighting.run import trajectory_n_frames

    base = os.path.join("tmp", "LFS-hrex", lig)
    top = os.path.join(base, "v1.pdb")
    trj = os.path.join(base, "v1.xtc")
    weights_path = os.path.join(base, "weights.xvg")
    system = f"{lig}_w0a"
    paths = arm_paths(out_root, system)

    if not force and _arm_reusable(paths, system):
        logger.info("%s: stage-2 weighted arm reused in place", lig)
        picks_path = os.path.join(out_root, lig, "picks.json")
        return {"system": system, "paths": paths, "reused": True,
                "origin": CASE_ARM_ORIGIN_BUILD,
                "picks_path": picks_path}

    n_frames = trajectory_n_frames(top, trj)
    weights = load_weights(weights_path, n_frames)
    picks = subsample.pick_weighted_frames(
        weights, N_ARM_FRAMES, phase=0.0)
    if len(picks) != N_ARM_FRAMES:
        raise ValueError(f"{lig}: expected {N_ARM_FRAMES} picks, "
                         f"got {len(picks)}")
    manifest = build_picks_manifest(lig, weights, n_frames, picks)
    manifest["weight_path"] = weights_path
    manifest["variant"] = "wham_stratified_primary"
    manifest["phase"] = 0.0
    picks_path = os.path.join(out_root, lig, "picks.json")
    if write_picks:
        os.makedirs(os.path.dirname(os.path.abspath(picks_path)),
                    exist_ok=True)
        with open(picks_path, "w") as handle:
            json.dump(manifest, handle, indent=2, sort_keys=True)
            handle.write("\n")

    from adapted.weighting import subsample as _subsample

    ess_info = {
        "ess_full_stream": manifest["ess_full"],
        "ess_picked_subset": manifest["ess_picked_w0a"],
        "n_frames_full": int(n_frames),
        "n_frames_picked": int(len(picks)),
        "weight_mass_picked": float(weights[picks].sum()),
    }
    result = build_arm_from_indices(
        system=system,
        top=top,
        trj=trj,
        frame_indices=picks,
        out_root=out_root,
        stage_label=REAL_CASE_STAGE,
        provenance_sentence=(
            "WHAM-stratified case arm (weighted primary, D-15 section 1): "
            "merged 8-replica HREX t0 stream, no demux, rotated-fit "
            "upstream; equal-cumulative-weight 500-frame pick, phase 0; "
            "case-side ensemble is WHAM-reweighted while the apo control "
            "is plain cMD (asymmetry by design)."),
        fingerprint_extra={
            "arm_role": "real_weighted_case",
            "variant": "wham_stratified_primary",
            "comparison": REAL_COMPARISON,
            "weighted_primary": True,
            "pseudo_null": False,
            "phase": 0.0,
            "ess": ess_info,
        },
        params_extra={
            "ligand": lig,
            "arm": "w0a",
            "variant": "wham_stratified_primary",
            "comparison": REAL_COMPARISON,
            "weighted_primary": True,
            "pseudo_null": False,
            "machinery_validation": False,
            "subsample_mode": "weighted",
            "subsample_module": "adapted.weighting.subsample",
            "picks_path": picks_path,
            "ess": ess_info,
            "label": (
                "REAL weighted-primary case arm (D-15 section 1); "
                "WHAM-stratified HREX case ensemble; pairs against the "
                "uniform apo cMD control."),
        },
        n_workers=n_workers,
        quiet=quiet,
    )
    result["origin"] = CASE_ARM_ORIGIN_BUILD
    result["picks_path"] = picks_path
    result["picks"] = manifest
    return result


def case_root_for(lig, real_root=REAL_ROOT):
    """Case-arm root: stage-1 M5 for lig1/lig8, stage-2 real otherwise."""
    if lig in ("lig1", "lig8") and stage1_weighted_arm_available(lig):
        return WEIGHTING_ROOT
    return real_root


__all__ = [
    "APO_TOP", "APO_TRJ", "APO_SYSTEMS", "APO_INVENTORY_FRAMES",
    "APO_PROVENANCE", "CONTROL_ROOT", "REAL_ROOT", "WEIGHTING_ROOT",
    "DAIS_ROOT", "REAL_COMPARISON", "UNIFORM_COMPARISON",
    "APO_NULL_COMPARISON", "CASE_ARM_ORIGIN_REUSE",
    "CASE_ARM_ORIGIN_BUILD", "CASE_ARM_ORIGIN_UNIFORM",
    "CASE_ARM_ORIGIN_NULL", "arm_paths", "apo_arm_index_sets",
    "apo_construct_check", "build_apo_arm", "build_arm_from_indices",
    "stage1_weighted_arm_available", "build_picks_manifest",
    "build_case_arm", "case_root_for",
]