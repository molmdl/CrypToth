"""CLI runbook for the M2 DAIS arm and pair analyses (M2 Task 6).

Single-arm example (100-frame smoke)::

    PYTHONPATH=tmp/gudhi_pkg python -u -m adapted.pydais.run \
        --system lig1_smoke100 --top tmp/LFS-hrex/lig1/v1.pdb \
        --trj tmp/LFS-hrex/lig1/v1.xtc --n-frames 100

Two disjoint 500-frame subsets and the pseudo-null machinery check::

    PYTHONPATH=tmp/gudhi_pkg python -u -m adapted.pydais.run \
        --system lig1_t0a --top ... --trj ... --n-frames 500 \
        --frame-offset 0
    PYTHONPATH=tmp/gudhi_pkg python -u -m adapted.pydais.run \
        --system lig1_t0b --top ... --trj ... --n-frames 500 \
        --frame-offset 30
    PYTHONPATH=tmp/gudhi_pkg python -u -m adapted.pydais.run \
        --pair lig1_t0a lig1_t0b --pair-out adapted/out/dais/lig1_null \
        --pseudo-null

Every run writes its scientific CSV/NPZ outputs first, a deterministic
``run_fingerprint.json`` (SHA-256 of those outputs + static run metadata)
and finally ``params_pydais.json`` with timings/versions/provenance.  The
fingerprint is the byte-identity evidence for reruns; the params JSON
intentionally contains wall-clock timings and a UTC timestamp and is not
expected to be byte-identical across reruns.  No file is ever deleted.

Validation status (D-2): pseudo-null output is a MACHINERY CHECK, never
method validation (no water control and no t1 repeat exist).

References: Koseki et al. 2025 (J. Chem. Inf. Model. 65:5567,
doi:10.1021/acs.jcim.4c02111) and the DAIS paper (Comput. Struct.
Biotechnol. J. 21:2950, doi:10.1016/j.csbj.2023.05.009).  Clean-room
implementation except the flagged D-6 R-consult in ``idscore.py``.
"""

import argparse
import hashlib
import json
import logging
import os
import time

import numpy as np

from adapted.common import io, provenance
from adapted.common.constants import (
    ADMIT_GATE,
    FEAT_DIMS,
    ID_GRID_POINTS,
    LOWESS_FRAC,
    MAD_K_OUT,
    MAD_SCALE,
    N_ARM_FRAMES,
    OVERLAP_ACCEPT,
    RIPS_MAX_EDGE_LENGTH_A,
    SIMPLEX_TREE_MAX_DIM,
)
from adapted.pydais import ca_frames, idscore, pair as pair_mod, residues
from adapted.pydais import ph_gudhi, track

logger = logging.getLogger(__name__)

MACHINERY_LABEL = (
    "MACHINERY CHECK -- pseudo-null (two disjoint subsets of one t0 arm); "
    "NOT method validation (DECISIONS D-2: no water control and no t1 "
    "repeat exist).")


def sha256_file(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def m2_constants():
    """Static M2 constants recorded in fingerprints/provenance."""
    return {
        "FEAT_DIMS": list(FEAT_DIMS),
        "RIPS_MAX_EDGE_LENGTH_A": RIPS_MAX_EDGE_LENGTH_A,
        "SIMPLEX_TREE_MAX_DIM": SIMPLEX_TREE_MAX_DIM,
        "OVERLAP_ACCEPT": OVERLAP_ACCEPT,
        "N_ARM_FRAMES": N_ARM_FRAMES,
        "ID_GRID_POINTS": ID_GRID_POINTS,
        "MAD_SCALE": MAD_SCALE,
        "MAD_K_OUT": MAD_K_OUT,
        "LOWESS_FRAC": LOWESS_FRAC,
        "ADMIT_GATE": ADMIT_GATE,
        "residue_set_mode": "union (case|intersection available)",
        "lowess_it": 0,
        "theta": "arctan2(d-b, b)",
        "r0_reference": "case-arm first matched value for both arms",
        "frame_sampling": "uniform even spacing, data-derived (D-5/D-12)",
    }


def write_fingerprint(path, files, extra=None):
    """Write a deterministic manifest of scientific outputs.

    ``files`` maps repo-relative (or output-relative) names to paths.  The
    manifest contains only sorted hashes/sizes plus static metadata, so two
    identical reruns produce byte-identical JSON.
    """
    entries = {}
    for name in sorted(files):
        file_path = files[name]
        entries[name] = {
            "sha256": sha256_file(file_path),
            "bytes": int(os.path.getsize(file_path)),
        }
    payload = {"files": entries}
    if extra:
        payload["metadata"] = extra
    parent = os.path.dirname(os.path.abspath(path))
    os.makedirs(parent, exist_ok=True)
    with open(path, "w") as handle:
        json.dump(payload, handle, indent=2, sort_keys=True)
        handle.write("\n")
    return path


def _arm_paths(out_dir, system):
    return {
        "frames": os.path.join(out_dir, "dais_frames",
                               f"{system}.npz"),
        "features_csv": os.path.join(out_dir, "dais_features.csv"),
        "feature_atoms": os.path.join(out_dir, "feature_atoms.npz"),
        "series": os.path.join(out_dir, "dais_series.npz"),
        "fingerprint": os.path.join(out_dir, "run_fingerprint.json"),
        "params": os.path.join(out_dir, "params_pydais.json"),
        "log": os.path.join(out_dir, "pydais.log"),
    }


def run_arm(system, top, trj, out_root="adapted/out/dais",
            n_frames=N_ARM_FRAMES, frame_offset=0, n_workers=None,
            quiet=False):
    """Run extraction -> PH -> tracking for one arm (Tasks 1-3)."""
    out_dir = os.path.join(out_root, system)
    os.makedirs(out_dir, exist_ok=True)
    paths = _arm_paths(out_dir, system)
    provenance.setup_logging(paths["log"], quiet=quiet)
    t_start = time.perf_counter()

    extraction = ca_frames.extract_ca_frames(
        top=top, trj=trj, out_path=paths["frames"], system=system,
        n_frames=n_frames, offset=frame_offset)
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
    wall = time.perf_counter() - t_start

    static_meta = {
        "system": system,
        "n_frames": int(len(coords)),
        "n_frames_total": int(extraction["n_frames_total"]),
        "n_ca": n_ca,
        "frame_indices": [int(i) for i in extraction["frame_indices"]],
        "frame_offset": int(frame_offset),
        "top": os.path.normpath(top),
        "trj": os.path.normpath(trj),
        "constants": m2_constants(),
        "gudhi_version": getattr(ph_gudhi.import_gudhi(), "__version__",
                                 "unknown"),
        "selection": ca_frames.CA_SELECTION,
        "n_anchor_series": len(series),
        "n_features": ph_stats["n_features"],
    }
    write_fingerprint(paths["fingerprint"], {
        "dais_frames.npz": paths["frames"],
        "dais_features.csv": paths["features_csv"],
        "feature_atoms.npz": paths["feature_atoms"],
        "dais_series.npz": paths["series"],
    }, extra=static_meta)

    params = provenance.base_run_params(
        stage="pydais_arm",
        input_paths={"top": top, "trj": trj},
        output_dir=out_dir,
        constants_dict=m2_constants(),
        extra={
            "system": system,
            "frame_indices": [int(i) for i in
                              extraction["frame_indices"]],
            "frame_offset": int(frame_offset),
            "n_frames": int(len(coords)),
            "n_frames_total": int(extraction["n_frames_total"]),
            "n_ca": n_ca,
            "n_anchor_series": len(series),
            "series_length_min": (int(min(series_lengths))
                                  if series_lengths else 0),
            "series_length_max": (int(max(series_lengths))
                                  if series_lengths else 0),
            "ph": ph_stats,
            "wall_seconds": float(wall),
            "gudhi_version": static_meta["gudhi_version"],
            "coordinate_semantics": (
                "rotated-fit upstream, coordinates as-is; merged "
                "8-replica t0 stream, no demux; weights unused (D-5/D-12)"),
            "validation_status": (
                "plumbing only; ID-score validation gated (D-2)"),
        },
    )
    provenance.write_params_json(paths["params"], params)
    logger.info("Arm %s done in %.2f s (%.3f s/frame) -> %s", system,
                wall, wall / len(coords), out_dir)
    return {"out_dir": out_dir, "paths": paths, "params": params,
            "series": series, "ph_stats": ph_stats,
            "wall_seconds": wall}


def _load_arm(out_root, system):
    out_dir = os.path.join(out_root, system)
    paths = _arm_paths(out_dir, system)
    for key in ("frames", "series"):
        if not os.path.exists(paths[key]):
            raise FileNotFoundError(
                f"arm {system!r} missing {paths[key]}; run the single-arm "
                "mode first")
    frames = ca_frames.load_ca_frames(paths["frames"])
    series_data = track.load_series(paths["series"])
    return out_dir, paths, frames, series_data


def run_pair(case_system, control_system, out_root="adapted/out/dais",
             pair_out=None, pseudo_null=False, quiet=False,
             residue_mode="union"):
    """Pair two completed arms and write ID/ID-residue handoffs."""
    if pair_out is None:
        pair_out = os.path.join(
            out_root, f"{case_system}_vs_{control_system}")
    os.makedirs(pair_out, exist_ok=True)
    log_path = os.path.join(pair_out, "pydais_pair.log")
    provenance.setup_logging(log_path, quiet=quiet)
    t_start = time.perf_counter()

    case_dir, case_paths, case_frames, case_series_data = _load_arm(
        out_root, case_system)
    ctrl_dir, ctrl_paths, ctrl_frames, ctrl_series_data = _load_arm(
        out_root, control_system)
    if len(case_frames["resids"]) != len(ctrl_frames["resids"]):
        raise ValueError(
            "case/control C-alpha counts differ "
            f"({len(case_frames['resids'])} vs "
            f"{len(ctrl_frames['resids'])}); consistent topology required "
            "(D-12)")
    if not np.array_equal(case_frames["resids"], ctrl_frames["resids"]):
        raise ValueError(
            "case/control resid vectors differ; CASE-arm numbering is "
            "authoritative and requires a consistent topology (D-12)")

    pairs = pair_mod.pair_systems(
        case_system, control_system,
        case_series_data["series"], ctrl_series_data["series"])
    scores, skipped = idscore.score_pairs(
        pairs, n_frames=case_series_data["n_frames"])

    pairs_path = os.path.join(pair_out, "dais_pairs.csv")
    pair_mod.write_pairs_csv(pairs_path, pairs)
    id_paths = idscore.write_id_outputs(pair_out, scores, skipped)
    residues_path = os.path.join(pair_out, "id_residues.csv")
    residues.write_id_residues(
        residues_path, pairs, case_frames["resids"], mode=residue_mode)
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
        "pseudo_null": bool(pseudo_null),
        "label": MACHINERY_LABEL if pseudo_null else (
            "paired ID analysis; ID-score validation gated (D-2)"),
    })
    summary_path = os.path.join(pair_out, "pair_report.json")
    with open(summary_path, "w") as handle:
        json.dump(summary, handle, indent=2, sort_keys=True)
        handle.write("\n")

    if pseudo_null:
        report_path = os.path.join(pair_out, "pseudo_null_report.md")
        _write_pseudo_null_md(report_path, summary)
    wall = time.perf_counter() - t_start

    static_meta = {
        "case": case_system,
        "control": control_system,
        "pseudo_null": bool(pseudo_null),
        "residue_mode": residue_mode,
        "case_frame_indices": [int(i) for i in
                               case_series_data["frame_indices"]],
        "control_frame_indices": [int(i) for i in
                                  ctrl_series_data["frame_indices"]],
        "constants": m2_constants(),
        "n_pairs": len(pairs),
        "n_scored": len(scores),
        "n_admitted": int(summary["n_admitted"]),
        "label": summary["label"],
    }
    fingerprint_path = os.path.join(pair_out, "run_fingerprint.json")
    write_fingerprint(fingerprint_path, {
        "dais_pairs.csv": pairs_path,
        "id_features.csv": id_paths["id_features"],
        "id_residues.csv": residues_path,
        "id_series.npz": id_paths["id_series"],
        "id_top20_positive.csv": id_paths["id_top20_positive"],
        "id_top20_negative.csv": id_paths["id_top20_negative"],
    }, extra=static_meta)

    params = provenance.base_run_params(
        stage="pydais_pair",
        input_paths={
            "case_arm": case_dir,
            "control_arm": ctrl_dir,
        },
        output_dir=pair_out,
        constants_dict=m2_constants(),
        extra={
            "case": case_system,
            "control": control_system,
            "pseudo_null": bool(pseudo_null),
            "residue_mode": residue_mode,
            "n_pairs": len(pairs),
            "n_matched": int(n_matched),
            "n_unmatched_novel": int(len(pairs) - n_matched),
            "n_scored": len(scores),
            "n_admitted": int(summary["n_admitted"]),
            "n_skipped": len(skipped),
            "distribution": summary,
            "wall_seconds": float(wall),
            "validation_status": summary["label"],
        },
    )
    provenance.write_params_json(
        os.path.join(pair_out, "params_pydais.json"), params)
    logger.info("Pair %s vs %s done in %.2f s -> %s", case_system,
                control_system, wall, pair_out)
    return {"out_dir": pair_out, "pairs": pairs, "scores": scores,
            "skipped": skipped, "summary": summary, "params": params,
            "wall_seconds": wall}


def _write_pseudo_null_md(path, summary):
    lines = [
        "# Pseudo-null report -- MACHINERY CHECK (D-2)",
        "",
        summary["label"],
        "",
        f"Case: `{summary['case']}`  |  Control: `{summary['control']}`",
        "",
        f"- Case anchors: {summary['n_case_anchors']}",
        f"- Matched pairs: {summary['n_matched']} "
        f"(novel/unmatched: {summary['n_unmatched_novel']})",
        f"- Scored: {summary['n_scored']}  |  Admitted: "
        f"{summary['n_admitted']}",
        f"- Skipped: {summary['n_skipped']}",
        "",
        "## |ID| quantiles",
        "",
        "| subset | " + " | ".join(
            str(q) for q in summary["quantiles_requested"]) + " |",
        "|---|" + "---|" * len(summary["quantiles_requested"]),
    ]
    for label in ("all", "admitted"):
        values = summary.get(f"abs_id_{label}")
        if values is None:
            cells = ["NA"] * len(summary["quantiles_requested"])
        else:
            cells = [f"{values[str(q)]:.6g}"
                     for q in summary["quantiles_requested"]]
        lines.append(f"| {label} | " + " | ".join(cells) + " |")
    lines += [
        "",
        "## Signed ID quantiles (all matched)",
        "",
        "| " + " | ".join(
            str(q) for q in summary["quantiles_requested"]) + " |",
        "|---|" + "---|" * len(summary["quantiles_requested"]),
    ]
    signed = summary.get("signed_id_all")
    cells = (["NA"] * len(summary["quantiles_requested"]) if signed is None
             else [f"{signed[str(q)]:.6g}"
                   for q in summary["quantiles_requested"]])
    lines.append("| " + " | ".join(cells) + " |")
    lines += [
        "",
        "This is not method validation.  With no water-only control and no "
        "t1 repeat (D-2), these values only demonstrate that the machinery "
        "runs end-to-end, is deterministic, and produces finite, sane-shaped "
        "outputs on two disjoint subsets of the same arm.  ID-score "
        "validation remains a documented future gate.",
        "",
    ]
    with open(path, "w") as handle:
        handle.write("\n".join(lines))
    return path


def build_parser():
    parser = argparse.ArgumentParser(
        description="pydais C-alpha PH / tracking / ID machinery (M2)")
    parser.add_argument("--system", help="arm name (output subdir)")
    parser.add_argument("--top", help="topology PDB")
    parser.add_argument("--trj", help="trajectory XTC")
    parser.add_argument("--n-frames", type=int, default=N_ARM_FRAMES,
                        help=f"uniform frame count (default {N_ARM_FRAMES})")
    parser.add_argument(
        "--frame-offset", type=int, default=0,
        help="phase offset for even sampling (pseudo-null B uses "
             "n_frames_total // (2*n_frames), e.g. 30 for lig1/500)")
    parser.add_argument("--n-workers", type=int, default=None,
                        help="PH workers (memory-capped regardless)")
    parser.add_argument("--out-root", default=os.path.join(
        "adapted", "out", "dais"))
    parser.add_argument("--pair", nargs=2, metavar=("CASE", "CONTROL"),
                        help="pair two completed arm names")
    parser.add_argument("--pair-out", default=None,
                        help="pair output dir (default <out-root>/A_vs_B)")
    parser.add_argument("--pseudo-null", action="store_true",
                        help="label the pair report as a D-2 machinery "
                             "check (disjoint subsets of one arm)")
    parser.add_argument("--residue-mode",
                        choices=residues.RESIDUE_SET_MODES,
                        default="union")
    parser.add_argument("--quiet", action="store_true",
                        help="suppress console logging (file log remains)")
    return parser


def main(argv=None):
    parser = build_parser()
    args = parser.parse_args(argv)
    if args.pair:
        return run_pair(
            args.pair[0], args.pair[1], out_root=args.out_root,
            pair_out=args.pair_out, pseudo_null=args.pseudo_null,
            quiet=args.quiet, residue_mode=args.residue_mode)
    missing = [name for name in ("system", "top", "trj")
               if getattr(args, name) is None]
    if missing:
        parser.error(
            f"single-arm mode requires --{', --'.join(missing)} "
            "(or use --pair A B)")
    return run_arm(
        system=args.system, top=args.top, trj=args.trj,
        out_root=args.out_root, n_frames=args.n_frames,
        frame_offset=args.frame_offset, n_workers=args.n_workers,
        quiet=args.quiet)


if __name__ == "__main__":  # pragma: no cover
    main()