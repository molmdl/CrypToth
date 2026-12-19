"""Stage-2 orchestrator: apo control + REAL weighted-primary comparison.

CLI (from repo root, GUDHI only via PYTHONPATH)::

    PYTHONPATH=tmp/gudhi_pkg python -u -m adapted.pilot.run_real \
        --stage apo-arms
    PYTHONPATH=tmp/gudhi_pkg python -u -m adapted.pilot.run_real \
        --stage apo-null
    PYTHONPATH=tmp/gudhi_pkg python -u -m adapted.pilot.run_real \
        --stage inventory
    PYTHONPATH=tmp/gudhi_pkg python -u -m adapted.pilot.run_real \
        --stage real
    PYTHONPATH=tmp/gudhi_pkg python -u -m adapted.pilot.run_real \
        --stage sidecar
    PYTHONPATH=tmp/gudhi_pkg python -u -m adapted.pilot.run_real \
        --stage ff
    PYTHONPATH=tmp/gudhi_pkg python -u -m adapted.pilot.run_real \
        --stage rerun-check
    PYTHONPATH=tmp/gudhi_pkg python -u -m adapted.pilot.run_real \
        --stage inventory-check
    PYTHONPATH=tmp/gudhi_pkg python -u -m adapted.pilot.run_real \
        --stage report
    PYTHONPATH=tmp/gudhi_pkg python -u -m adapted.pilot.run_real \
        --stage finalize

``--stage all`` runs T1-T6 in plan order (apo-arms, apo-null, inventory,
real, sidecar, ff, report); the T7 stages and ``finalize`` run after.
Every stage writes its provenance JSON last in its own output directory;
``params_real.json`` is the final whole-stage artifact (D-10).

Labels (D-15): ``real_weighted_primary`` / ``uniform_mirror_sidecar`` /
``apo_vs_apo_machinery_null``; stage-1 ``machinery_null*`` labels remain
frozen.  The real result is single-case-run (t0) and is NEVER presented
as multi-run FF averaging.

References: Koseki et al. 2025 (J. Chem. Inf. Model. 65:5567,
doi:10.1021/acs.jcim.4c02111) and the DAIS paper (Comput. Struct.
Biotechnol. J. 21:2950, doi:10.1016/j.csbj.2023.05.009).  Clean-room
orchestration; not derived from AGPL sources.  Deviations: weighted
primary vs the unweighted published method (D-5 -> D-15 section 1),
LOWESS smoothing (D-3), 3.5 A radii (D-4), GUDHI backend (D-7), and the
apo cMD control substitution (D-2 un-postpone / D-15 section 6).
"""

import argparse
import csv
import json
import logging
import os
import re

import numpy as np

from adapted.common import io, provenance
from adapted.common.constants import (
    ADMIT_GATE,
    ID_RETENTION_MIN,
    MULTIRUN_SD_DROP,
    N_ARM_FRAMES,
)
from adapted.pydais.run import m2_constants, sha256_file
from adapted.weighting.run import hotspot_residues_path

from adapted.control import arms as arms_mod
from adapted.control import pairs as pairs_mod

logger = logging.getLogger(__name__)

ALL_LIGS = tuple(f"lig{i}" for i in range(1, 11))
NEW_CASE_LIGS = tuple(
    lig for lig in ALL_LIGS if lig not in ("lig1", "lig8"))

CONTROL_ROOT = arms_mod.CONTROL_ROOT
REAL_ROOT = arms_mod.REAL_ROOT
FULLSET_ROOT = os.path.join("adapted", "out", "pilot", "fullset")
MERGED_HOTSPOTS = os.path.join(FULLSET_ROOT, "hotspots.csv")
MERGED_RESIDUES = os.path.join(FULLSET_ROOT, "hotspot_residues.csv")
MERGED_VOXELS = os.path.join(FULLSET_ROOT, "hotspot_voxels.npz")
SPOT_PROBE = os.path.join(FULLSET_ROOT, "spot_probe.csv")

REAL_PAIR_LABEL = "real_weighted_primary"
UNIFORM_PAIR_LABEL = "uniform_mirror_sidecar"
APO_NULL_LABEL = "apo_vs_apo_machinery_null"

RUN_LABELS = {
    ("real_weighted", "admitted", "merged"):
        "real_weighted_admitted",
    ("real_weighted", "unfiltered", "merged"):
        "real_weighted_unfiltered",
    ("uniform_mirror_sidecar", "admitted", "merged"):
        "real_uniform_admitted",
    ("uniform_mirror_sidecar", "unfiltered", "merged"):
        "real_uniform_unfiltered",
    ("real_weighted", "admitted", "premerge"):
        "real_weighted_admitted_premerge",
    ("real_weighted", "unfiltered", "premerge"):
        "real_weighted_unfiltered_premerge",
}

STAGE_DOC = os.path.join("adaptplans", "2_apo_control")
REPORT_FULL = os.path.join(STAGE_DOC, "REPORT-FULL.md")
REPORT_BRIEF = os.path.join(STAGE_DOC, "REPORT-BRIEF.md")
FLOWCHARTS = os.path.join(STAGE_DOC, "FLOWCHARTS.md")


def _write_json(path, payload):
    parent = os.path.dirname(os.path.abspath(path))
    os.makedirs(parent, exist_ok=True)
    with open(path, "w") as handle:
        json.dump(payload, handle, indent=2, sort_keys=True,
                  default=pairs_mod._json_default)
        handle.write("\n")
    return path


def _write_csv(path, rows, fieldnames):
    parent = os.path.dirname(os.path.abspath(path))
    os.makedirs(parent, exist_ok=True)
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames,
                                extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)
    return path


def _read_json(path):
    with open(path) as handle:
        return json.load(handle)


def _pair_dir(lig, kind):
    return os.path.join(REAL_ROOT, lig, kind)


def _construct_path():
    return os.path.join(CONTROL_ROOT, "apo_construct_check.json")


def _require_construct():
    path = _construct_path()
    if not os.path.exists(path):
        raise FileNotFoundError(
            f"{path} missing; run --stage apo-arms first")
    check = _read_json(path)
    if not check.get("matches_inventory"):
        raise ValueError(
            "apo construct/inventory check is not all-true; STOP before "
            "any pairing (D-15)")
    return check


def _inventory_path():
    return os.path.join(REAL_ROOT, "stage1_inventory.json")


def stage1_inventory_files():
    """The 28 immutable stage-1 inputs stage 2 reads (plan section T3)."""
    files = []
    for lig in ("lig1", "lig8"):
        base = os.path.join(arms_mod.WEIGHTING_ROOT, f"{lig}_w0a")
        files.append(os.path.join(base, "dais_series.npz"))
        files.append(os.path.join(base, "params_pydais.json"))
    for lig in ALL_LIGS:
        files.append(os.path.join(
            arms_mod.DAIS_ROOT, f"{lig}_t0a", "dais_series.npz"))
    files.extend([MERGED_HOTSPOTS, MERGED_RESIDUES, MERGED_VOXELS,
                  SPOT_PROBE])
    for lig in ALL_LIGS:
        files.append(hotspot_residues_path(lig))
    missing = [path for path in files if not os.path.exists(path)]
    if missing:
        raise FileNotFoundError(
            f"stage-1 inventory inputs missing: {missing}")
    if len(files) != 28:
        raise AssertionError(
            f"stage-1 inventory must contain 28 files (got {len(files)})")
    return files


def stage_inventory():
    """Hash every reused stage-1 input BEFORE any pairing stage."""
    files = stage1_inventory_files()
    entries = {}
    for path in files:
        entries[path] = {
            "sha256": sha256_file(path),
            "bytes": int(os.path.getsize(path)),
        }
    payload = {
        "n_files": len(entries),
        "files": entries,
        "groups": {
            "m5_weighted_arms": 4,
            "uniform_t0a_series": 10,
            "fullset_tables": 4,
            "per_lig_premerge_residue_tables": 10,
        },
        "note": (
            "Stage-1 inputs are immutable for stage 2 (D-15).  SHA-256 "
            "baseline recorded before pairing; verified by "
            "--stage inventory-check."),
    }
    path = _inventory_path()
    os.makedirs(os.path.dirname(path), exist_ok=True)
    _write_json(path, payload)
    logger.info("stage-1 inventory: %d files hashed -> %s",
                len(entries), path)
    return payload


def _require_inventory():
    path = _inventory_path()
    if not os.path.exists(path):
        raise FileNotFoundError(
            f"{path} missing; run --stage inventory before pairing")
    return _read_json(path)


def stage_inventory_check():
    before = _require_inventory()
    files = {}
    all_identical = True
    for path, entry in sorted(before["files"].items()):
        after = sha256_file(path)
        identical = after == entry["sha256"]
        files[path] = {
            "before": entry["sha256"],
            "after": after,
            "identical": bool(identical),
        }
        all_identical = all_identical and identical
    payload = {"files": files, "all_identical": bool(all_identical),
               "n_files": len(files)}
    path = os.path.join(REAL_ROOT, "stage1_inventory_check.json")
    _write_json(path, payload)
    if not all_identical:
        raise ValueError(
            "stage-1 immutability check FAILED; STOP and report")
    logger.info("stage-1 inventory check: %d/%d identical",
                sum(1 for f in files.values() if f["identical"]),
                len(files))
    return payload


def _write_control_params(extra=None):
    payload = {
        "apo_topology": arms_mod.APO_TOP,
        "apo_trajectory": arms_mod.APO_TRJ,
        "arms": list(arms_mod.APO_SYSTEMS),
        "inventory_frames": arms_mod.APO_INVENTORY_FRAMES,
        "provenance": arms_mod.APO_PROVENANCE,
        "constants": m2_constants(),
    }
    if extra:
        payload.update(extra)
    params = provenance.base_run_params(
        stage="apo_control_stage",
        input_paths={"apo_top": arms_mod.APO_TOP,
                     "apo_trj": arms_mod.APO_TRJ},
        output_dir=CONTROL_ROOT,
        constants_dict=m2_constants(),
        extra=payload,
    )
    return provenance.write_params_json(
        os.path.join(CONTROL_ROOT, "params_control.json"), params)


def stage_apo_arms(force_arms=False, n_workers=None, quiet=False):
    check = arms_mod.apo_construct_check()
    _write_json(_construct_path(), check)
    logger.info("apo construct check: %s", check)
    results = {}
    for name in arms_mod.APO_SYSTEMS:
        results[name] = arms_mod.build_apo_arm(
            name, n_workers=n_workers, force=force_arms, quiet=quiet)
    offsets, _ = arms_mod.apo_arm_index_sets(
        check["apo_frames_total"], N_ARM_FRAMES)
    _write_control_params({
        "construct_check": check,
        "apo_offsets": offsets,
        "arm_reuse": {name: results[name]["reused"]
                     for name in results},
    })
    provenance.setup_logging(
        os.path.join(CONTROL_ROOT, "control_console.log"), quiet=quiet)
    logger.info("apo-arms stage complete: %s", {
        name: results[name]["paths"]["out_dir"] for name in results})
    return results


def stage_apo_null(quiet=False):
    _require_construct()
    out_dir = os.path.join(CONTROL_ROOT, "apo_null")
    result = pairs_mod.pair_arms(
        case_root=CONTROL_ROOT,
        case_system="apo_null_a",
        ctrl_root=CONTROL_ROOT,
        ctrl_system="apo_null_b",
        out_dir=out_dir,
        comparison=APO_NULL_LABEL,
        weighted_primary=False,
        machinery_validation=True,
        residue_mode="union",
        case_arm_origin=arms_mod.CASE_ARM_ORIGIN_NULL,
        quiet=quiet,
    )
    pairs_mod.write_apo_null_report(
        os.path.join(out_dir, "apo_null_report.md"), result["summary"])
    _write_control_params({
        "apo_null": {
            "pair_dir": out_dir,
            "comparison": APO_NULL_LABEL,
            "n_scored": result["summary"]["n_scored"],
            "n_admitted": result["summary"]["n_admitted"],
            "retention": result["retention"],
        },
    })
    provenance.setup_logging(
        os.path.join(CONTROL_ROOT, "control_console.log"), quiet=quiet)
    logger.info("apo-null stage complete -> %s", out_dir)
    return result


def stage_real(force_arms=False, n_workers=None, quiet=False):
    _require_construct()
    _require_inventory()
    results = {}
    for lig in ALL_LIGS:
        case = arms_mod.build_case_arm(
            lig, n_workers=n_workers, force=force_arms, quiet=quiet)
        case_root = arms_mod.case_root_for(lig)
        out_dir = _pair_dir(lig, "dais_pair_real")
        pair_result = pairs_mod.pair_arms(
            case_root=case_root,
            case_system=f"{lig}_w0a",
            ctrl_root=CONTROL_ROOT,
            ctrl_system="apo_ctrl",
            out_dir=out_dir,
            comparison=REAL_PAIR_LABEL,
            weighted_primary=True,
            machinery_validation=False,
            residue_mode="union",
            case_arm_origin=case["origin"],
            quiet=quiet,
            case_picks_path=case.get("picks_path"),
        )
        results[lig] = {"case": case, "pair": pair_result}
        logger.info(
            "%s REAL weighted-primary: scored=%d admitted=%d retained "
            "admitted=%d unfiltered=%d",
            lig, pair_result["summary"]["n_scored"],
            pair_result["summary"]["n_admitted"],
            pair_result["retention"]["n_retained_admitted"],
            pair_result["retention"]["n_retained_unfiltered"])
    provenance.setup_logging(
        os.path.join(REAL_ROOT, "real_console.log"), quiet=quiet)
    logger.info("real stage complete for %d probes", len(results))
    return results


def stage_sidecar(quiet=False):
    _require_construct()
    _require_inventory()
    results = {}
    for lig in ALL_LIGS:
        out_dir = _pair_dir(lig, "dais_pair_uniform_sidecar")
        pair_result = pairs_mod.pair_arms(
            case_root=arms_mod.DAIS_ROOT,
            case_system=f"{lig}_t0a",
            ctrl_root=CONTROL_ROOT,
            ctrl_system="apo_ctrl",
            out_dir=out_dir,
            comparison=UNIFORM_PAIR_LABEL,
            weighted_primary=False,
            machinery_validation=False,
            residue_mode="union",
            case_arm_origin=arms_mod.CASE_ARM_ORIGIN_UNIFORM,
            quiet=quiet,
        )
        results[lig] = pair_result
        logger.info(
            "%s uniform sidecar: scored=%d admitted=%d retained "
            "admitted=%d unfiltered=%d",
            lig, pair_result["summary"]["n_scored"],
            pair_result["summary"]["n_admitted"],
            pair_result["retention"]["n_retained_admitted"],
            pair_result["retention"]["n_retained_unfiltered"])
    provenance.setup_logging(
        os.path.join(REAL_ROOT, "real_console.log"), quiet=quiet)
    logger.info("sidecar stage complete for %d probes", len(results))
    return results


def _join_specs(lig):
    """Six FF joins per probe (T5), with exact §3 run labels."""
    real_pair = _pair_dir(lig, "dais_pair_real")
    sidecar_pair = _pair_dir(lig, "dais_pair_uniform_sidecar")
    premerge = hotspot_residues_path(lig)
    return [
        {
            "comparison": "real_weighted", "filter": "admitted",
            "join": "merged", "out": "ff_merged_admitted",
            "id_features": os.path.join(
                real_pair, "dais_admitted", "id_features.csv"),
            "id_residues": os.path.join(
                real_pair, "dais_admitted", "id_residues.csv"),
            "hotspots": MERGED_RESIDUES, "pair_dir": real_pair,
        },
        {
            "comparison": "real_weighted", "filter": "unfiltered",
            "join": "merged", "out": "ff_merged_unfiltered",
            "id_features": os.path.join(real_pair, "id_features.csv"),
            "id_residues": os.path.join(real_pair, "id_residues.csv"),
            "hotspots": MERGED_RESIDUES, "pair_dir": real_pair,
        },
        {
            "comparison": "uniform_mirror_sidecar", "filter": "admitted",
            "join": "merged", "out": "ff_uniform_sidecar_admitted",
            "id_features": os.path.join(
                sidecar_pair, "dais_admitted", "id_features.csv"),
            "id_residues": os.path.join(
                sidecar_pair, "dais_admitted", "id_residues.csv"),
            "hotspots": MERGED_RESIDUES, "pair_dir": sidecar_pair,
        },
        {
            "comparison": "uniform_mirror_sidecar",
            "filter": "unfiltered", "join": "merged",
            "out": "ff_uniform_sidecar_unfiltered",
            "id_features": os.path.join(
                sidecar_pair, "id_features.csv"),
            "id_residues": os.path.join(
                sidecar_pair, "id_residues.csv"),
            "hotspots": MERGED_RESIDUES, "pair_dir": sidecar_pair,
        },
        {
            "comparison": "real_weighted", "filter": "admitted",
            "join": "premerge", "out": "ff_premerge_admitted",
            "id_features": os.path.join(
                real_pair, "dais_admitted", "id_features.csv"),
            "id_residues": os.path.join(
                real_pair, "dais_admitted", "id_residues.csv"),
            "hotspots": premerge, "pair_dir": real_pair,
        },
        {
            "comparison": "real_weighted", "filter": "unfiltered",
            "join": "premerge", "out": "ff_premerge_unfiltered",
            "id_features": os.path.join(real_pair, "id_features.csv"),
            "id_residues": os.path.join(real_pair, "id_residues.csv"),
            "hotspots": premerge, "pair_dir": real_pair,
        },
    ]


def stage_ff(quiet=True):
    merged_long = []
    premerge_long = []
    summary_rows = []
    for lig in ALL_LIGS:
        lig_dir = os.path.join(REAL_ROOT, lig)
        for spec in _join_specs(lig):
            run_label = RUN_LABELS[(
                spec["comparison"], spec["filter"], spec["join"])]
            ff_dir = os.path.join(lig_dir, spec["out"])
            pairs_mod.run_ff_join(
                id_features_csv=spec["id_features"],
                id_residues_csv=spec["id_residues"],
                hotspot_residues_csv=spec["hotspots"],
                run_label=run_label,
                out_dir=ff_dir,
                quiet=quiet,
            )
            pair_report = _read_json(
                os.path.join(spec["pair_dir"], "pair_report.json"))
            row = pairs_mod.join_summary_row(
                lig=lig,
                comparison=spec["comparison"],
                filter_name=spec["filter"],
                join_kind=spec["join"],
                ff_dir=ff_dir,
                id_features_csv=spec["id_features"],
                hotspot_residues_csv=spec["hotspots"],
                pair_report=pair_report,
            )
            summary_rows.append(row)
            long_rows = pairs_mod.ff_long_rows(
                lig, spec["comparison"], spec["filter"], ff_dir)
            if spec["join"] == "merged":
                merged_long.extend(long_rows)
            else:
                premerge_long.extend(long_rows)
            logger.info(
                "%s %s/%s/%s: spots=%d nonzero=%d total_count=%d "
                "zero=%d",
                lig, spec["comparison"], spec["filter"], spec["join"],
                row["n_spots_table"], row["n_nonzero_ff_spots"],
                row["total_count"], row["n_zero_count_spots"])

    merged_dir = os.path.join(REAL_ROOT, "ff_merged")
    os.makedirs(merged_dir, exist_ok=True)
    long_fields = ["lig", "comparison", "filter", "spot_id", "count",
                   "ave_score", "cor_score", "run"]
    _write_csv(os.path.join(merged_dir, "ff_scores_merged_by_probe.csv"),
               merged_long, long_fields)
    _write_csv(os.path.join(merged_dir, "ff_scores_premerge_by_probe.csv"),
               premerge_long, long_fields)

    primary_long = [
        row for row in merged_long
        if row["comparison"] == "real_weighted"]
    ranked = pairs_mod.rank_ff_rows(
        primary_long, MERGED_HOTSPOTS,
        os.path.join(merged_dir, "ff_ranked.csv"))

    summary_fields = [
        "lig", "comparison", "filter", "join", "n_spots_table",
        "n_retained_features", "n_nonzero_ff_spots", "total_count",
        "max_abs_id_retained", "n_zero_count_spots", "calibration_flag",
        "ff_dir",
    ]
    _write_csv(os.path.join(merged_dir, "ff_join_summary.csv"),
               summary_rows, summary_fields)
    zero_map = {
        "|".join([row["lig"], row["comparison"], row["filter"],
                  row["join"]]): row["zero_count_spot_ids"]
        for row in summary_rows
    }
    _write_json(os.path.join(merged_dir, "ff_join_summary.json"), {
        "rows": summary_rows,
        "zero_count_spots": zero_map,
        "n_rows": len(summary_rows),
        "merged_long_rows": len(merged_long),
        "premerge_long_rows": len(premerge_long),
        "ranked_rows": len(ranked),
    })

    expected_merged = len(ALL_LIGS) * 2 * 2 * 52
    if len(merged_long) != expected_merged:
        raise AssertionError(
            f"merged long rows {len(merged_long)} != {expected_merged}")
    primary_rows = [
        row for row in merged_long
        if row["comparison"] == "real_weighted"
        and row["filter"] == "admitted"]
    if len(primary_rows) != 520:
        raise AssertionError(
            f"primary merged rows {len(primary_rows)} != 520")
    provenance.setup_logging(
        os.path.join(REAL_ROOT, "real_console.log"), quiet=quiet)
    logger.info(
        "ff stage complete: %d merged long rows, %d premerge rows, "
        "%d ranked rows", len(merged_long), len(premerge_long),
        len(ranked))
    return {"merged_long": merged_long, "premerge_long": premerge_long,
            "summary": summary_rows, "ranked": ranked}


def _apo_null_quantiles(pair_report):
    return {
        "n_case_anchors": pair_report["n_case_anchors"],
        "n_matched": pair_report["n_matched"],
        "n_scored": pair_report["n_scored"],
        "n_admitted": pair_report["n_admitted"],
        "n_retained_admitted": pair_report["retention"][
            "n_retained_admitted"],
        "n_retained_unfiltered": pair_report["retention"][
            "n_retained_unfiltered"],
        "abs_id_all": pair_report.get("abs_id_all"),
        "abs_id_admitted": pair_report.get("abs_id_admitted"),
        "calibration_flag": pair_report["retention"]["calibration_flag"],
    }


def stage_report(quiet=False):
    """Assemble id_quantiles/real_summary/real_report + fill all markers."""
    _require_construct()
    merged_dir = os.path.join(REAL_ROOT, "ff_merged")

    # ---- id_quantiles.csv (42 rows: 21 pairs x 2 subsets) -------------
    quantile_rows = []
    apo_report = _read_json(
        os.path.join(CONTROL_ROOT, "apo_null", "pair_report.json"))
    apo_id_rows = io.read_table(
        os.path.join(CONTROL_ROOT, "apo_null", "id_features.csv"),
        "id_features")
    for subset in ("all", "admitted"):
        quantile_rows.append(pairs_mod.quantile_csv_row(
            "apo", APO_NULL_LABEL,
            os.path.join(CONTROL_ROOT, "apo_null"), subset, apo_id_rows,
            retention=apo_report["retention"]))
    pair_reports = {"apo": apo_report}
    for lig in ALL_LIGS:
        for kind, comparison in (
                ("dais_pair_real", REAL_PAIR_LABEL),
                ("dais_pair_uniform_sidecar", UNIFORM_PAIR_LABEL)):
            pair_dir = _pair_dir(lig, kind)
            report = _read_json(os.path.join(pair_dir, "pair_report.json"))
            pair_reports[(lig, comparison)] = report
            id_rows = io.read_table(
                os.path.join(pair_dir, "id_features.csv"),
                "id_features")
            for subset in ("all", "admitted"):
                quantile_rows.append(pairs_mod.quantile_csv_row(
                    lig, comparison, pair_dir, subset, id_rows,
                    retention=report["retention"]))
    quantile_fields = [
        "lig", "comparison", "pair_dir", "subset", "n", "q0", "q25",
        "q50", "q75", "q90", "q95", "q99", "q100", "n_admitted",
        "n_retained_admitted", "n_retained_unfiltered",
        "calibration_flag",
    ]
    _write_csv(os.path.join(REAL_ROOT, "id_quantiles.csv"),
               quantile_rows, quantile_fields)
    if len(quantile_rows) != 42:
        raise AssertionError(
            f"id_quantiles rows {len(quantile_rows)} != 42")

    # ---- real_summary.csv/.json ---------------------------------------
    ff_summary_rows = list(csv.DictReader(
        open(os.path.join(merged_dir, "ff_join_summary.csv"))))
    ff_by_key = {
        (row["lig"], row["comparison"], row["filter"], row["join"]): row
        for row in ff_summary_rows
    }
    probe_rows = []
    for lig in ALL_LIGS:
        real = pair_reports[(lig, REAL_PAIR_LABEL)]
        uniform = pair_reports[(lig, UNIFORM_PAIR_LABEL)]
        real_adm_ff = ff_by_key[
            (lig, "real_weighted", "admitted", "merged")]
        real_unf_ff = ff_by_key[
            (lig, "real_weighted", "unfiltered", "merged")]
        row = {
            "lig": lig,
            "real_n_case_anchors": real["n_case_anchors"],
            "real_n_matched": real["n_matched"],
            "real_n_scored": real["n_scored"],
            "real_n_admitted": real["n_admitted"],
            "real_n_retained_admitted": real["retention"][
                "n_retained_admitted"],
            "real_n_retained_unfiltered": real["retention"][
                "n_retained_unfiltered"],
            "real_max_abs_id_admitted": real["retention"][
                "max_abs_id_admitted"],
            "real_calibration_flag": real["retention"][
                "calibration_flag"],
            "uniform_n_scored": uniform["n_scored"],
            "uniform_n_admitted": uniform["n_admitted"],
            "uniform_n_retained_admitted": uniform["retention"][
                "n_retained_admitted"],
            "uniform_n_retained_unfiltered": uniform["retention"][
                "n_retained_unfiltered"],
            "uniform_max_abs_id_admitted": uniform["retention"][
                "max_abs_id_admitted"],
            "uniform_calibration_flag": uniform["retention"][
                "calibration_flag"],
            "merged_nonzero_ff_real_admitted": int(
                real_adm_ff["n_nonzero_ff_spots"]),
            "merged_total_count_real_admitted": int(
                real_adm_ff["total_count"]),
            "merged_nonzero_ff_real_unfiltered": int(
                real_unf_ff["n_nonzero_ff_spots"]),
            "merged_total_count_real_unfiltered": int(
                real_unf_ff["total_count"]),
        }
        probe_rows.append(row)
    demux_trigger = all(
        row["real_n_retained_admitted"] == 0 for row in probe_rows)
    calibration_probes = [
        row["lig"] for row in probe_rows
        if row["real_calibration_flag"] == pairs_mod.CALIBRATION_NEEDED]
    for row in probe_rows:
        row["demux_revisit_trigger"] = bool(demux_trigger)
    summary_fields = ["lig"] + [
        key for key in probe_rows[0] if key not in ("lig",)]
    _write_csv(os.path.join(REAL_ROOT, "real_summary.csv"),
               probe_rows, summary_fields)
    real_summary = {
        "comparison": REAL_PAIR_LABEL,
        "sidecar_comparison": UNIFORM_PAIR_LABEL,
        "n_probes": len(ALL_LIGS),
        "n_real_pairs": len(ALL_LIGS),
        "n_sidecar_pairs": len(ALL_LIGS),
        "labels": {
            "real": REAL_PAIR_LABEL,
            "sidecar": UNIFORM_PAIR_LABEL,
            "apo_null": APO_NULL_LABEL,
            "stage1": ["machinery_null", "machinery_null_weighted"],
        },
        "demux_revisit_trigger": bool(demux_trigger),
        "calibration_needed_probes": calibration_probes,
        "n_calibration_needed": len(calibration_probes),
        "apo_null": _apo_null_quantiles(apo_report),
        "probes": {row["lig"]: row for row in probe_rows},
        "id_retention_min": float(ID_RETENTION_MIN),
        "admit_gate": float(ADMIT_GATE),
        "note": (
            "Real weighted-primary vs apo control; uniform mirror is a "
            "labeled sidecar.  Single case run (t0); NOT multi-run FF "
            "averaging (awaits t1/t2/t3).  Constants unchanged; D-15 "
            "section 4 contingency is report-and-flag only."),
    }
    _write_json(os.path.join(REAL_ROOT, "real_summary.json"),
                real_summary)

    # ---- real_report.md (auto tables; no marker strings) --------------
    report_path = os.path.join(REAL_ROOT, "real_report.md")
    _write_real_report(report_path, real_summary, pair_reports,
                       merged_dir)

    # ---- fill the three stage-2 documents -----------------------------
    fill_values = _compute_fill_values(
        real_summary, apo_report, merged_dir, pair_reports)
    _write_json(os.path.join(REAL_ROOT, "report_fill_values.json"),
                fill_values)
    _fill_documents(fill_values)
    provenance.setup_logging(
        os.path.join(REAL_ROOT, "real_console.log"), quiet=quiet)
    logger.info(
        "report stage complete: 42 quantile rows, %d calibration-flagged "
        "probes, demux_revisit_trigger=%s", len(calibration_probes),
        demux_trigger)
    return real_summary


def _fmt(value, spec=".6g"):
    if value is None:
        return "n/a"
    return format(float(value), spec)


def _top_ranked(merged_dir, filter_name, n=10):
    """Top rows of one filter across probes by Cor.Score (ties: rank/lig/spot).

    ``ff_ranked.csv`` ranks within each (lig, filter); for the report's
    overall headline we select the strongest per-probe sites by Cor.Score
    rather than taking the first rows of an all-zero tie block.
    """
    path = os.path.join(merged_dir, "ff_ranked.csv")
    rows = [row for row in csv.DictReader(open(path))
            if row["filter"] == filter_name]
    rows.sort(key=lambda row: (
        -float(row["cor_score"]), int(row["rank"]), row["lig"],
        int(row["spot_id"])))
    return rows[:n]


def _write_real_report(path, real_summary, pair_reports, merged_dir):
    lines = [
        "# Stage-2 REAL case-vs-control report (weighted primary)",
        "",
        "Labels: `real_weighted_primary` (headline), "
        "`uniform_mirror_sidecar` (validation traceability), "
        "`apo_vs_apo_machinery_null` (machinery only).  Stage-1 "
        "`machinery_null*` labels are frozen.  Case side is one production "
        "repeat (t0); these are NOT multi-run FF averages.",
        "",
        "## Apo-vs-apo machinery null",
        "",
        f"Case `apo_null_a` vs control `apo_null_b`: "
        f"{real_summary['apo_null']['n_case_anchors']} anchors, "
        f"{real_summary['apo_null']['n_matched']} matched, "
        f"{real_summary['apo_null']['n_scored']} scored, "
        f"{real_summary['apo_null']['n_admitted']} admitted, retained "
        f"admitted {real_summary['apo_null']['n_retained_admitted']} / "
        f"unfiltered {real_summary['apo_null']['n_retained_unfiltered']}.",
        "",
        "| subset | n | q0 | q25 | q50 | q75 | q90 | q95 | q99 | q100 |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for subset, key in (("all", "abs_id_all"),
                        ("admitted", "abs_id_admitted")):
        values = real_summary["apo_null"][key]
        cells = ["n/a"] * 8 if values is None else [
            _fmt(values[str(q)]) for q in
            (0.0, 0.25, 0.5, 0.75, 0.9, 0.95, 0.99, 1.0)]
        lines.append(
            f"| {subset} | "
            f"{real_summary['apo_null']['n_scored'] if subset == 'all' else real_summary['apo_null']['n_admitted']} "
            "| " + " | ".join(cells) + " |")
    lines += [
        "",
        "The apo null is expected to be SMALL, not exactly zero: finite "
        "sampling, the GUDHI vertex-set location proxy, short tracks and "
        "LOWESS smoothing all produce non-zero ID on control-vs-control "
        "data.  It is machinery sanity only (D-15 section 2).",
        "",
        "## Per-probe ID retention and calibration",
        "",
        "| lig | comparison | n_scored | n_admitted | retained admitted "
        "| retained unfiltered | admitted |ID| median | admitted |ID| max "
        "| calibration |",
        "|---|---|---:|---:|---:|---:|---:|---:|---|",
    ]
    for lig in ALL_LIGS:
        for kind, comparison in (
                ("dais_pair_real", REAL_PAIR_LABEL),
                ("dais_pair_uniform_sidecar", UNIFORM_PAIR_LABEL)):
            report = pair_reports[(lig, comparison)]
            abs_adm = report.get("abs_id_admitted") or {}
            lines.append(
                f"| {lig} | {comparison} | {report['n_scored']} | "
                f"{report['n_admitted']} | "
                f"{report['retention']['n_retained_admitted']} | "
                f"{report['retention']['n_retained_unfiltered']} | "
                f"{_fmt(abs_adm.get('0.5'))} | "
                f"{_fmt(abs_adm.get('1.0'))} | "
                f"{report['retention']['calibration_flag']} |")
    lines += [
        "",
        f"Probes flagged `calibration_needed_D8` (real weighted primary): "
        f"{', '.join(real_summary['calibration_needed_probes']) or 'none'} "
        f"({real_summary['n_calibration_needed']}/10).  "
        f"D-15 section 3 demux revisit trigger: "
        f"{'FIRED' if real_summary['demux_revisit_trigger'] else 'not fired'} "
        "(all 10 real retained-admitted sets empty).  "
        "`ID_RETENTION_MIN` and `ADMIT_GATE` were NOT modified; the "
        "unfiltered join is the labeled informative sidecar (D-15 section "
        "4), never the primary method mirror.",
        "",
        "## FF joins against the 52 merged fullset hotspots",
        "",
        "| lig | filter | nonzero FF spots | total Count | retained "
        "features | max |ID| retained | zero-count spots |",
        "|---|---|---:|---:|---:|---:|---:|",
    ]
    ff_rows = list(csv.DictReader(
        open(os.path.join(merged_dir, "ff_join_summary.csv"))))
    for row in ff_rows:
        if row["comparison"] != "real_weighted" or row["join"] != "merged":
            continue
        lines.append(
            f"| {row['lig']} | {row['filter']} | "
            f"{row['n_nonzero_ff_spots']} | {row['total_count']} | "
            f"{row['n_retained_features']} | "
            f"{_fmt(float(row['max_abs_id_retained']))} | "
            f"{row['n_zero_count_spots']} |")
    lines += [
        "",
        "Every merged join emitted all 52 spots; zero-count spots are "
        "logged in `ff_join_summary.json` and never dropped.",
        "",
        "## Top-ranked merged hotspots (real weighted primary)",
        "",
    ]
    for filter_name in ("admitted", "unfiltered"):
        lines += [
            f"### {filter_name}",
            "",
            "| rank | spot_id | Cor.Score | Count | n_voxels | "
            "probe_types |",
            "|---:|---:|---:|---:|---:|---|",
        ]
        for row in _top_ranked(merged_dir, filter_name, 10):
            lines.append(
                f"| {row['rank']} | {row['spot_id']} | "
                f"{_fmt(float(row['cor_score']))} | {row['count']} | "
                f"{row['n_voxels']} | {row['probe_types']} |")
        lines.append("")
    lines += [
        "## Verification",
        "",
        "See `rerun_check.json` (lig3_w0a fingerprint rebuild), "
        "`stage1_inventory_check.json` (28-file stage-1 SHA-256 rehash), "
        "`test_suite_stage2.log` (full stdlib-unittest suite), and "
        "`params_real.json` (whole-stage provenance, written last).",
        "",
    ]
    with open(path, "w") as handle:
        handle.write("\n".join(lines))
    return path


def _test_suite_total():
    path = os.path.join(REAL_ROOT, "test_suite_stage2.log")
    if not os.path.exists(path):
        return None
    text = open(path).read()
    match = re.search(r"Ran\s+(\d+)\s+tests?", text)
    ok = bool(re.search(r"^OK\s*$", text, re.M))
    return {"n_tests": int(match.group(1)) if match else None, "ok": ok}


def _compute_fill_values(real_summary, apo_report, merged_dir,
                         pair_reports):
    construct = _read_json(_construct_path())
    ff_rows = list(csv.DictReader(
        open(os.path.join(merged_dir, "ff_join_summary.csv"))))
    real_adm = [row for row in ff_rows
                if row["comparison"] == "real_weighted"
                and row["filter"] == "admitted"
                and row["join"] == "merged"]
    real_unf = [row for row in ff_rows
                if row["comparison"] == "real_weighted"
                and row["filter"] == "unfiltered"
                and row["join"] == "merged"]
    ranked_adm = _top_ranked(merged_dir, "admitted", 10)
    ranked_unf = _top_ranked(merged_dir, "unfiltered", 10)
    rerun_path = os.path.join(REAL_ROOT, "rerun_check.json")
    rerun = _read_json(rerun_path) if os.path.exists(rerun_path) else None
    inv_path = os.path.join(REAL_ROOT, "stage1_inventory_check.json")
    inv = _read_json(inv_path) if os.path.exists(inv_path) else None
    suite = _test_suite_total()

    per_probe_real = ", ".join(
        f"{lig}: {real_summary['probes'][lig]['real_n_retained_admitted']}"
        f"/{real_summary['probes'][lig]['real_n_retained_unfiltered']}"
        for lig in ALL_LIGS)
    per_probe_uniform = ", ".join(
        f"{lig}: {real_summary['probes'][lig]['uniform_n_retained_admitted']}"
        f"/{real_summary['probes'][lig]['uniform_n_retained_unfiltered']}"
        for lig in ALL_LIGS)
    nonzero_adm = ", ".join(
        f"{row['lig']}={row['n_nonzero_ff_spots']}"
        f" (Count {row['total_count']})" for row in real_adm)
    nonzero_unf = ", ".join(
        f"{row['lig']}={row['n_nonzero_ff_spots']}"
        f" (Count {row['total_count']})" for row in real_unf)
    top3_adm = ", ".join(
        f"{row['lig']} spot {row['spot_id']} (Cor.Score "
        f"{_fmt(float(row['cor_score']))}, rank {row['rank']})"
        for row in ranked_adm[:3])
    top3_unf = ", ".join(
        f"{row['lig']} spot {row['spot_id']} (Cor.Score "
        f"{_fmt(float(row['cor_score']))})" for row in ranked_unf[:3])
    abs_adm = apo_report.get("abs_id_admitted") or {}
    abs_all = apo_report.get("abs_id_all") or {}
    null_quantiles = (
        "all q0/q25/q50/q75/q90/q95/q99/q100 = "
        + "/".join(_fmt(abs_all.get(str(q))) for q in
                   (0.0, 0.25, 0.5, 0.75, 0.9, 0.95, 0.99, 1.0))
        + "; admitted = "
        + "/".join(_fmt(abs_adm.get(str(q))) for q in
                   (0.0, 0.25, 0.5, 0.75, 0.9, 0.95, 0.99, 1.0)))
    real_medians = ", ".join(
        f"{lig} med {_fmt((pair_reports[(lig, REAL_PAIR_LABEL)].get('abs_id_admitted') or {}).get('0.5'))}"
        f"/max {_fmt((pair_reports[(lig, REAL_PAIR_LABEL)].get('abs_id_admitted') or {}).get('1.0'))}"
        for lig in ALL_LIGS)
    uniform_medians = ", ".join(
        f"{lig} med {_fmt((pair_reports[(lig, UNIFORM_PAIR_LABEL)].get('abs_id_admitted') or {}).get('0.5'))}"
        f"/max {_fmt((pair_reports[(lig, UNIFORM_PAIR_LABEL)].get('abs_id_admitted') or {}).get('1.0'))}"
        for lig in ALL_LIGS)
    suite_text = (
        "not yet run" if suite is None else
        f"{suite['n_tests']} tests, {'OK' if suite['ok'] else 'FAIL'}")
    rerun_text = (
        "not yet run" if rerun is None else
        f"identical={str(rerun['identical']).lower()} "
        f"(per-file {rerun['per_file']})")
    inv_text = (
        "not yet run" if inv is None else
        f"all_identical={str(inv['all_identical']).lower()} "
        f"({inv['n_files']} files)")
    apo_null_ladder = (
        f"n_scored {apo_report['n_scored']}, n_admitted "
        f"{apo_report['n_admitted']}; all median/max "
        f"{_fmt(abs_all.get('0.5'))}/{_fmt(abs_all.get('1.0'))}; "
        f"admitted median/max {_fmt(abs_adm.get('0.5'))}/"
        f"{_fmt(abs_adm.get('1.0'))}; finite, sane-shaped, deterministic "
        "machinery output (expected SMALL, not exactly zero)")
    real_headline_ladder = (
        "10/10 real weighted-primary pairs; retained admitted/unfiltered: "
        + per_probe_real
        + f"; {real_summary['n_calibration_needed']}/10 calibration-flagged"
        + "; demux trigger "
        + ("FIRED" if real_summary["demux_revisit_trigger"]
           else "not fired"))
    verification_ladder = (
        f"rerun identical={str(rerun['identical']).lower() if rerun else 'pending'}"
        f"; stage-1 inventory all_identical="
        f"{str(inv['all_identical']).lower() if inv else 'pending'} "
        f"({inv['n_files'] if inv else 28} files); suite {suite_text}")
    return {
        "apo_null_ladder": apo_null_ladder,
        "real_headline_ladder": real_headline_ladder,
        "verification_ladder": verification_ladder,
        "apo_null_brief_escaped": (
            f"n_scored {apo_report['n_scored']}; n_admitted "
            f"{apo_report['n_admitted']}; admitted \\|ID\\| median "
            f"{_fmt(abs_adm.get('0.5'))}, max {_fmt(abs_adm.get('1.0'))}"),
        "construct": (
            f"matches_inventory={str(construct['matches_inventory']).lower()}"
            f"; n_ca {construct['n_ca_apo']}/{construct['n_ca_lig1']}; "
            f"resid {construct['resid_min']}-{construct['resid_max']}; "
            f"C-alpha resname sequence identical="
            f"{str(construct['same_ca_resname_sequence']).lower()}; "
            f"{construct['apo_frames_total']} frames = 8 x 10,001 @ "
            f"100.0 ps; HETATM {construct['n_hetatm_apo']}"),
        "apo_null_brief": (
            f"n_scored {apo_report['n_scored']}; n_admitted "
            f"{apo_report['n_admitted']}; admitted |ID| median "
            f"{_fmt(abs_adm.get('0.5'))}, max {_fmt(abs_adm.get('1.0'))}"),
        "apo_null_full_escaped": (
            f"n_case_anchors {apo_report['n_case_anchors']}, n_matched "
            f"{apo_report['n_matched']}, n_scored "
            f"{apo_report['n_scored']}, n_admitted "
            f"{apo_report['n_admitted']}, n_skipped "
            f"{apo_report['n_skipped']}; retained admitted "
            f"{apo_report['retention']['n_retained_admitted']} / "
            f"unfiltered "
            f"{apo_report['retention']['n_retained_unfiltered']}.  "
            f"Quantiles {null_quantiles}.  Machinery sanity on control "
            f"data: finite and deterministic, expected SMALL not zero; "
            f"the ideal \\|ID\\|=0 limit is not the pass bar (D-15 section 2)."),
        "apo_null_full": (
            f"n_case_anchors {apo_report['n_case_anchors']}, n_matched "
            f"{apo_report['n_matched']}, n_scored "
            f"{apo_report['n_scored']}, n_admitted "
            f"{apo_report['n_admitted']}, n_skipped "
            f"{apo_report['n_skipped']}; retained admitted "
            f"{apo_report['retention']['n_retained_admitted']} / "
            f"unfiltered "
            f"{apo_report['retention']['n_retained_unfiltered']}.  "
            f"Quantiles {null_quantiles}.  Machinery sanity on control "
            f"data: finite and deterministic, expected SMALL not zero; "
            f"the ideal |ID|=0 limit is not the pass bar (D-15 section 2)."),
        "real_pairs_brief": (
            "10/10 probes paired and schema-validated; every pair labeled "
            "real_weighted_primary with pseudo_null=false, "
            "machinery_validation=false; lig1/lig8 = stage-1 M5 reuse, "
            "lig2-lig7/lig9/lig10 = stage-2 builds"),
        "real_headline_full": (
            "10/10 real weighted-primary pairs completed (case ligN_w0a "
            "vs control apo_ctrl); retained admitted/unfiltered per probe "
            f"{per_probe_real}; {real_summary['n_calibration_needed']}/10 "
            "probes flagged calibration_needed_D8; demux revisit trigger "
            f"{'FIRED' if real_summary['demux_revisit_trigger'] else 'not fired'}"),
        "retained_brief": (
            f"admitted/unfiltered per probe {per_probe_real}; "
            f"{real_summary['n_calibration_needed']} of 10 probes flagged "
            "calibration_needed_D8"),
        "demux_brief": (
            "fired (all 10 real retained-admitted sets are empty)"
            if real_summary["demux_revisit_trigger"] else
            "not fired (at least one real retained-admitted set is "
            "non-empty)"),
        "ff_brief": (
            f"520/520 primary merged rows (10 x 52, zero-count kept); "
            f"nonzero-FF admitted spots per probe: {nonzero_adm}; "
            f"unfiltered: {nonzero_unf}"),
        "ff_full": (
            f"Primary real_weighted_admitted merged joins: {nonzero_adm}.  "
            f"Unfiltered informative sidecar: {nonzero_unf}.  Top-10 "
            f"admitted ranking: "
            + "; ".join(
                f"{row['lig']} rank {row['rank']} spot {row['spot_id']} "
                f"Cor.Score {_fmt(float(row['cor_score']))} "
                f"(Count {row['count']}, n_voxels {row['n_voxels']}, "
                f"probes {row['probe_types']})"
                for row in ranked_adm)
            + f".  Unfiltered top-3: {top3_unf}.  Zero-count spots are "
            "emitted and logged in ff_join_summary.json, never dropped."),
        "top3_brief": (
            f"admitted: {top3_adm}; unfiltered: {top3_unf}"),
        "determinism_brief": (
            f"lig3_w0a rerun {rerun_text}; suite {suite_text} "
            "(104 pre-existing + new)"),
        "verification_full": (
            f"rerun_check.json: {rerun_text}; "
            f"stage1_inventory_check.json: {inv_text}; full unittest "
            f"suite: {suite_text} (104 pre-existing + new); logs "
            "adapted/out/real/test_suite_stage2.log and "
            "adapted/out/real/rerun_check.json"),
        "real_quantiles_full": (
            "Per probe (n_scored, n_admitted, retained admitted, retained "
            "unfiltered, admitted |ID| median/max, flag): "
            + "; ".join(
                f"{lig}: {real_summary['probes'][lig]['real_n_scored']}, "
                f"{real_summary['probes'][lig]['real_n_admitted']}, "
                f"{real_summary['probes'][lig]['real_n_retained_admitted']}, "
                f"{real_summary['probes'][lig]['real_n_retained_unfiltered']}, "
                f"med {_fmt((pair_reports[(lig, REAL_PAIR_LABEL)].get('abs_id_admitted') or {}).get('0.5'))}, "
                f"max {_fmt((pair_reports[(lig, REAL_PAIR_LABEL)].get('abs_id_admitted') or {}).get('1.0'))}, "
                f"{real_summary['probes'][lig]['real_calibration_flag']}"
                for lig in ALL_LIGS)
            + f".  Admitted median/max by probe: {real_medians}.  "
            f"Contingency outcome: "
            f"{real_summary['n_calibration_needed']}/10 probes have empty "
            "real retained-admitted sets and are flagged "
            "calibration_needed_D8; demux revisit trigger "
            f"{'FIRED' if real_summary['demux_revisit_trigger'] else 'not fired'}."),
        "uniform_quantiles_full": (
            "Per probe (n_scored, n_admitted, retained admitted, retained "
            "unfiltered, admitted |ID| median/max, flag): "
            + "; ".join(
                f"{lig}: {real_summary['probes'][lig]['uniform_n_scored']}, "
                f"{real_summary['probes'][lig]['uniform_n_admitted']}, "
                f"{real_summary['probes'][lig]['uniform_n_retained_admitted']}, "
                f"{real_summary['probes'][lig]['uniform_n_retained_unfiltered']}, "
                f"med {_fmt((pair_reports[(lig, UNIFORM_PAIR_LABEL)].get('abs_id_admitted') or {}).get('0.5'))}, "
                f"max {_fmt((pair_reports[(lig, UNIFORM_PAIR_LABEL)].get('abs_id_admitted') or {}).get('1.0'))}, "
                f"{real_summary['probes'][lig]['uniform_calibration_flag']}"
                for lig in ALL_LIGS)
            + f".  Admitted median/max by probe: {uniform_medians}.  "
            "Agreement/divergence with weighted primary: "
            + (
                "the same all-probes calibration sparsity"
                if all(
                    real_summary['probes'][lig]
                    ['uniform_calibration_flag']
                    == pairs_mod.CALIBRATION_NEEDED for lig in ALL_LIGS)
                else "calibration flags differ by probe"
            )
            + "; the uniform mirror is validation traceability, not the "
            "headline result."),
        "calibration_full": (
            "Probes flagged calibration_needed_D8 (real weighted primary): "
            f"{', '.join(real_summary['calibration_needed_probes']) or 'none'}"
            "; uniform-sidecar flagged probes: "
            + (", ".join(
                lig for lig in ALL_LIGS
                if real_summary['probes'][lig]
                ['uniform_calibration_flag']
                == pairs_mod.CALIBRATION_NEEDED) or "none")
            + ".  ID_RETENTION_MIN = 5.0 and ADMIT_GATE = 0.05 were NOT "
            "modified (constants.py untouched).  All-probes-empty "
            "condition: "
            + ("FIRED" if real_summary["demux_revisit_trigger"]
               else "not fired")
            + "; the D-15 section 3 demux revisit trigger is flagged for a "
            "future user decision and was NOT acted on.  The unfiltered "
            "join is the labeled informative sidecar (D-15 section 4)."),
        "flow_real_counts": per_probe_real,
        "flow_uniform_counts": per_probe_uniform,
        "flow_calibration": (
            f"{real_summary['n_calibration_needed']}/10 real probes; "
            + (", ".join(real_summary['calibration_needed_probes'])
               or "none")
            + f"; demux trigger "
            f"{'FIRED' if real_summary['demux_revisit_trigger'] else 'not fired'}"),
        "flow_null": (
            f"scored {apo_report['n_scored']}, admitted "
            f"{apo_report['n_admitted']}; all median/max "
            f"{_fmt(abs_all.get('0.5'))}/{_fmt(abs_all.get('1.0'))}; "
            f"admitted median/max {_fmt(abs_adm.get('0.5'))}/"
            f"{_fmt(abs_adm.get('1.0'))}"),
        "flow_real_quantiles": real_medians,
        "flow_uniform_quantiles": uniform_medians,
        "flow_nonzero": (
            "admitted: " + ", ".join(
                f"{row['lig']}={row['n_nonzero_ff_spots']}"
                for row in real_adm)
            + "; unfiltered: " + ", ".join(
                f"{row['lig']}={row['n_nonzero_ff_spots']}"
                for row in real_unf)),
        "flow_top": f"admitted: {top3_adm}; unfiltered: {top3_unf}",
        "flow_determinism": rerun_text,
        "flow_suite": suite_text,
        "flow_real_quantiles_table": per_probe_real,
        "flow_uniform_table": per_probe_uniform,
        "flow_nonzero_table": (
            "admitted " + ", ".join(
                f"{row['lig']}={row['n_nonzero_ff_spots']}"
                for row in real_adm)
            + "; unfiltered " + ", ".join(
                f"{row['lig']}={row['n_nonzero_ff_spots']}"
                for row in real_unf)),
        "flow_top_table": (
            "admitted " + ", ".join(
                f"{row['lig']} spot {row['spot_id']}="
                f"{_fmt(float(row['cor_score']))}"
                for row in ranked_adm[:3])
            + "; unfiltered " + ", ".join(
                f"{row['lig']} spot {row['spot_id']}="
                f"{_fmt(float(row['cor_score']))}"
                for row in ranked_unf[:3])),
        "flow_calibration_table": (
            f"{real_summary['n_calibration_needed']}/10 ("
            + (", ".join(real_summary['calibration_needed_probes'])
               or "none") + ")"),
    }


def _replace_markers(text, replacements):
    pattern = re.compile(r"\[FILL:.*?\]|\[TBD by executor\]", re.S)
    matches = list(pattern.finditer(text))
    if len(matches) != len(replacements):
        raise AssertionError(
            f"marker count {len(matches)} != replacements "
            f"{len(replacements)}")
    pieces = []
    last = 0
    for match, replacement in zip(matches, replacements):
        if "[FILL:" in replacement or "[TBD by executor]" in replacement:
            raise ValueError("replacement contains a marker string")
        pieces.append(text[last:match.start()])
        pieces.append(replacement)
        last = match.end()
    pieces.append(text[last:])
    return "".join(pieces)


def _fill_documents(values):
    full_replacements = [
        values["apo_null_ladder"],
        values["real_headline_ladder"],
        values["verification_ladder"],
        values["apo_null_full"],
        values["real_quantiles_full"],
        values["uniform_quantiles_full"],
        values["calibration_full"],
        values["ff_full"],
        values["verification_full"],
    ]
    brief_replacements = [
        values["construct"],
        values["apo_null_brief_escaped"],
        values["real_pairs_brief"],
        values["retained_brief"],
        values["demux_brief"],
        values["ff_brief"],
        values["top3_brief"],
        values["determinism_brief"],
    ]
    flow_replacements = [
        values["flow_real_counts"],
        values["flow_calibration"],
        values["flow_null"],
        values["flow_real_quantiles"],
        values["flow_uniform_quantiles"],
        values["flow_nonzero"],
        values["flow_top"],
        values["flow_null"],
        values["flow_real_quantiles_table"],
        values["flow_calibration_table"],
        values["flow_uniform_table"],
        values["flow_nonzero_table"],
        values["flow_top_table"],
        values["flow_determinism"],
        values["flow_suite"],
    ]
    for path, replacements in (
            (REPORT_FULL, full_replacements),
            (REPORT_BRIEF, brief_replacements),
            (FLOWCHARTS, flow_replacements)):
        text = open(path).read()
        updated = _replace_markers(text, replacements)
        with open(path, "w") as handle:
            handle.write(updated)
        logger.info("filled %d markers in %s", len(replacements), path)
    # Final invariant: no marker survives in the three documents.
    for path in (REPORT_FULL, REPORT_BRIEF, FLOWCHARTS):
        text = open(path).read()
        if re.search(r"\[FILL: |\[TBD by executor\]", text):
            raise AssertionError(f"unfilled marker remains in {path}")
    return True


def stage_rerun_check(n_workers=None, quiet=False):
    """Rebuild lig3_w0a and compare static arm fingerprints (T7)."""
    source_dir = os.path.join(REAL_ROOT, "lig3_w0a")
    rerun_root = os.path.join(REAL_ROOT, "rerun_check")
    source_fp = os.path.join(source_dir, "run_fingerprint.json")
    if not os.path.exists(source_fp):
        raise FileNotFoundError(
            f"{source_fp} missing; run --stage real first")
    arms_mod.build_case_arm(
        "lig3", out_root=rerun_root, n_workers=n_workers, force=True,
        quiet=quiet, write_picks=False)
    rerun_fp = os.path.join(rerun_root, "lig3_w0a",
                            "run_fingerprint.json")
    source_payload = _read_json(source_fp)
    rerun_payload = _read_json(rerun_fp)
    key_map = {
        "dais_frames": "dais_frames.npz",
        "dais_features": "dais_features.csv",
        "feature_atoms": "feature_atoms.npz",
        "dais_series": "dais_series.npz",
    }
    per_file = {}
    for short, name in key_map.items():
        per_file[short] = bool(
            source_payload["files"][name]["sha256"]
            == rerun_payload["files"][name]["sha256"])
    identical = bool(
        open(source_fp, "rb").read() == open(rerun_fp, "rb").read())
    result = {
        "lig": "lig3",
        "source_dir": source_dir,
        "rerun_dir": os.path.join(rerun_root, "lig3_w0a"),
        "identical": identical,
        "fingerprints": {
            "source_sha256": sha256_file(source_fp),
            "rerun_sha256": sha256_file(rerun_fp),
        },
        "per_file": per_file,
    }
    _write_json(os.path.join(REAL_ROOT, "rerun_check.json"), result)
    if not identical or not all(per_file.values()):
        raise ValueError(
            "lig3_w0a rerun fingerprint mismatch; STOP and report")
    logger.info("rerun-check lig3_w0a: identical=%s per_file=%s",
                identical, per_file)
    return result


def stage_finalize():
    """Write ``params_real.json`` LAST for the whole stage (D-10)."""
    inventory = _require_inventory()
    rerun_path = os.path.join(REAL_ROOT, "rerun_check.json")
    inv_check_path = os.path.join(REAL_ROOT, "stage1_inventory_check.json")
    summary_path = os.path.join(REAL_ROOT, "real_summary.json")
    extra = {
        "stage": "stage2_apo_control_real",
        "output_dirs": [CONTROL_ROOT, REAL_ROOT],
        "stages": [
            "apo-arms", "apo-null", "inventory", "real", "sidecar",
            "ff", "rerun-check", "inventory-check", "report",
            "finalize",
        ],
        "ligands": list(ALL_LIGS),
        "labels": {
            "real": REAL_PAIR_LABEL,
            "sidecar": UNIFORM_PAIR_LABEL,
            "apo_null": APO_NULL_LABEL,
            "stage1_frozen": [
                "machinery_null", "machinery_null_weighted"],
        },
        "constants": {
            "ID_RETENTION_MIN": float(ID_RETENTION_MIN),
            "ADMIT_GATE": float(ADMIT_GATE),
            "MULTIRUN_SD_DROP": float(MULTIRUN_SD_DROP),
            "N_ARM_FRAMES": int(N_ARM_FRAMES),
            "m2": m2_constants(),
        },
        "stage1_inventory": {
            "path": _inventory_path(),
            "n_files": inventory["n_files"],
        },
        "stage1_inventory_check": (
            _read_json(inv_check_path)
            if os.path.exists(inv_check_path) else None),
        "rerun_check": (
            _read_json(rerun_path) if os.path.exists(rerun_path) else None),
        "real_summary": (
            _read_json(summary_path)
            if os.path.exists(summary_path) else None),
        "test_suite": _test_suite_total(),
        "apo_provenance": arms_mod.APO_PROVENANCE,
        "weighted_primary_note": (
            "WHAM-stratified case arm vs uniform apo cMD control "
            "(D-15 section 1); NOT multi-run FF averaging."),
    }
    params = provenance.base_run_params(
        stage="stage2_real_final",
        input_paths={
            "apo_top": arms_mod.APO_TOP,
            "apo_trj": arms_mod.APO_TRJ,
            "stage1_inventory": _inventory_path(),
            "merged_hotspot_residues": MERGED_RESIDUES,
        },
        output_dir=REAL_ROOT,
        constants_dict={
            "ID_RETENTION_MIN": float(ID_RETENTION_MIN),
            "ADMIT_GATE": float(ADMIT_GATE),
            "MULTIRUN_SD_DROP": float(MULTIRUN_SD_DROP),
            "N_ARM_FRAMES": int(N_ARM_FRAMES),
        },
        extra=extra,
    )
    path = os.path.join(REAL_ROOT, "params_real.json")
    provenance.write_params_json(path, params)
    logger.info("params_real.json written last -> %s", path)
    return params


def build_parser():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--stage",
        choices=[
            "apo-arms", "apo-null", "inventory", "real", "sidecar",
            "ff", "report", "rerun-check", "inventory-check",
            "finalize", "all",
        ],
        required=True)
    parser.add_argument("--force-arms", action="store_true",
                        help="rebuild arms even when reusable")
    parser.add_argument("--n-workers", type=int, default=None,
                        help="PH workers (memory-capped regardless)")
    parser.add_argument("--quiet", action="store_true",
                        help="suppress console logging (file logs remain)")
    return parser


def main(argv=None):
    args = build_parser().parse_args(argv)
    logging.basicConfig(level=logging.INFO)
    if args.stage == "apo-arms":
        return stage_apo_arms(args.force_arms, args.n_workers, args.quiet)
    if args.stage == "apo-null":
        return stage_apo_null(args.quiet)
    if args.stage == "inventory":
        return stage_inventory()
    if args.stage == "real":
        return stage_real(args.force_arms, args.n_workers, args.quiet)
    if args.stage == "sidecar":
        return stage_sidecar(args.quiet)
    if args.stage == "ff":
        return stage_ff(args.quiet)
    if args.stage == "report":
        return stage_report(args.quiet)
    if args.stage == "rerun-check":
        return stage_rerun_check(args.n_workers, args.quiet)
    if args.stage == "inventory-check":
        return stage_inventory_check()
    if args.stage == "finalize":
        return stage_finalize()
    if args.stage == "all":
        stage_apo_arms(args.force_arms, args.n_workers, args.quiet)
        stage_apo_null(args.quiet)
        stage_inventory()
        stage_real(args.force_arms, args.n_workers, args.quiet)
        stage_sidecar(args.quiet)
        stage_ff(args.quiet)
        return stage_report(args.quiet)
    raise AssertionError(args.stage)


if __name__ == "__main__":
    main()