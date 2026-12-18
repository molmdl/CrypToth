"""Uniform-vs-weighted divergence report for the M5 pilot (lig1 + lig8).

Writes ``adapted/out/weighting/uniform_vs_weighted.md`` with, per ligand:

* ESS of the full WHAM stream vs the two picked subsets;
* |ID| quantiles for the weighted pair vs the EXISTING uniform
  t0a/t0b pseudo-null report under ``adapted/out/dais/`` (where one
  exists -- lig8's M4 robustness pass produced only the t0a arm, so no
  uniform lig8 ID baseline exists);
* FF delta / rank-shift tables (weighted extension vs the uniform
  published-method mirror);
* the explicit D-5 statement and the RE-SWEEP advisory.
"""

import argparse
import json
import logging
import os

import numpy as np
import pandas as pd

from adapted.common import io
from adapted.weighting.run import (
    LIGANDS,
    OUT_ROOT,
    RUN_LABEL,
    UNIFORM_RUN_LABEL,
    existing_uniform_ff_path,
    existing_uniform_pair_report,
    existing_uniform_unfiltered_ff_path,
)
from adapted.weighting.subsample import ess
from adapted.weighting.weighted_ff import read_ff_scores_weighted

logger = logging.getLogger(__name__)

ID_QUANTILE_LEVELS = (0.0, 0.25, 0.5, 0.75, 0.9, 0.95, 0.99, 1.0)


def abs_id_quantiles(rows, admitted_only=False):
    """NumPy-linear |ID| quantiles (M2/M4 convention)."""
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


def _fmt(value, spec=".6g"):
    if value is None:
        return "n/a"
    return format(float(value), spec)


def _rank(series):
    return series.rank(ascending=False, method="min").astype(int)


def ff_delta_table(weighted, uniform, uniform_label):
    """Per-hotspot weighted-vs-uniform FF delta and rank shift."""
    left = weighted[["spot_id", "count", "ave_score", "cor_score",
                     "ff_score_weighted"]].copy()
    left = left.rename(columns={
        "count": "count_weighted",
        "ave_score": "ave_score_weighted",
        "cor_score": "cor_score_weighted",
    })
    right = uniform[["spot_id", "count", "ave_score", "cor_score"]].copy()
    right = right.rename(columns={
        "count": "count_uniform",
        "ave_score": "ave_score_uniform",
        "cor_score": "cor_score_uniform",
    })
    merged = left.merge(right, on="spot_id", how="outer",
                        validate="one_to_one").fillna(0.0)
    merged["delta_ff"] = (merged["ff_score_weighted"]
                          - merged["cor_score_uniform"])
    merged["rank_weighted"] = _rank(merged["ff_score_weighted"])
    merged["rank_uniform"] = _rank(merged["cor_score_uniform"])
    # Positive shift = the hotspot moved UP under the weighted extension.
    merged["rank_shift"] = merged["rank_uniform"] - merged["rank_weighted"]
    merged["uniform_source"] = uniform_label
    return merged.sort_values("spot_id").reset_index(drop=True)


def _quantile_table(weighted_q, uniform_q, title):
    lines = [f"**{title}**", "", "| quantile | weighted | uniform |",
             "|---|---|---|"]
    for level in ID_QUANTILE_LEVELS:
        key = str(level)
        w = None if weighted_q is None else weighted_q["values"].get(key)
        u = None if uniform_q is None else uniform_q["values"].get(key)
        lines.append(f"| {key} | {_fmt(w)} | {_fmt(u)} |")
    lines.append("")
    return lines


def _delta_markdown(delta):
    lines = [
        "| spot_id | FF weighted | FF uniform | delta | rank weighted "
        "| rank uniform | rank shift | Count_w | Count_u |",
        "|---|---|---|---|---|---|---|---|---|",
    ]
    for row in delta.to_dict(orient="records"):
        lines.append(
            f"| {int(row['spot_id'])} "
            f"| {_fmt(row['ff_score_weighted'])} "
            f"| {_fmt(row['cor_score_uniform'])} "
            f"| {_fmt(row['delta_ff'])} "
            f"| {int(row['rank_weighted'])} "
            f"| {int(row['rank_uniform'])} "
            f"| {int(row['rank_shift']):+d} "
            f"| {_fmt(row['count_weighted'])} "
            f"| {_fmt(row['count_uniform'])} |")
    lines.append("")
    return lines


def build_report(out_root=OUT_ROOT, ligs=LIGANDS):
    """Build the markdown report and return ``(path, context)``."""
    os.makedirs(out_root, exist_ok=True)
    lines = [
        "# M5 uniform vs WHAM-weighted variant (lig1 + lig8)",
        "",
        "Label: **machinery_null_weighted** -- no water controls exist; "
        "this is a variant comparison, NOT method validation.",
        "",
        "The **weighted** column is the M5 methodological extension "
        "(DECISIONS D-5): WHAM acceptance weights enter DAIS frame "
        "subsampling and FF counting.  The **uniform** column is the "
        "published-method mirror (D-5 uniform mirror first).  Weighted "
        "numbers never replace the uniform mirror; both are reported "
        "side-by-side.",
        "",
    ]
    context = {"out_root": out_root, "ligands": {}}

    for lig in ligs:
        lig_dir = os.path.join(out_root, lig)
        weighted_path = os.path.join(lig_dir, "ff_scores_weighted.csv")
        same_picks_path = os.path.join(lig_dir, "ff_scores_uniform.csv")
        picks_path = os.path.join(lig_dir, "picks.json")
        pair_report_path = os.path.join(
            out_root, f"{lig}_w0_pair", "pair_report.json")
        if not os.path.exists(weighted_path):
            raise FileNotFoundError(
                f"missing weighted FF for {lig}: {weighted_path}; run "
                "`python -m adapted.weighting.run` first")

        weighted = read_ff_scores_weighted(weighted_path)
        same_picks = pd.read_csv(same_picks_path)
        with open(picks_path) as handle:
            picks = json.load(handle)
        with open(pair_report_path) as handle:
            weighted_pair = json.load(handle)

        uniform_path = existing_uniform_ff_path(lig)
        uniform_pair_path = existing_uniform_pair_report(lig)
        if uniform_path is not None:
            uniform = pd.read_csv(uniform_path)
            uniform_label = os.path.normpath(uniform_path)
        else:
            uniform = same_picks
            uniform_label = (
                f"{os.path.normpath(same_picks_path)} (same weighted-arm "
                "picks, equal hit weights; no M4 uniform t0a/t0b FF table "
                "exists for this ligand)")
        delta = ff_delta_table(weighted, uniform, uniform_label)
        same_delta = ff_delta_table(
            weighted, same_picks, os.path.normpath(same_picks_path))

        # M4-style unfiltered sidecar (no admitted pre-filter).
        weighted_unf_path = os.path.join(
            lig_dir, "ff_scores_weighted_unfiltered.csv")
        uniform_unf_path = os.path.join(
            lig_dir, "ff_scores_uniform_unfiltered.csv")
        weighted_unf = read_ff_scores_weighted(weighted_unf_path)
        same_picks_unf = pd.read_csv(uniform_unf_path)
        existing_unf_path = existing_uniform_unfiltered_ff_path(lig)
        if existing_unf_path is not None:
            uniform_unf = pd.read_csv(existing_unf_path)
            uniform_unf_label = os.path.normpath(existing_unf_path)
        else:
            uniform_unf = same_picks_unf
            uniform_unf_label = (
                f"{os.path.normpath(uniform_unf_path)} (same weighted-arm "
                "picks, equal hit weights; no M4 uniform unfiltered table "
                "exists for this ligand)")
        delta_unf = ff_delta_table(weighted_unf, uniform_unf,
                                   uniform_unf_label)
        same_delta_unf = ff_delta_table(
            weighted_unf, same_picks_unf,
            os.path.normpath(uniform_unf_path))

        lines += [
            f"## {lig}",
            "",
            "### Effective sample size (WHAM stream)",
            "",
            "| subset | ESS |",
            "|---|---|",
            f"| full stream ({picks['n_frames']} frames) "
            f"| {_fmt(picks['ess_full'])} |",
            f"| picked w0a ({picks['n_picks_per_arm']} frames) "
            f"| {_fmt(picks['ess_picked_w0a'])} |",
            f"| picked w0b ({picks['n_picks_per_arm']} frames) "
            f"| {_fmt(picks['ess_picked_w0b'])} |",
            "",
            "ESS is scale-invariant, `(sum w)^2/sum(w^2)`; the picked "
            "subsets are renormalized by the same formula, so full and "
            "picked values are directly comparable.",
            "",
            "### |ID| quantiles (weighted pair vs existing uniform "
            "t0a/t0b report)",
            "",
        ]
        weighted_rows = io.read_table(
            os.path.join(out_root, f"{lig}_w0_pair", "id_features.csv"),
            "id_features")
        weighted_q_all = abs_id_quantiles(weighted_rows, admitted_only=False)
        weighted_q_adm = abs_id_quantiles(weighted_rows, admitted_only=True)
        if uniform_pair_path is not None:
            with open(uniform_pair_path) as handle:
                uniform_pair = json.load(handle)
            uniform_q_all = uniform_pair.get("abs_id_all")
            uniform_q_adm = uniform_pair.get("abs_id_admitted")
            if uniform_q_all is not None:
                uniform_q_all = {"values": uniform_q_all}
            if uniform_q_adm is not None:
                uniform_q_adm = {"values": uniform_q_adm}
            lines.append(
                f"Existing uniform report: `{os.path.normpath(uniform_pair_path)}` "
                f"({uniform_pair.get('case')} vs "
                f"{uniform_pair.get('control')}).")
        else:
            uniform_q_all = None
            uniform_q_adm = None
            lines.append(
                "No existing uniform t0a/t0b ID report exists for this "
                "ligand (M4 lig8 robustness pass ran the t0a arm only); "
                "uniform columns are n/a.")
        lines.append("")
        lines += _quantile_table(weighted_q_all, uniform_q_all,
                                 "all scored pairs")
        lines += _quantile_table(weighted_q_adm, uniform_q_adm,
                                 "admitted pairs only")

        lines += [
            "### FF delta (weighted extension vs uniform mirror)",
            "",
            f"Uniform source: `{uniform_label}`.",
            "",
        ]
        lines += _delta_markdown(delta)
        moved = delta.loc[delta["delta_ff"].abs() > 0.0, "spot_id"]
        shifted = delta.loc[delta["rank_shift"] != 0, "spot_id"]
        lines += [
            f"Hotspots with any FF change: "
            f"{', '.join(str(int(s)) for s in moved) or 'none'}; "
            f"rank shifts: "
            f"{', '.join(str(int(s)) for s in shifted) or 'none'}.",
            "",
            "Same-picks uniform baseline (equal hit weights on the SAME "
            "weighted arms; isolates the FF-formula effect from the "
            "frame-pick effect):",
            "",
        ]
        lines += _delta_markdown(same_delta)
        if not (weighted["ff_score_weighted"].abs() > 0).any():
            lines += [
                "NOTE: the admitted-only weighted FF is all zero for this "
                "ligand: every weighted-arm feature with |ID| >= "
                "ID_RETENTION_MIN fails the M2 first-grid-value admission "
                "gate, so the M4-primary admitted retained set is empty.  "
                "The unfiltered sidecar below is therefore the "
                "informative weighted-vs-uniform comparison.",
                "",
            ]
        lines += [
            "### FF delta -- unfiltered sidecar (M4-style sensitivity)",
            "",
            "No admitted pre-filter; all retained |ID| >= "
            "ID_RETENTION_MIN hits.  This isolates the weighted FF formula "
            "on the full retained set.",
            "",
            f"Uniform source: `{uniform_unf_label}`.",
            "",
        ]
        lines += _delta_markdown(delta_unf)
        moved_unf = delta_unf.loc[delta_unf["delta_ff"].abs() > 0.0,
                                  "spot_id"]
        shifted_unf = delta_unf.loc[delta_unf["rank_shift"] != 0,
                                    "spot_id"]
        lines += [
            f"Unfiltered hotspots with any FF change: "
            f"{', '.join(str(int(s)) for s in moved_unf) or 'none'}; "
            f"rank shifts: "
            f"{', '.join(str(int(s)) for s in shifted_unf) or 'none'}.",
            "",
            "Same-picks uniform baseline (unfiltered):",
            "",
        ]
        lines += _delta_markdown(same_delta_unf)
        lines += [
            "### Interpretation / advisory",
            "",
            "* Weighted = M5 extension (D-5); uniform = published-method "
            "mirror.  The weighted arms are a WHAM-acceptance variant of "
            "the pseudo-null machinery, not a validation.",
            "* **RE-SWEEP advisory:** the hotspot occupancy threshold "
            "(OCC_THRESHOLD_LFS) lives on the WHAM-weighted GRID and is "
            "unaffected by M5 -- M5 changes frame picks and FF counting, "
            "not grid accumulation.  If a future variant changes grid "
            "weighting/normalization, re-derive the threshold before "
            "trusting hotspot counts (constants.py advisory).",
            "",
        ]
        context["ligands"][lig] = {
            "picks": picks,
            "weighted": weighted,
            "uniform": uniform,
            "uniform_path": uniform_path,
            "same_picks_uniform": same_picks,
            "delta": delta,
             "same_picks_delta": same_delta,
            "weighted_unfiltered": weighted_unf,
            "uniform_unfiltered": uniform_unf,
            "uniform_unfiltered_path": existing_unf_path,
            "delta_unfiltered": delta_unf,
            "same_picks_delta_unfiltered": same_delta_unf,
            "weighted_pair": weighted_pair,
            "weighted_quantiles_all": weighted_q_all,
            "weighted_quantiles_admitted": weighted_q_adm,
            "uniform_pair_path": uniform_pair_path,
        }

    report_path = os.path.join(out_root, "uniform_vs_weighted.md")
    with open(report_path, "w") as handle:
        handle.write("\n".join(lines))
    logger.info("Wrote M5 divergence report -> %s", report_path)
    return report_path, context


def build_parser():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", default=OUT_ROOT)
    parser.add_argument("--ligs", nargs="+", default=list(LIGANDS),
                        choices=list(LIGANDS))
    return parser


def main(argv=None):
    args = build_parser().parse_args(argv)
    logging.basicConfig(level=logging.INFO)
    path, _ = build_report(out_root=args.out, ligs=tuple(args.ligs))
    print(path)
    return path


if __name__ == "__main__":
    main()