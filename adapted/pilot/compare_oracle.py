"""Mode-B oracle comparison report (M1 Task 5).

Compares our sample hotspots (``adapted/out/hotspot/sample``) against the
captured original-cosmdanalyzer oracle (``tmp/cosmd_out/multi``):

* per oracle spot (13): matched our spot, voxel-set Jaccard, per-probe
  patch-residue Jaccard/overlap, probe-membership agreement;
* summary banner with counts and metric ranges (no hard pass/fail).

Oracle voxel sets are reconstructed from the APOL STP markers in
``A00_out.pdb``.  The original's merge concatenates member-cluster voxel
lists WITHOUT deduplication, so its STP marker count includes duplicates
for overlapping cross-probe clusters; we compare UNIQUE voxel sets and
report both marker and unique counts.

Deviations restated in the report header (required): 3.5 A admittance /
patch radii (D-4; original code 5.0 A); exposure-criterion approximation
(Shrake-Rupley, heavy atoms, max over pooled frames); LOWESS replaces
MARS only in M2 (n/a for this hotspot comparison, noted at pipeline
level); WHAM-weighted-mean aggregation replaces max-over-runs in mode A.

References: Koseki et al. 2025 (JCIM 65:5567,
doi:10.1021/acs.jcim.4c02111) and the DAIS paper (CSBJ 21:2950,
doi:10.1016/j.csbj.2023.05.009).  Clean-room implementation; no AGPL
source text copied.
"""

import argparse
import logging
import os
import re
from pathlib import Path

import numpy as np
from scipy.optimize import linear_sum_assignment

from adapted.common import io
from adapted.common.grids import linear_indices, read_dx
from adapted.pyhotspot.read_pmap import find_maxpmap

logger = logging.getLogger(__name__)


def parse_spot_probe(path):
    """Parse ``spot_probe.toml`` -> {1-based spot_id: set(probes)}."""
    out = {}
    with open(path) as handle:
        for line in handle:
            m = re.match(r"\s*Patch\s+(\d+)\s*=\s*(.*?)\s*$", line)
            if not m:
                continue
            spot_id = int(m.group(1)) + 1  # oracle is 0-based
            probes = {p.strip() for p in m.group(2).split(",") if p.strip()}
            out[spot_id] = probes
    return out


def parse_stp_markers(path):
    """Parse APOL STP markers -> {spot_id: (n_markers, (N,3) coords)}."""
    coords = {}
    with open(path) as handle:
        for line in handle:
            if not line.startswith("HETATM"):
                continue
            if line[17:20].strip() != "STP":
                continue
            spot_id = int(line[22:26])
            xyz = (float(line[30:38]), float(line[38:46]),
                   float(line[46:54]))
            coords.setdefault(spot_id, []).append(xyz)
    return {sid: (len(xyz), np.asarray(xyz, dtype=np.float64))
            for sid, xyz in coords.items()}


def parse_patch_pdb(path):
    """Parse a spot PDB -> set of (resid, resname) tuples."""
    residues = set()
    with open(path) as handle:
        for line in handle:
            if line.startswith(("ATOM  ", "HETATM")):
                residues.add((int(line[22:26]), line[17:20].strip()))
    return residues


def parse_info_txt(path):
    """Parse ``Patch N`` descriptor blocks -> {spot_id: {key: value}}."""
    patches = {}
    current = None
    with open(path) as handle:
        for line in handle:
            m = re.match(r"\s*Patch\s+(\d+)\s*$", line)
            if m:
                current = int(m.group(1))
                patches[current] = {}
                continue
            m = re.match(r"\s*([A-Za-z_]+)\s*:\s*(\S+)\s*$", line)
            if m and current is not None:
                key, raw = m.group(1), m.group(2)
                try:
                    patches[current][key] = float(raw)
                except ValueError:
                    patches[current][key] = float("nan")
    return patches


def coords_to_voxel_indices(coords, grid, tol=0.02):
    """Map Cartesian voxel-position coordinates to integer grid indices."""
    coords = np.asarray(coords, dtype=np.float64).reshape(-1, 3)
    idx = np.zeros(coords.shape, dtype=np.int64)
    for axis in range(3):
        edge0 = float(grid.edges[axis][0])
        delta = float(grid.delta[axis])
        scaled = (coords[:, axis] - edge0) / delta
        idx[:, axis] = np.rint(scaled).astype(np.int64)
        err = np.abs(scaled - idx[:, axis]) * delta
        if np.any(err > tol):
            raise ValueError(
                f"STP coordinate off the grid on axis {axis}: "
                f"max error {float(err.max()):.4f} A"
            )
    shape = np.asarray(grid.shape)
    if np.any(idx < 0) or np.any(idx >= shape):
        raise ValueError("STP coordinate maps outside the grid")
    return idx


def _jaccard(a, b):
    a, b = set(a), set(b)
    union = a | b
    return len(a & b) / len(union) if union else 1.0


def _overlap_coefficient(a, b):
    """Fraction of the FIRST set recovered in the second (|A n B| / |A|).

    Called as ``_overlap_coefficient(oracle_patch, our_patch)`` so the
    value is the oracle-patch recall (interpretable even when our patch is
    a strict subset, as expected with 3.5 A vs 5.0 A radii).
    """
    a, b = set(a), set(b)
    return len(a & b) / len(a) if a else 1.0


def load_our_run(run_dir, probes):
    """Load our run's voxel sets, per-probe patches and probe tags."""
    run_dir = Path(run_dir)
    voxel_map = io.read_hotspot_voxels(run_dir / "hotspot_voxels.npz")
    spot_probe = parse_spot_probe(run_dir / "spot_probe.toml")
    patches = {}
    for spot_id in voxel_map:
        patches[spot_id] = {}
        for probe in probes:
            path = run_dir / probe / "spots" / f"spot{spot_id}.pdb"
            patches[spot_id][probe] = (
                parse_patch_pdb(path) if path.exists() else set())
    return voxel_map, patches, spot_probe


def compare(our_dir, oracle_dir, sample_root, probes=("A00", "A01"),
            marker_probe=None):
    """Compute per-oracle-spot matches and a summary dict."""
    our_dir = Path(our_dir)
    oracle_dir = Path(oracle_dir)
    probes = tuple(probes)
    marker_probe = marker_probe or probes[0]

    grid = read_dx(find_maxpmap(
        Path(sample_root) / marker_probe / "output"))

    oracle_probe = parse_spot_probe(oracle_dir / "spot_probe.toml")
    markers = parse_stp_markers(
        oracle_dir / marker_probe / f"{marker_probe}_out.pdb")
    oracle_patches = {}
    oracle_info = {}
    for probe in probes:
        info_path = oracle_dir / probe / f"{probe}_info.txt"
        oracle_info[probe] = (
            parse_info_txt(info_path) if info_path.exists() else {})
        for spot_id in oracle_probe:
            path = oracle_dir / probe / "spots" / f"spot{spot_id}.pdb"
            oracle_patches.setdefault(spot_id, {})[probe] = (
                parse_patch_pdb(path) if path.exists() else set())

    our_voxels, our_patches, our_probe = load_our_run(our_dir, probes)
    our_flat = {
        sid: set(int(x) for x in linear_indices(vox, grid.shape))
        for sid, vox in our_voxels.items()
    }
    oracle_flat = {}
    oracle_unique_counts = {}
    oracle_marker_counts = {}
    for spot_id, (n_markers, coords) in markers.items():
        idx = coords_to_voxel_indices(coords, grid)
        flat = set(int(x) for x in linear_indices(idx, grid.shape))
        oracle_flat[spot_id] = flat
        oracle_unique_counts[spot_id] = len(flat)
        oracle_marker_counts[spot_id] = n_markers

    oracle_ids = sorted(oracle_probe)
    our_ids = sorted(our_flat)
    n_o, n_u = len(oracle_ids), len(our_ids)

    voxel_j = np.zeros((n_o, n_u))
    patch_j = np.zeros((n_o, n_u))
    patch_oc = np.zeros((n_o, n_u))
    for i, oid in enumerate(oracle_ids):
        for j, uid in enumerate(our_ids):
            voxel_j[i, j] = _jaccard(oracle_flat[oid], our_flat[uid])
            pj = [_jaccard(oracle_patches[oid][p], our_patches[uid][p])
                  for p in probes]
            oc = [_overlap_coefficient(oracle_patches[oid][p],
                                       our_patches[uid][p]) for p in probes]
            patch_j[i, j] = float(np.mean(pj)) if pj else 0.0
            patch_oc[i, j] = float(np.mean(oc)) if oc else 0.0

    score = voxel_j + 0.5 * patch_j
    rows, cols = linear_sum_assignment(-score)
    assignment = {oracle_ids[i]: our_ids[j] for i, j in zip(rows, cols)}

    records = []
    for i, oid in enumerate(oracle_ids):
        uid = assignment.get(oid)
        rec = {
            "oracle_spot": oid,
            "our_spot": uid,
            "oracle_probes": sorted(oracle_probe[oid]),
            "our_probes": sorted(our_probe.get(uid, set())) if uid else [],
            "probe_membership_exact": (
                uid is not None and oracle_probe[oid] == our_probe.get(uid)),
            "probe_membership_jaccard": (
                _jaccard(oracle_probe[oid], our_probe.get(uid, set()))
                if uid is not None else 0.0),
            "oracle_markers": oracle_marker_counts[oid],
            "oracle_unique_voxels": oracle_unique_counts[oid],
            "our_voxels": len(our_flat[uid]) if uid is not None else 0,
            "voxel_jaccard": float(voxel_j[i, our_ids.index(uid)])
            if uid is not None else 0.0,
        }
        for p in probes:
            if uid is None:
                rec[f"patch_jaccard_{p}"] = 0.0
                rec[f"patch_overlap_{p}"] = 0.0
                rec[f"oracle_patch_n_{p}"] = len(oracle_patches[oid][p])
                rec[f"our_patch_n_{p}"] = 0
            else:
                j = our_ids.index(uid)
                rec[f"patch_jaccard_{p}"] = float(_jaccard(
                    oracle_patches[oid][p], our_patches[uid][p]))
                rec[f"patch_overlap_{p}"] = float(_overlap_coefficient(
                    oracle_patches[oid][p], our_patches[uid][p]))
                rec[f"oracle_patch_n_{p}"] = len(oracle_patches[oid][p])
                rec[f"our_patch_n_{p}"] = len(our_patches[uid][p])
        rec["oracle_info"] = {
            p: oracle_info.get(p, {}).get(oid, {}) for p in probes}
        records.append(rec)

    matched = [r for r in records if r["our_spot"] is not None]
    summary = {
        "n_oracle_spots": n_o,
        "n_our_spots": n_u,
        "n_matched": len(matched),
        "voxel_jaccard_mean": float(np.mean(
            [r["voxel_jaccard"] for r in matched])) if matched else 0.0,
        "voxel_jaccard_min": float(np.min(
            [r["voxel_jaccard"] for r in matched])) if matched else 0.0,
        "voxel_jaccard_max": float(np.max(
            [r["voxel_jaccard"] for r in matched])) if matched else 0.0,
        "patch_jaccard_mean": float(np.mean(
            [np.mean([r[f"patch_jaccard_{p}"] for p in probes])
             for r in matched])) if matched else 0.0,
        "patch_overlap_mean": float(np.mean(
            [np.mean([r[f"patch_overlap_{p}"] for p in probes])
             for r in matched])) if matched else 0.0,
        "patch_jaccard_min": float(np.min(
            [r[f"patch_jaccard_{p}"] for r in matched for p in probes]))
        if matched else 0.0,
        "patch_jaccard_max": float(np.max(
            [r[f"patch_jaccard_{p}"] for r in matched for p in probes]))
        if matched else 0.0,
        "patch_overlap_min": float(np.min(
            [r[f"patch_overlap_{p}"] for r in matched for p in probes]))
        if matched else 0.0,
        "patch_overlap_max": float(np.max(
            [r[f"patch_overlap_{p}"] for r in matched for p in probes]))
        if matched else 0.0,
        "probe_membership_exact": int(sum(
            1 for r in matched if r["probe_membership_exact"])),
        "oracle_marker_total": int(sum(oracle_marker_counts.values())),
        "oracle_unique_voxel_total": int(sum(oracle_unique_counts.values())),
        "our_voxel_total": int(sum(len(v) for v in our_flat.values())),
        "probes": list(probes),
        "marker_probe": marker_probe,
    }
    summary["banner"] = (
        f"{summary['n_matched']}/{n_o} oracle spots matched 1:1; "
        f"voxel Jaccard mean {summary['voxel_jaccard_mean']:.3f} "
        f"(range {summary['voxel_jaccard_min']:.3f}-"
        f"{summary['voxel_jaccard_max']:.3f}); patch Jaccard mean "
        f"{summary['patch_jaccard_mean']:.3f}; probe membership exact "
        f"{summary['probe_membership_exact']}/{len(matched)}; "
        f"hotspots ours={n_u} vs oracle={n_o}."
    )
    return {"records": records, "summary": summary}


def render_markdown(result, our_dir, oracle_dir, sample_root):
    """Render the comparison report (markdown)."""
    s = result["summary"]
    probes = s["probes"]
    lines = []
    lines.append("# Mode-B oracle comparison — pyhotspot vs cosmdanalyzer")
    lines.append("")
    lines.append(f"- Our run: `{our_dir}`")
    lines.append(f"- Oracle: `{oracle_dir}`")
    lines.append(f"- Sample input: `{sample_root}`")
    lines.append("")
    lines.append("## Deviations (read before interpreting numbers)")
    lines.append("")
    lines.append(
        "- **Radii 3.5 A (DECISIONS D-4)**, paper value, used for both "
        "voxel admittance and patch residues; the original code hardcodes "
        "5.0 A. Comparisons are therefore interpreted with tolerance.")
    lines.append(
        "- **Exposure-criterion approximation**: textbook Shrake-Rupley "
        "SASA (64 Fibonacci points/atom, heavy atoms only, max over pooled "
        "frames, SASA >= 1.0 A^2) replaces the original analytic "
        "sphere-surface test over all protein atoms.")
    lines.append(
        "- **LOWESS** (statsmodels) replaces MARS `earth()` in the DAIS "
        "stage (M2); it is not used in this hotspot comparison but is "
        "noted at pipeline level.")
    lines.append(
        "- **Aggregation**: mode A uses a WHAM-weighted mean over the "
        "single merged HREX stream, replacing the original "
        "`aggregation: max` over independent MSMD runs (D-12). Mode B "
        "consumes the shipped maxPMAP grids unchanged.")
    lines.append(
        "- Voxel positions use `gridData` cell lower corners (`edges`), "
        "matching the original's convention; the original merge "
        "concatenates overlapping member clusters without deduplication, "
        "so its STP marker counts exceed unique voxel counts (reported "
        "separately).")
    lines.append("")
    lines.append("## Summary")
    lines.append("")
    lines.append(f"**{s['banner']}**")
    lines.append("")
    lines.append(
        f"- Oracle STP markers: {s['oracle_marker_total']} total; "
        f"unique voxels: {s['oracle_unique_voxel_total']}. Our voxels: "
        f"{s['our_voxel_total']}.")
    lines.append(
        f"- Voxel Jaccard: mean {s['voxel_jaccard_mean']:.3f}, range "
        f"[{s['voxel_jaccard_min']:.3f}, {s['voxel_jaccard_max']:.3f}].")
    lines.append(
        f"- Patch Jaccard (mean over probes): "
        f"{s['patch_jaccard_mean']:.3f}; oracle-patch recall: "
        f"{s['patch_overlap_mean']:.3f}.")
    lines.append(
        f"- Probe membership exact agreement: "
        f"{s['probe_membership_exact']}/{s['n_matched']} matched spots.")
    lines.append("")
    lines.append("## Per-oracle-spot matches")
    lines.append("")
    header = (
        "| Oracle spot | Our spot | Voxel Jaccard | Oracle markers "
        "(unique) | Our voxels | "
        + " | ".join(f"Patch J {p}" for p in probes)
        + " | "
        + " | ".join(f"Patch recall {p}" for p in probes)
        + " | Oracle probes | Our probes | Membership |"
    )
    lines.append(header)
    lines.append("|" + "---|" * (7 + 2 * len(probes)))
    for rec in result["records"]:
        row = [
            str(rec["oracle_spot"]),
            str(rec["our_spot"]) if rec["our_spot"] is not None else "—",
            f"{rec['voxel_jaccard']:.3f}",
            f"{rec['oracle_markers']} ({rec['oracle_unique_voxels']})",
            str(rec["our_voxels"]),
        ]
        row += [f"{rec[f'patch_jaccard_{p}']:.3f}" for p in probes]
        row += [f"{rec[f'patch_overlap_{p}']:.3f}" for p in probes]
        row += [
            ",".join(rec["oracle_probes"]),
            ",".join(rec["our_probes"]),
            "exact" if rec["probe_membership_exact"] else
            f"J={rec['probe_membership_jaccard']:.2f}",
        ]
        lines.append("| " + " | ".join(row) + " |")
    lines.append("")
    lines.append("## Interpretation")
    lines.append("")
    lines.append(
        "Voxel-set Jaccard is the primary structural fidelity metric; "
        "patch overlap is expected to be lower because of the 3.5 A vs "
        "5.0 A radius change (D-4) and the exposed-heavy-atom patch "
        "approximation. Probe membership should agree exactly where the "
        "merged voxel sets agree. No hard pass/fail is encoded (M1-PLAN "
        "Task 5); the M4 checkpoint adds a PyMOL eyeball review.")
    lines.append("")
    return "\n".join(lines)


def write_report(path, result, our_dir, oracle_dir, sample_root):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    text = render_markdown(result, our_dir, oracle_dir, sample_root)
    with open(path, "w") as handle:
        handle.write(text)
    logger.info("Wrote comparison report to %s", path)
    return path


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ours", required=True,
                        help="our mode-B run directory")
    parser.add_argument("--run-mode-b", action="store_true",
                        help="regenerate the mode-B run first (one-command "
                             "end-to-end regeneration)")
    parser.add_argument("--oracle", required=True,
                        help="oracle multi-probe output directory")
    parser.add_argument("--sample", required=True,
                        help="sample root (for grid geometry)")
    parser.add_argument("--probes", nargs="+", default=["A00", "A01"])
    parser.add_argument("--marker-probe", default=None,
                        help="probe whose _out.pdb STP markers are used "
                             "(default: first probe)")
    parser.add_argument("--out", required=True, help="markdown report path")
    args = parser.parse_args(argv)

    logging.basicConfig(level=logging.INFO,
                        format="%(asctime)s %(levelname)s %(message)s")
    if args.run_mode_b:
        from adapted.pyhotspot.run import run_mode_b
        run_mode_b(argparse.Namespace(
            sample=args.sample, probes=args.probes, out=args.ours,
            quiet=False))
    result = compare(args.ours, args.oracle, args.sample,
                     probes=tuple(args.probes),
                     marker_probe=args.marker_probe)
    write_report(args.out, result, args.ours, args.oracle, args.sample)
    print(result["summary"]["banner"])
    return result


if __name__ == "__main__":
    main()
