"""Output writers: APOL-STP markers, spot PDBs, PyMOL loader, CSV tables.

Conventions mirrored from the on-disk oracle examples
(``tmp/cosmd_out/multi/A00/``) without copying AGPL source:

* ``<probe>_out.pdb`` — protein heavy-atom scaffold (last/reference
  frame) plus one ``HETATM ... APOL STP C <spot>`` pseudo-atom per hotspot
  voxel (residue number = 1-based spot id; serial restarts per spot);
* ``spots/spotN.pdb`` — heavy atoms of the patch residues (the U-spots
  source);
* ``<probe>.pml`` — PyMOL loader selecting STP markers per spot;
* run-level ``hotspots.csv``, ``hotspot_residues.csv``,
  ``hotspot_voxels.npz``, ``spot_probe.csv`` and oracle-style
  ``spot_probe.toml`` via :mod:`adapted.common.io`.

The original's per-patch descriptor score files (``*_info.txt`` with
GFE/size/protrusion/...) are intentionally NOT produced: the score zoo is
out of scope (EXPLORE-REPORT 3.5); only hotspot voxels, probe membership
and patch residues feed the FF ranking.

References: Koseki et al. 2025 (JCIM 65:5567,
doi:10.1021/acs.jcim.4c02111) and the DAIS paper (CSBJ 21:2950,
doi:10.1016/j.csbj.2023.05.009).  Clean-room implementation; no AGPL
source text copied.

Deviations: 3.5 A radii (D-4); exposure approximation; WHAM-weighted-mean
aggregation replacing max-over-runs; LOWESS is M2-only (n/a here).
"""

import logging
import os

import numpy as np

from adapted.common import io
from adapted.pyhotspot.patches import patch_atom_mask

logger = logging.getLogger(__name__)


def _atom_name_field(name):
    name = str(name).strip()
    if len(name) >= 4:
        return name[:4]
    return f" {name:<3s}"


def format_atom_line(serial, name, resname, chainid, resid, xyz, element):
    """Format one PDB ATOM line (heavy-atom scaffold convention)."""
    chain = (str(chainid).strip() or " ")[:1]
    return (
        f"ATOM  {int(serial):5d} {_atom_name_field(name)} "
        f"{str(resname).strip()[:3]:>3s} {chain}{int(resid):4d}    "
        f"{float(xyz[0]):8.3f}{float(xyz[1]):8.3f}{float(xyz[2]):8.3f}"
        f"{1.0:6.2f}{0.0:6.2f}          {str(element).strip()[:2]:>2s}"
    )


def format_stp_line(serial, spot_id, xyz):
    """Format one APOL STP pseudo-atom line (oracle-style layout)."""
    return (
        f"HETATM{int(serial):>5d} APOL STP C{int(spot_id):>4d}    "
        f"{float(xyz[0]):8.3f}{float(xyz[1]):8.3f}{float(xyz[2]):8.3f}"
        f"  0.00  0.00          Ve  "
    )


def write_scaffold_atoms(handle, sample, frame_index=-1):
    """Write the protein heavy-atom scaffold for one frame."""
    positions = sample.protein_positions[frame_index]
    for serial, i in enumerate(range(positions.shape[0]), start=1):
        # Sequential scaffold serials (1..N) mirror the oracle's
        # RDKit-renumbered protein PDB; spot files reuse the same serials.
        handle.write(format_atom_line(
            serial,
            sample.protein_heavy_names[i],
            sample.protein_heavy_resnames[i],
            sample.protein_heavy_chainids[i],
            sample.protein_heavy_resids[i],
            positions[i],
            sample.protein_heavy_elements[i],
        ) + "\n")


def write_probe_pdb(path, sample, hotspots, frame_index=-1):
    """Write ``<probe>_out.pdb`` (scaffold + per-voxel APOL STP markers)."""
    with open(path, "w") as handle:
        write_scaffold_atoms(handle, sample, frame_index=frame_index)
        for hotspot in hotspots:
            for serial, xyz in enumerate(hotspot.positions, start=1):
                handle.write(format_stp_line(serial, hotspot.spot_id, xyz)
                             + "\n")
        handle.write("END\n")
    logger.info("Wrote %s (%d hotspot markers)", path,
                sum(h.n_voxels for h in hotspots))
    return path


def write_spot_pdb(path, sample, patch, frame_index=-1):
    """Write ``spots/spotN.pdb`` (heavy atoms of patch residues)."""
    mask = patch_atom_mask(patch, sample.protein_heavy_resids)
    positions = sample.protein_positions[frame_index]
    with open(path, "w") as handle:
        for i in np.where(mask)[0]:
            handle.write(format_atom_line(
                int(i) + 1,
                sample.protein_heavy_names[i],
                sample.protein_heavy_resnames[i],
                sample.protein_heavy_chainids[i],
                sample.protein_heavy_resids[i],
                positions[i],
                sample.protein_heavy_elements[i],
            ) + "\n")
    return path


PML_SPOT_COLORS = ("yellow", "green", "cyan", "magenta", "orange", "purple",
                   "blue", "red", "pink", "teal", "brown", "grey", "lime")
"""Distinct PyMOL named colors cycled over spots (>= 13 covers every
run so far; extra spots reuse the cycle)."""


def write_pml(path, pdb_filename, n_spots):
    """Write a version-agnostic PyMOL loader (PURE command language).

    Deviation note (user checkpoint, 2026-12-18): the first implementation
    embedded a multi-line Python for-loop (variable ``sid``) in the .pml —
    PyMOL parses .pml lines independently, so the indented body raised
    ``NameError: name 'sid' is not defined`` (user PyMOL 2.5). The original
    oracle .pml only works because its loops are python ONE-LINERS —
    version-fragile. This writer unrolls every spot into plain pml commands:
    no python, no loops, no variables — runs on any PyMOL >= 2.0.
    """
    lines = [f"load {pdb_filename}", "hide lines, resn STP"]
    for sid in range(1, int(n_spots) + 1):
        color = PML_SPOT_COLORS[(sid - 1) % len(PML_SPOT_COLORS)]
        sel = f"spot{sid}"
        lines += [
            f"select {sel}, resn STP and resi {sid}",
            f"show spheres, {sel}",
            f"color {color}, {sel}",
            f"set sphere_scale, 0.3, {sel}",
            f"set sphere_transparency, 0.1, {sel}",
        ]
    lines += ["deselect", ""]
    with open(path, "w") as handle:
        handle.write("\n".join(lines))
    return path


def write_probe_outputs(outdir, probe_name, sample, hotspots, patches,
                        frame_index=-1):
    """Write all per-probe artifacts (out PDB, spots, pml)."""
    probe_dir = os.path.join(outdir, probe_name)
    spots_dir = os.path.join(probe_dir, "spots")
    os.makedirs(spots_dir, exist_ok=True)
    write_probe_pdb(os.path.join(probe_dir, f"{probe_name}_out.pdb"),
                    sample, hotspots, frame_index=frame_index)
    write_pml(os.path.join(probe_dir, f"{probe_name}.pml"),
              f"{probe_name}_out.pdb", len(hotspots))
    for hotspot in hotspots:
        patch = patches[hotspot.spot_id]
        write_spot_pdb(os.path.join(spots_dir,
                                    f"spot{hotspot.spot_id}.pdb"),
                       sample, patch, frame_index=frame_index)
    return probe_dir


def write_run_tables(outdir, hotspots, patches_by_probe, probe_names):
    """Write the PLAN-REPORT section-4 handoff tables for one run."""
    os.makedirs(outdir, exist_ok=True)
    hotspot_rows = []
    residue_rows = []
    voxel_map = {}
    spot_probe = {}
    for hotspot in hotspots:
        probe_types = ";".join(hotspot.probe_types)
        # Union of per-probe patches for the run-level residue table.
        residue_pairs = set()
        for probe in probe_names:
            patch = patches_by_probe[probe][hotspot.spot_id]
            residue_pairs.update(patch.residue_pairs)
        hotspot_rows.append({
            "spot_id": hotspot.spot_id,
            "n_voxels": hotspot.n_voxels,
            "probe_types": probe_types,
            "patch_n_residues": len(residue_pairs),
            "centroid_x": float(hotspot.centroid[0]),
            "centroid_y": float(hotspot.centroid[1]),
            "centroid_z": float(hotspot.centroid[2]),
        })
        for resid, resname in sorted(residue_pairs):
            residue_rows.append({
                "spot_id": hotspot.spot_id,
                "resid": int(resid),
                "resname": str(resname),
            })
        voxel_map[hotspot.spot_id] = hotspot.voxel_indices
        spot_probe[hotspot.spot_id] = set(hotspot.probe_types)

    io.write_table(os.path.join(outdir, "hotspots.csv"), "hotspots",
                   hotspot_rows)
    io.write_table(os.path.join(outdir, "hotspot_residues.csv"),
                   "hotspot_residues", residue_rows)
    io.write_hotspot_voxels(os.path.join(outdir, "hotspot_voxels.npz"),
                            voxel_map)
    io.write_table(
        os.path.join(outdir, "spot_probe.csv"), "spot_probe",
        [{"spot_id": sid, "probe_types": ";".join(sorted(probes))}
         for sid, probes in sorted(spot_probe.items())],
    )
    io.write_spot_probe_toml(os.path.join(outdir, "spot_probe.toml"),
                             spot_probe, zero_based=True)
    logger.info("Wrote run tables: %d hotspots, %d residue rows",
                len(hotspot_rows), len(residue_rows))
    return {
        "hotspots": hotspot_rows,
        "residues": residue_rows,
        "spot_probe": spot_probe,
    }
