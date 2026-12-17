"""Mode-B input readers: shipped 2AM9 sample (EXPLORE-REPORT section 4).

Per probe directory (``cosmdanalyzer/sample_input/multi/A0{0,1}/output/``)
this module loads:

* ``maxPMAP_*_nVH.dx`` — the thresholded probability-occupancy grid
  (parser picks ``maxPMAP_*`` ONLY; GFE/InvGFE/PMAP variants are
  leftovers and are never selected);
* ``system0/`` + ``system1/`` ``*_position_check2.pdb`` multi-MODEL frame
  sets via MDAnalysis (protein + probe; the probe resname is detected
  from the first non-protein, non-solvent residue — no HETATM
  assumption, D-12).

The grids hold per-snapshot probe-heavy-atom counts (original
normalization).  The original compares ``value >= occupancy *
n_probe_heavy_atoms`` where ``n_probe_heavy_atoms`` is the TOTAL number of
probe heavy atoms in one frame (all copies).  We expose that count and
let the hotspot stage form the same raw-grid threshold; equivalently the
grid can be divided by the count and compared to OCC_THRESHOLD_SAMPLE.

References: Koseki et al. 2025 (JCIM 65:5567,
doi:10.1021/acs.jcim.4c02111) and the DAIS paper (CSBJ 21:2950,
doi:10.1016/j.csbj.2023.05.009).  Clean-room implementation; no
cosmdanalyzer code imported or copied.

Deviations: 3.5 A radii (D-4); exposure is a Shrake-Rupley approximation
(heavy atoms only, vs the original all-atom geometric test);
WHAM-weighted-mean aggregation (mode A) replaces max-over-runs; LOWESS is
M2-only (n/a here).
"""

import logging
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from adapted.common.constants import SOLVENT_ION_RESNAMES
from adapted.common.grids import DXGrid, read_dx

logger = logging.getLogger(__name__)


@dataclass
class ProbeSample:
    """One probe's mode-B inputs: occupancy grid + pooled frame set."""

    name: str
    grid: DXGrid
    frame_pdbs: list
    n_frames: int
    probe_resname: str
    n_probe_heavy_atoms: int
    protein_heavy_resids: np.ndarray
    protein_heavy_resnames: np.ndarray
    protein_heavy_names: np.ndarray
    protein_heavy_elements: np.ndarray
    protein_heavy_chainids: np.ndarray
    protein_heavy_serials: np.ndarray
    protein_positions: np.ndarray   # (n_frames, n_protein_heavy, 3)
    probe_positions: np.ndarray     # (n_frames, n_probe_heavy, 3)

    @property
    def reference_positions(self):
        """Protein heavy-atom positions of the LAST frame (output scaffold)."""
        return self.protein_positions[-1]

    def iter_protein_frames(self):
        for i in range(self.n_frames):
            yield self.protein_positions[i]


def find_maxpmap(probe_dir):
    """Return the single ``maxPMAP_*_nVH.dx`` in a probe output dir.

    Raises if zero or multiple matches.  GFE/InvGFE/plain-PMAP variants do
    not match the ``maxPMAP_`` prefix and are therefore never selected.
    """
    probe_dir = Path(probe_dir)
    matches = sorted(probe_dir.glob("maxPMAP_*_nVH.dx"))
    if len(matches) != 1:
        raise ValueError(
            f"Expected exactly one maxPMAP_*_nVH.dx in {probe_dir}, "
            f"found {[m.name for m in matches]}"
        )
    return matches[0]


def find_frame_pdbs(probe_dir):
    """Return ``*_position_check2.pdb`` paths in oracle order.

    Optional root-level file first (original ``_parse_md_dir`` cur_pdb),
    then ``system0``, ``system1``, ... in numeric order.
    """
    probe_dir = Path(probe_dir)
    pdbs = []
    root = sorted(probe_dir.glob("*_position_check2.pdb"))
    pdbs.extend(root)
    system_dirs = []
    for child in probe_dir.iterdir():
        if child.is_dir() and child.name.startswith("system"):
            suffix = child.name[len("system"):]
            if suffix.isdigit():
                system_dirs.append((int(suffix), child))
    for _, child in sorted(system_dirs):
        matches = sorted(child.glob("*_position_check2.pdb"))
        if len(matches) != 1:
            raise ValueError(
                f"Expected one *_position_check2.pdb in {child}, "
                f"found {[m.name for m in matches]}"
            )
        pdbs.extend(matches)
    if not pdbs:
        raise ValueError(f"No *_position_check2.pdb found under {probe_dir}")
    return pdbs


def count_model_records(pdb_path):
    """Count ``MODEL`` records in a PDB file (independent frame check)."""
    n = 0
    with open(pdb_path) as handle:
        for line in handle:
            if line.startswith("MODEL"):
                n += 1
    return n


def heavy_mask(elements, names=None):
    """Boolean mask of non-hydrogen atoms (element-based, name fallback)."""
    elements = np.asarray(elements)
    mask = np.array([str(e).strip().upper() not in ("", "H", "D", "T")
                     for e in elements], dtype=bool)
    if names is not None:
        names = np.asarray(names)
        for i in range(len(mask)):
            if str(elements[i]).strip() == "":
                token = "".join(ch for ch in str(names[i]) if ch.isalpha())
                mask[i] = not token.upper().startswith("H")
    return mask


def detect_probe_resname(universe):
    """First non-protein, non-solvent/ion residue name (atom order)."""
    non_protein = universe.select_atoms("not protein")
    for res in non_protein.residues:
        resname = str(res.resname).strip()
        if resname.upper() not in SOLVENT_ION_RESNAMES:
            return resname
    raise ValueError(
        "No probe residue found among non-protein residues "
        f"{sorted(set(non_protein.resnames))}"
    )


def _topology_arrays(universe):
    atoms = universe.atoms
    elements = np.asarray([str(e) for e in atoms.elements])
    names = np.asarray([str(n) for n in atoms.names])
    resnames = np.asarray([str(r) for r in atoms.resnames])
    resids = np.asarray(atoms.resids, dtype=np.int64)
    try:
        chainids = np.asarray([str(c) for c in atoms.chainIDs])
    except Exception:
        chainids = np.asarray([""] * len(atoms))
    try:
        serials = np.asarray(atoms.ids, dtype=np.int64)
    except Exception:
        serials = np.arange(1, len(atoms) + 1, dtype=np.int64)
    return {
        "elements": elements, "names": names, "resnames": resnames,
        "resids": resids, "chainids": chainids, "serials": serials,
    }


def load_probe_sample(probe_dir, name=None):
    """Load one probe's grid and frame set from the shipped sample.

    Returns a :class:`ProbeSample`.  Frame counts are data-derived and
    checked against the on-disk ``MODEL`` records.
    """
    probe_dir = Path(probe_dir)
    name = name or probe_dir.name
    dx_path = find_maxpmap(probe_dir)
    pdb_paths = find_frame_pdbs(probe_dir)
    grid = read_dx(dx_path)

    protein_positions = []
    probe_positions = []
    topo = None
    probe_resname = None
    n_probe_heavy = None

    for pdb_path in pdb_paths:
        import MDAnalysis as mda

        universe = mda.Universe(str(pdb_path))
        n_models = count_model_records(pdb_path)
        if len(universe.trajectory) != n_models:
            raise ValueError(
                f"{pdb_path}: MDAnalysis sees {len(universe.trajectory)} "
                f"frames but the file has {n_models} MODEL records"
            )
        if topo is None:
            topo = _topology_arrays(universe)
            is_heavy = heavy_mask(topo["elements"], topo["names"])
            probe_resname = detect_probe_resname(universe)
            is_probe = topo["resnames"] == probe_resname
            probe_heavy_idx = np.where(is_probe & is_heavy)[0]
            if probe_heavy_idx.size == 0:
                raise ValueError(
                    f"Probe resname {probe_resname!r} has no heavy atoms "
                    f"in {pdb_path}"
                )
            protein_mask = np.asarray(
                universe.select_atoms("protein").indices, dtype=np.int64)
            protein_heavy_idx = np.array(
                [i for i in protein_mask if is_heavy[i]], dtype=np.int64)
            if protein_heavy_idx.size == 0:
                raise ValueError(f"No protein heavy atoms in {pdb_path}")
            n_probe_heavy = int(probe_heavy_idx.size)
            n_probe_copies = len(
                universe.select_atoms(f"resname {probe_resname}").residues)
            logger.info(
                "Probe %s: resname=%s, %d heavy atoms/frame "
                "(%d copies x %d heavy), %d protein heavy atoms",
                name, probe_resname, n_probe_heavy, n_probe_copies,
                n_probe_heavy // max(1, n_probe_copies),
                protein_heavy_idx.size,
            )
        else:
            if len(universe.atoms) != len(topo["elements"]):
                raise ValueError(
                    f"{pdb_path}: atom count {len(universe.atoms)} differs "
                    f"from first frame set {len(topo['elements'])}"
                )

        for ts in universe.trajectory:
            # Per-frame data-derived probe heavy-atom count check.
            frame_probe_heavy = int(np.count_nonzero(
                (topo["resnames"] == probe_resname) & is_heavy))
            if frame_probe_heavy != n_probe_heavy:
                raise ValueError(
                    f"{pdb_path} frame {ts.frame}: probe heavy-atom count "
                    f"{frame_probe_heavy} != first-frame count "
                    f"{n_probe_heavy}"
                )
            all_pos = np.asarray(universe.atoms.positions, dtype=np.float64)
            protein_positions.append(all_pos[protein_heavy_idx])
            probe_positions.append(all_pos[probe_heavy_idx])

    if not protein_positions:
        raise ValueError(f"No frames loaded for {probe_dir}")

    sample = ProbeSample(
        name=name,
        grid=grid,
        frame_pdbs=[str(p) for p in pdb_paths],
        n_frames=len(protein_positions),
        probe_resname=probe_resname,
        n_probe_heavy_atoms=n_probe_heavy,
        protein_heavy_resids=topo["resids"][protein_heavy_idx],
        protein_heavy_resnames=topo["resnames"][protein_heavy_idx],
        protein_heavy_names=topo["names"][protein_heavy_idx],
        protein_heavy_elements=topo["elements"][protein_heavy_idx],
        protein_heavy_chainids=topo["chainids"][protein_heavy_idx],
        protein_heavy_serials=topo["serials"][protein_heavy_idx],
        protein_positions=np.asarray(protein_positions, dtype=np.float64),
        probe_positions=np.asarray(probe_positions, dtype=np.float64),
    )
    logger.info(
        "Loaded mode-B probe %s: grid=%s frames=%d (from %d PDBs) "
        "probe=%s n_probe_heavy=%d",
        name, grid.shape, sample.n_frames, len(pdb_paths),
        probe_resname, n_probe_heavy,
    )
    return sample


def load_sample(sample_root, probes=("A00", "A01")):
    """Load all probes of the shipped multi-probe sample."""
    sample_root = Path(sample_root)
    out = {}
    for probe in probes:
        out[probe] = load_probe_sample(sample_root / probe / "output", name=probe)
    return out
