"""Per-frame C-alpha persistent homology with GUDHI (M2 Task 2).

Per frame the DAIS equivalent of ``ripsDiag(maxdimension=2, maxscale=20,
location=TRUE)`` is evaluated as::

    gudhi.RipsComplex(points=..., max_edge_length=RIPS_MAX_EDGE_LENGTH_A)
        .create_simplex_tree(max_dimension=SIMPLEX_TREE_MAX_DIM)
    st.persistence(homology_coeff_field=2, min_persistence=0.0)
    st.persistence_pairs()

The participating-atom set of a feature is the union of the vertices of its
birth and death simplices.  This is a documented DEVIATION from Dionysus
representative-cycle locations (EXPLORE-REPORT sections 5 and 8): the sets
are not bit-identical, but they play the same role in the deliberately
generous (>0.75) overlap matcher.

GUDHI is never installed.  ``import_gudhi()`` raises an actionable error
pointing at ``PYTHONPATH=tmp/gudhi_pkg`` (DECISIONS D-7), never at pip.
Multiprocessing is frame-parallel with a memory-guarded worker cap: the
measured smoke-test cost is ~1.2 GB peak RSS per frame at 250 C-alpha
(PRELIM-TEST.md section 5), scaled cubically with C-alpha count and capped
by ``MEMORY_SAFETY_FRACTION`` of available RAM.

References: Koseki et al. 2025 (J. Chem. Inf. Model. 65:5567,
doi:10.1021/acs.jcim.4c02111) and the DAIS paper (Comput. Struct.
Biotechnol. J. 21:2950, doi:10.1016/j.csbj.2023.05.009).  Clean-room
implementation from EXPLORE-REPORT section 5; no AGPL source text copied.
"""

import logging
import os
import resource
import time
from dataclasses import dataclass

import numpy as np

from adapted.common import io
from adapted.common.constants import (
    FEAT_DIMS,
    MEMORY_SAFETY_FRACTION,
    RIPS_MAX_EDGE_LENGTH_A,
    SIMPLEX_TREE_MAX_DIM,
)

logger = logging.getLogger(__name__)

MEASURED_PH_RSS_GIB = 1.2
"""Measured peak RSS per frame at 250 C-alpha (PRELIM-TEST section 5)."""

MEASURED_PH_N_CA = 250
"""C-alpha count associated with :data:`MEASURED_PH_RSS_GIB`."""

GUDHI_IMPORT_MESSAGE = (
    "GUDHI is not importable.  This project uses the user-fetched wheel "
    "unpacked at tmp/gudhi_pkg and imported via the repository-root-relative "
    "PYTHONPATH (DECISIONS D-7):\n"
    "    PYTHONPATH=tmp/gudhi_pkg python -m adapted.pydais.run ...\n"
    "Do NOT install GUDHI (AGENTS.md forbids installs).")

_GUDHI = None


def import_gudhi():
    """Import and return :mod:`gudhi`, or raise an actionable D-7 error."""
    global _GUDHI
    if _GUDHI is not None:
        return _GUDHI
    try:
        import gudhi  # noqa: F401  (deliberately lazy)
    except Exception as exc:
        raise ImportError(GUDHI_IMPORT_MESSAGE) from exc
    _GUDHI = gudhi
    return gudhi


@dataclass(frozen=True)
class Feature:
    """One persistent-homology feature with its participating atom set."""

    frame_t: int
    feature_id: int
    dim: int
    birth: float
    death: float
    atoms: tuple

    @property
    def n_atoms(self):
        return len(self.atoms)

    def as_row(self, system):
        return {
            "system": str(system),
            "frame_t": int(self.frame_t),
            "feature_id": int(self.feature_id),
            "dim": int(self.dim),
            "birth": float(self.birth),
            "death": float(self.death),
            "n_atoms": int(self.n_atoms),
        }


def _finite_positive(value):
    return bool(np.isfinite(value))


def persistence_for_frame(points, frame_t=1, feat_dims=FEAT_DIMS,
                          max_edge_length=RIPS_MAX_EDGE_LENGTH_A,
                          max_dim=SIMPLEX_TREE_MAX_DIM):
    """Compute one frame's finite H1/H2 features with atom-set locations.

    H0/essential pairs are dropped unless explicitly requested via
    ``feat_dims``; for the retained dimensions a pair must satisfy
    ``death > birth`` and carry a non-empty death simplex.  Feature order
    and IDs are deterministic: sorted by ``(dim, birth, death, atoms)`` and
    numbered from 1 within the frame.
    """
    gudhi = import_gudhi()
    pts = np.asarray(points, dtype=np.float64)
    if pts.ndim != 2 or pts.shape[1] != 3 or pts.shape[0] == 0:
        raise ValueError(f"points must be (N,3) non-empty (got {pts.shape})")
    if not np.all(np.isfinite(pts)):
        raise ValueError("points contain non-finite coordinates")

    rips = gudhi.RipsComplex(
        points=pts.tolist(), max_edge_length=float(max_edge_length))
    st = rips.create_simplex_tree(max_dimension=int(max_dim))
    st.persistence(homology_coeff_field=2, min_persistence=0.0)
    pairs = st.persistence_pairs()

    collected = []
    for birth_simplex, death_simplex in pairs:
        if len(birth_simplex) == 0 or len(death_simplex) == 0:
            continue  # essential / unpaired
        dim = len(birth_simplex) - 1
        if dim not in tuple(int(d) for d in feat_dims):
            continue
        birth = float(st.filtration([int(v) for v in birth_simplex]))
        death = float(st.filtration([int(v) for v in death_simplex]))
        if not (_finite_positive(birth) and _finite_positive(death)):
            continue
        if not death > birth:
            continue
        atoms = tuple(sorted({int(v) for v in birth_simplex} |
                             {int(v) for v in death_simplex}))
        if len(atoms) < dim + 2:
            raise ValueError(
                f"frame {frame_t}: H{dim} feature has only {len(atoms)} "
                f"vertices in birth/death simplices (<{dim + 2})")
        collected.append((dim, birth, death, atoms))

    collected.sort(key=lambda item: (item[0], item[1], item[2], item[3]))
    features = []
    for feature_id, (dim, birth, death, atoms) in enumerate(
            collected, start=1):
        features.append(Feature(
            frame_t=int(frame_t), feature_id=int(feature_id), dim=int(dim),
            birth=float(birth), death=float(death), atoms=tuple(atoms)))
    return features


def features_to_rows(system, features):
    """Convert features to validated ``dais_features`` row dicts."""
    return [f.as_row(system) for f in features]


def write_feature_store(csv_path, atoms_path, system, features):
    """Write the per-frame features CSV and its atom-set NPZ.

    ``feature_atoms.npz`` stores parallel arrays for every feature in CSV
    row order: ``frame_t``, ``feature_id``, ``dim``, ``birth``, ``death``,
    plus ``atom_indices`` (concatenated) and ``atom_offsets`` (length
    n_features + 1).  No pickle is required to read it.
    """
    features = list(features)
    rows = features_to_rows(system, features)
    io.write_table(csv_path, "dais_features", rows)

    atom_indices = []
    atom_offsets = [0]
    for feature in features:
        atom_indices.extend(int(a) for a in feature.atoms)
        atom_offsets.append(len(atom_indices))
    payload = {
        "frame_t": np.asarray([f.frame_t for f in features], dtype=np.int64),
        "feature_id": np.asarray(
            [f.feature_id for f in features], dtype=np.int64),
        "dim": np.asarray([f.dim for f in features], dtype=np.int64),
        "birth": np.asarray([f.birth for f in features], dtype=np.float64),
        "death": np.asarray([f.death for f in features], dtype=np.float64),
        "atom_indices": np.asarray(atom_indices, dtype=np.int64),
        "atom_offsets": np.asarray(atom_offsets, dtype=np.int64),
        "system": np.asarray(str(system)),
    }
    parent = os.path.dirname(os.path.abspath(atoms_path))
    os.makedirs(parent, exist_ok=True)
    with open(atoms_path, "wb") as handle:
        np.savez_compressed(handle, **payload)
    return csv_path, atoms_path


def read_feature_store(atoms_path):
    """Read ``feature_atoms.npz`` into a list of :class:`Feature`."""
    features = []
    with np.load(atoms_path, allow_pickle=False) as data:
        frame_t = np.asarray(data["frame_t"], dtype=np.int64)
        feature_id = np.asarray(data["feature_id"], dtype=np.int64)
        dim = np.asarray(data["dim"], dtype=np.int64)
        birth = np.asarray(data["birth"], dtype=np.float64)
        death = np.asarray(data["death"], dtype=np.float64)
        atom_indices = np.asarray(data["atom_indices"], dtype=np.int64)
        atom_offsets = np.asarray(data["atom_offsets"], dtype=np.int64)
    if atom_offsets.size != len(frame_t) + 1:
        raise ValueError(f"{atoms_path}: atom_offsets length mismatch")
    for i in range(len(frame_t)):
        atoms = tuple(int(a) for a in
                      atom_indices[atom_offsets[i]:atom_offsets[i + 1]])
        features.append(Feature(
            frame_t=int(frame_t[i]), feature_id=int(feature_id[i]),
            dim=int(dim[i]), birth=float(birth[i]), death=float(death[i]),
            atoms=atoms))
    return features


def group_features_by_frame(features, n_frames=None):
    """Group a flat feature list into ``[frame1_features, ...]`` lists."""
    if not features:
        return [[] for _ in range(int(n_frames or 0))]
    max_t = max(int(f.frame_t) for f in features)
    n = int(n_frames) if n_frames is not None else max_t
    if max_t > n:
        raise ValueError(f"feature frame_t {max_t} exceeds n_frames={n}")
    grouped = [[] for _ in range(n)]
    for feature in features:
        grouped[int(feature.frame_t) - 1].append(feature)
    for frame_list in grouped:
        frame_list.sort(key=lambda f: f.feature_id)
    return grouped


def available_ram_bytes():
    """Best-effort available RAM in bytes (Linux /proc, sysconf fallback)."""
    try:
        with open("/proc/meminfo") as handle:
            for line in handle:
                if line.startswith("MemAvailable:"):
                    return int(line.split()[1]) * 1024
    except OSError:
        pass
    try:
        pages = os.sysconf("SC_AVPHYS_PAGES")
        page_size = os.sysconf("SC_PAGE_SIZE")
        if pages > 0 and page_size > 0:
            return int(pages) * int(page_size)
    except (ValueError, OSError, AttributeError):
        pass
    return 4 * 1024 ** 3  # conservative fallback: 4 GiB


def cpu_count():
    """Available logical CPUs (affinity-aware where supported)."""
    try:
        return max(1, len(os.sched_getaffinity(0)))
    except (AttributeError, OSError):
        return max(1, int(os.cpu_count() or 1))


def estimate_worker_rss_gib(n_ca):
    """Estimated peak RSS per PH worker (GiB), cubic in C-alpha count."""
    n_ca = max(1, int(n_ca))
    scaled = MEASURED_PH_RSS_GIB * (n_ca / float(MEASURED_PH_N_CA)) ** 3
    return max(0.05, float(scaled))


def memory_worker_cap(n_ca, n_frames=None,
                      safety_fraction=MEMORY_SAFETY_FRACTION):
    """Return a MEMORY_SAFETY_FRACTION-style worker cap from available RAM."""
    per_worker = estimate_worker_rss_gib(n_ca)
    budget = float(safety_fraction) * available_ram_bytes()
    cap = int(max(1, budget // (per_worker * 1024 ** 3)))
    if n_frames is not None:
        cap = min(cap, max(1, int(n_frames)))
    return max(1, cap)


def worker_plan(n_ca, n_frames, requested_workers=None):
    """Resolve the effective worker count and its memory rationale."""
    mem_cap = memory_worker_cap(n_ca, n_frames=n_frames)
    cpus = cpu_count()
    if requested_workers is None:
        workers = min(cpus, mem_cap, max(1, int(n_frames)))
    else:
        workers = min(max(1, int(requested_workers)), mem_cap,
                      max(1, int(n_frames)))
    return {
        "workers": int(max(1, workers)),
        "cpu_count": int(cpus),
        "memory_cap": int(mem_cap),
        "n_frames": int(n_frames),
        "n_ca": int(n_ca),
        "estimated_rss_gib_per_worker": estimate_worker_rss_gib(n_ca),
        "available_ram_gib": available_ram_bytes() / 1024 ** 3,
        "memory_safety_fraction": float(MEMORY_SAFETY_FRACTION),
    }


def _persistence_worker(task):
    """Top-level worker: (frame_t, points, kwargs) -> result tuple."""
    frame_t, points, kwargs = task
    for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                "NUMEXPR_NUM_THREADS"):
        os.environ[var] = "1"
    t0 = time.perf_counter()
    features = persistence_for_frame(points, frame_t=frame_t, **kwargs)
    elapsed = time.perf_counter() - t0
    rss_kib = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return frame_t, features, elapsed, int(rss_kib)


def run_persistence(frames, csv_path, atoms_path, system,
                    n_workers=None, feat_dims=FEAT_DIMS,
                    max_edge_length=RIPS_MAX_EDGE_LENGTH_A,
                    max_dim=SIMPLEX_TREE_MAX_DIM, log_every=25):
    """Run PH over all frames and write ``dais_features`` + atom-set NPZ.

    Parameters
    ----------
    frames : (n_frames, n_ca, 3) array-like
        C-alpha coordinates in arm order (frame_t = 1 .. n_frames).
    n_workers : int or None
        Requested pool size; always capped by the memory guard and CPU
        count.  ``None`` uses min(cpu_count, memory_cap, n_frames).

    Returns
    -------
    dict with ``n_features``, ``worker_plan``, ``wall_seconds``,
    ``frame_seconds_sum``, ``max_worker_rss_kib`` and the written paths.
    """
    coords = np.asarray(frames, dtype=np.float64)
    if coords.ndim != 3 or coords.shape[2] != 3 or coords.shape[0] < 1:
        raise ValueError(f"frames must be (n, n_ca, 3) non-empty "
                         f"(got {coords.shape})")
    n_frames, n_ca, _ = coords.shape
    plan = worker_plan(n_ca, n_frames, n_workers)
    import_gudhi()  # fail before spawning a pool

    kwargs = {
        "feat_dims": tuple(int(d) for d in feat_dims),
        "max_edge_length": float(max_edge_length),
        "max_dim": int(max_dim),
    }
    tasks = [(t + 1, coords[t], kwargs) for t in range(n_frames)]
    all_features = []
    frame_times = []
    max_rss_kib = 0
    t_start = time.perf_counter()

    if plan["workers"] > 1 and n_frames > 1:
        import multiprocessing as mp
        try:
            ctx = mp.get_context("fork")
        except ValueError:  # pragma: no cover - non-POSIX fallback
            ctx = mp.get_context()
        with ctx.Pool(processes=plan["workers"]) as pool:
            for i, (frame_t, features, elapsed, rss_kib) in enumerate(
                    pool.imap(_persistence_worker, tasks, chunksize=1),
                    start=1):
                all_features.extend(features)
                frame_times.append(elapsed)
                max_rss_kib = max(max_rss_kib, rss_kib)
                if log_every and (i % log_every == 0 or i == n_frames):
                    logger.info(
                        "PH %s: %d/%d frames (last %.3f s, max child RSS "
                        "%.1f MiB)", system, i, n_frames, elapsed,
                        max_rss_kib / 1024.0)
    else:
        for i, task in enumerate(tasks, start=1):
            frame_t, features, elapsed, rss_kib = _persistence_worker(task)
            all_features.extend(features)
            frame_times.append(elapsed)
            max_rss_kib = max(max_rss_kib, rss_kib)
            if log_every and (i % log_every == 0 or i == n_frames):
                logger.info(
                    "PH %s: %d/%d frames (last %.3f s, max RSS %.1f MiB)",
                    system, i, n_frames, elapsed, max_rss_kib / 1024.0)

    wall = time.perf_counter() - t_start
    all_features.sort(key=lambda f: (f.frame_t, f.feature_id))
    write_feature_store(csv_path, atoms_path, system, all_features)
    logger.info(
        "PH %s complete: %d features in %.2f s (%.3f s/frame wall, "
        "%d workers, max child RSS %.1f MiB)",
        system, len(all_features), wall, wall / n_frames,
        plan["workers"], max_rss_kib / 1024.0)
    return {
        "n_features": len(all_features),
        "worker_plan": plan,
        "wall_seconds": float(wall),
        "frame_seconds_sum": float(np.sum(frame_times)),
        "frame_seconds_mean": float(np.mean(frame_times)),
        "max_worker_rss_kib": int(max_rss_kib),
        "csv_path": csv_path,
        "atoms_path": atoms_path,
    }