"""Shared hotspot stage: threshold -> exposure admittance -> DBSCAN -> merge.

Pipeline (EXPLORE-REPORT section 2; M1-PLAN Task 3):

1. keep voxels with occupancy >= threshold;
2. keep only voxels within ``VOXEL_ADMITTANCE_RADIUS_A`` (3.5 A, D-4) of
   an exposed heavy atom (cKDTree query over the pooled exposure set);
3. DBSCAN (``eps=DBSCAN_EPS_A``, ``min_samples=DBSCAN_MIN_SAMPLES``) on the
   admissible voxel coordinates (Angstrom; the original clusters in index
   space, equivalent at 1 A spacing);
4. cross-probe merge at >= ``MERGE_OVERLAP_FRACTION`` voxel overlap using
   an order-independent union-find over exact voxel sets.

The original's O(N^2) vp-tree hotspot search and its composite
size/protrusion/convexity/... score zoo are deliberately NOT ported
(EXPLORE-REPORT 3.5/3.6); only hotspot voxels, probe membership and patch
residues feed the downstream FF ranking.

References: Koseki et al. 2025 (JCIM 65:5567,
doi:10.1021/acs.jcim.4c02111) and the DAIS paper (CSBJ 21:2950,
doi:10.1016/j.csbj.2023.05.009).  Clean-room implementation; no AGPL
source text copied.

Deviations: 3.5 A radii (D-4, paper value; original code 5.0 A);
exposure is a Shrake-Rupley approximation; mode-A occupancy uses
WHAM-weighted-mean aggregation replacing max-over-runs; LOWESS is
M2-only (n/a here).
"""

import itertools
import logging
import math
from dataclasses import dataclass

import numpy as np
from scipy.spatial import cKDTree
from sklearn.cluster import DBSCAN

from adapted.common.constants import (
    DBSCAN_EPS_A,
    DBSCAN_MIN_SAMPLES,
    MERGE_OVERLAP_FRACTION,
    VOXEL_ADMITTANCE_RADIUS_A,
)
from adapted.common.grids import linear_indices

logger = logging.getLogger(__name__)


@dataclass
class Cluster:
    """One per-probe DBSCAN cluster (exact voxel set)."""

    probe: str
    voxel_indices: np.ndarray   # (N,3) int
    voxel_flat: np.ndarray      # (N,) int, C order
    positions: np.ndarray       # (N,3) float

    @property
    def n_voxels(self):
        return int(self.voxel_indices.shape[0])


@dataclass
class Hotspot:
    """Merged cross-probe hotspot (exact voxel set + probe tags)."""

    spot_id: int
    voxel_indices: np.ndarray   # (N,3) int
    voxel_flat: np.ndarray      # (N,) int
    positions: np.ndarray       # (N,3) float
    probe_types: tuple
    centroid: np.ndarray        # (3,) float

    @property
    def n_voxels(self):
        return int(self.voxel_indices.shape[0])


def threshold_indices(values, threshold):
    """Voxel indices with value >= threshold (NaNs excluded)."""
    values = np.asarray(values)
    mask = np.asarray(values >= float(threshold), dtype=bool)
    return np.argwhere(mask).astype(np.int64)


def admissible_mask(voxel_positions, exposed_positions, radius):
    """Boolean mask: voxel has an exposed atom within ``radius`` (A)."""
    voxel_positions = np.asarray(voxel_positions, dtype=np.float64)
    exposed_positions = np.asarray(exposed_positions, dtype=np.float64)
    if voxel_positions.shape[0] == 0:
        return np.zeros(0, dtype=bool)
    if exposed_positions.shape[0] == 0:
        return np.zeros(voxel_positions.shape[0], dtype=bool)
    tree = cKDTree(exposed_positions)
    dist, _ = tree.query(voxel_positions, k=1,
                         distance_upper_bound=float(radius))
    return np.isfinite(dist)


def run_dbscan(voxel_indices, voxel_positions, eps=DBSCAN_EPS_A,
               min_samples=DBSCAN_MIN_SAMPLES):
    """DBSCAN on voxel coordinates; returns clusters sorted by min flat idx.

    Noise voxels (label -1) are dropped, matching the original's
    behaviour of not emitting sub-threshold-density points as clusters.
    """
    voxel_indices = np.asarray(voxel_indices, dtype=np.int64).reshape(-1, 3)
    voxel_positions = np.asarray(voxel_positions, dtype=np.float64)
    if voxel_indices.shape[0] == 0:
        return []
    labels = DBSCAN(eps=float(eps), min_samples=int(min_samples)).fit_predict(
        voxel_positions)
    clusters = []
    for label in sorted(set(labels) - {-1}):
        sel = np.where(labels == label)[0]
        clusters.append(voxel_indices[sel])
    return clusters


def detect_probe_clusters(probe_name, grid, threshold, exposure,
                          admittance_radius=VOXEL_ADMITTANCE_RADIUS_A,
                          eps=DBSCAN_EPS_A,
                          min_samples=DBSCAN_MIN_SAMPLES):
    """Threshold + exposure-admittance + DBSCAN for one probe."""
    idx = threshold_indices(grid.values, threshold)
    positions = grid.voxel_positions(idx)
    keep = admissible_mask(positions, exposure.positions, admittance_radius)
    idx = idx[keep]
    positions = positions[keep]
    raw_clusters = run_dbscan(idx, positions, eps=eps,
                              min_samples=min_samples)
    clusters = []
    for vox in raw_clusters:
        pos = grid.voxel_positions(vox)
        clusters.append(Cluster(
            probe=str(probe_name),
            voxel_indices=vox,
            voxel_flat=linear_indices(vox, grid.shape),
            positions=pos,
        ))
    clusters.sort(key=lambda c: int(c.voxel_flat.min()))
    logger.info(
        "Probe %s: threshold=%.6g -> %d voxels above; %d admissible; "
        "%d DBSCAN clusters",
        probe_name, float(threshold), int(np.count_nonzero(
            grid.values >= float(threshold))), int(idx.shape[0]),
        len(clusters),
    )
    return clusters


class _UnionFind:
    def __init__(self, n):
        self.parent = list(range(n))
        self.rank = [0] * n

    def find(self, x):
        while self.parent[x] != x:
            self.parent[x] = self.parent[self.parent[x]]
            x = self.parent[x]
        return x

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra == rb:
            return
        if self.rank[ra] < self.rank[rb]:
            ra, rb = rb, ra
        self.parent[rb] = ra
        if self.rank[ra] == self.rank[rb]:
            self.rank[ra] += 1


def merge_clusters(clusters_by_probe, grid, fraction=MERGE_OVERLAP_FRACTION):
    """Order-independent cross-probe merge of exact voxel sets.

    Two clusters merge when ``|A ∩ B| >= ceil(fraction * min(|A|,|B|))``.
    This is the union of the original's two directional tests
    (``|A∩B| >= ceil(f*|A|)`` OR ``|A∩B| >= ceil(f*|B|)``), which makes the
    result independent of cluster iteration order.
    """
    all_clusters = []
    for probe in sorted(clusters_by_probe):
        all_clusters.extend(clusters_by_probe[probe])
    if not all_clusters:
        return []

    voxel_to_clusters = {}
    for cid, cluster in enumerate(all_clusters):
        for flat in cluster.voxel_flat:
            voxel_to_clusters.setdefault(int(flat), []).append(cid)

    pair_counts = {}
    for cids in voxel_to_clusters.values():
        if len(cids) < 2:
            continue
        for a, b in itertools.combinations(sorted(cids), 2):
            pair_counts[(a, b)] = pair_counts.get((a, b), 0) + 1

    uf = _UnionFind(len(all_clusters))
    for (a, b), count in pair_counts.items():
        min_size = min(all_clusters[a].n_voxels, all_clusters[b].n_voxels)
        if count >= math.ceil(min_size * float(fraction)):
            uf.union(a, b)

    groups = {}
    for cid in range(len(all_clusters)):
        groups.setdefault(uf.find(cid), []).append(cid)

    merged = []
    for cids in groups.values():
        flat = np.unique(np.concatenate(
            [all_clusters[c].voxel_flat for c in cids]))
        idx = np.column_stack(np.unravel_index(
            flat, tuple(int(s) for s in grid.shape))).astype(np.int64)
        positions = grid.voxel_positions(idx)
        probes = tuple(sorted({all_clusters[c].probe for c in cids}))
        merged.append({
            "voxel_indices": idx,
            "voxel_flat": flat,
            "positions": positions,
            "probe_types": probes,
            "centroid": positions.mean(axis=0),
            "min_flat": int(flat.min()),
        })
    merged.sort(key=lambda m: m["min_flat"])

    hotspots = []
    for spot_id, item in enumerate(merged, start=1):
        hotspots.append(Hotspot(
            spot_id=spot_id,
            voxel_indices=item["voxel_indices"],
            voxel_flat=item["voxel_flat"],
            positions=item["positions"],
            probe_types=item["probe_types"],
            centroid=item["centroid"],
        ))
    logger.info(
        "Merged %d per-probe clusters into %d hotspots (probes=%s)",
        len(all_clusters), len(hotspots),
        sorted({p for h in hotspots for p in h.probe_types}),
    )
    return hotspots


def threshold_sweep(grid, exposure, thresholds,
                    admittance_radius=VOXEL_ADMITTANCE_RADIUS_A,
                    eps=DBSCAN_EPS_A,
                    min_samples=DBSCAN_MIN_SAMPLES,
                    probe_name="sweep"):
    """Cluster counts at candidate thresholds (M4 threshold-calibration aid).

    Returns a list of dicts with threshold, n_voxels_above, n_admissible,
    n_clusters.  No threshold is selected here (DECISIONS D-8).
    """
    results = []
    for threshold in thresholds:
        idx = threshold_indices(grid.values, threshold)
        positions = grid.voxel_positions(idx)
        keep = admissible_mask(positions, exposure.positions,
                               admittance_radius)
        admissible = int(np.count_nonzero(keep))
        clusters = run_dbscan(idx[keep], positions[keep], eps=eps,
                              min_samples=min_samples)
        results.append({
            "threshold": float(threshold),
            "n_voxels_above": int(idx.shape[0]),
            "n_admissible": admissible,
            "n_clusters": len(clusters),
        })
        logger.info(
            "  sweep[%s] threshold=%.6g: above=%d admissible=%d clusters=%d",
            probe_name, float(threshold), int(idx.shape[0]), admissible,
            len(clusters),
        )
    return results


def candidate_thresholds(values, n_candidates=12):
    """Log-spaced candidate thresholds from the positive value range.

    Used by the mode-A threshold-sweep helper.  The range spans the
    positive occupancy distribution; M4 picks the value empirically
    (target ~20-30 raw clusters, D-8).
    """
    values = np.asarray(values, dtype=np.float64)
    positive = values[np.isfinite(values) & (values > 0.0)]
    if positive.size == 0:
        return np.array([0.0])
    lo = max(float(positive.min()), float(positive.max()) * 1e-6)
    hi = float(positive.max())
    if hi <= lo:
        return np.array([lo])
    return np.geomspace(lo, hi, int(n_candidates))
