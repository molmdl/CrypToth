"""Synthetic tests for the shared hotspot stage + exposure (M1 Task 3).

Fixture: two well-separated Gaussian occupancy blobs on a 40^3 grid plus
an exposed-atom slab per blob.  Expected: exactly 2 hotspots, correct
patch residues, cross-probe merge of a duplicated blob, and monotone
non-increasing cluster counts under a threshold sweep.

Plain stdlib unittest.  Run with:
    python -m unittest discover -s adapted/tests -p 'test_*.py' -v
"""

import os
import unittest

import numpy as np

from adapted.common.grids import DXGrid
from adapted.pyhotspot.exposure import (
    ExposureResult,
    compute_exposure,
    fibonacci_sphere,
    select_frame_indices,
    shrake_rupley_sasa,
)
from adapted.pyhotspot.hotspot_stage import (
    detect_probe_clusters,
    merge_clusters,
    threshold_sweep,
)
from adapted.pyhotspot.patches import compute_patches

FIXTURE_DIR = os.path.join("adapted", "tests", "fixtures")
FIXTURE = os.path.join(FIXTURE_DIR, "synthetic_hotspots.npz")
SHAPE = (40, 40, 40)
ORIGIN = np.array([0.5, 0.5, 0.5])


def _make_grid(values):
    spacing = 1.0
    edges = tuple(ORIGIN[i] - spacing / 2
                  + np.arange(SHAPE[i] + 1) * spacing for i in range(3))
    midpoints = tuple(ORIGIN[i] + np.arange(SHAPE[i]) * spacing
                      for i in range(3))
    return DXGrid(values=np.asarray(values, dtype=np.float64),
                  origin=ORIGIN.copy(),
                  delta=np.array([spacing] * 3),
                  edges=edges, midpoints=midpoints)


def _build_fixture():
    """Create the synthetic fixture arrays (deterministic)."""
    idx = np.argwhere(np.ones(SHAPE, dtype=bool))

    def blob(center, sigma=2.0):
        d2 = ((idx - np.asarray(center)) ** 2).sum(axis=1)
        return np.exp(-d2 / (2.0 * sigma ** 2))

    values = np.maximum(blob((10, 10, 10)), blob((30, 30, 30))).reshape(SHAPE)

    positions, atom_ids, resids, resnames = [], [], [], []
    aid = 0
    for center, resid, resname in (((10, 10, 10), 101, "ALA"),
                                   ((30, 30, 30), 202, "GLY")):
        offsets = np.argwhere(np.ones((13, 13, 13), dtype=bool)) - 6
        for off in offsets:
            positions.append(np.asarray(center) + off)
            atom_ids.append(aid)
            resids.append(resid)
            resnames.append(resname)
            aid += 1
    return {
        "values": values,
        "origin": ORIGIN,
        "delta": np.array([1.0, 1.0, 1.0]),
        "exposed_positions": np.asarray(positions, dtype=np.float64),
        "exposed_atom_indices": np.asarray(atom_ids, dtype=np.int64),
        "exposed_resids": np.asarray(resids, dtype=np.int64),
        "exposed_resnames": np.asarray(resnames),
    }


def _ensure_fixture():
    os.makedirs(FIXTURE_DIR, exist_ok=True)
    if not os.path.exists(FIXTURE):
        data = _build_fixture()
        np.savez_compressed(FIXTURE, **data)
    return np.load(FIXTURE)


def _exposure_from_fixture(data):
    atoms = np.asarray(data["exposed_atom_indices"], dtype=np.int64)
    return ExposureResult(
        sasa_max=np.ones(atoms.size),
        exposed_mask=np.ones(atoms.size, dtype=bool),
        exposed_indices=atoms,
        positions=np.asarray(data["exposed_positions"], dtype=np.float64),
        atom_indices=atoms,
        frame_indices=np.zeros(atoms.size, dtype=np.int64),
    )


class TestExposure(unittest.TestCase):
    def test_fibonacci_sphere_unit_vectors(self):
        pts = fibonacci_sphere(64)
        self.assertEqual(pts.shape, (64, 3))
        np.testing.assert_allclose(np.linalg.norm(pts, axis=1), 1.0,
                                   atol=1e-12)

    def test_single_atom_full_sphere(self):
        sasa = shrake_rupley_sasa(np.zeros((1, 3)), np.array([1.7]))
        expected = 4.0 * np.pi * (1.7 + 1.4) ** 2
        self.assertAlmostEqual(float(sasa[0]), expected, places=6)

    def test_buried_atom_loses_sasa(self):
        center = np.zeros((1, 3))
        neighbors = np.array([[3.0, 0, 0], [-3.0, 0, 0], [0, 3.0, 0],
                              [0, -3.0, 0], [0, 0, 3.0], [0, 0, -3.0]])
        positions = np.vstack([center, neighbors])
        radii = np.full(len(positions), 1.7)
        sasa = shrake_rupley_sasa(positions, radii)
        full = 4.0 * np.pi * (1.7 + 1.4) ** 2
        self.assertLess(float(sasa[0]), 0.5 * full)
        self.assertGreater(float(sasa[1]), 0.0)

    def test_max_over_frames_exposure(self):
        # Frame 0: neighbours far away (central atom exposed).
        # Frame 1: neighbours close (central atom buried).
        # max-over-frames must keep the central atom exposed.
        center = np.zeros((1, 3))
        directions = np.array([[1, 0, 0], [-1, 0, 0], [0, 1, 0],
                               [0, -1, 0], [0, 0, 1], [0, 0, -1]],
                              dtype=float)
        far = center + 100.0 * directions
        near = center + 3.0 * directions
        frames = np.stack([np.vstack([center, far]),
                           np.vstack([center, near])])
        elements = np.array(["C"] * 7)
        result = compute_exposure(frames, elements)
        self.assertTrue(result.exposed_mask[0])
        self.assertIn(0, result.exposed_indices)

    def test_select_frame_indices(self):
        idx = select_frame_indices(30008, 100)
        self.assertEqual(idx.size, 100)
        self.assertEqual(int(idx[0]), 0)
        self.assertEqual(int(idx[-1]), 30007)
        self.assertEqual(np.unique(idx).size, 100)
        self.assertEqual(select_frame_indices(50, 100).size, 50)


class TestHotspotStage(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = _ensure_fixture()
        cls.grid = _make_grid(cls.data["values"])
        cls.exposure = _exposure_from_fixture(cls.data)
        cls.resids = np.asarray(cls.data["exposed_resids"], dtype=np.int64)
        cls.resnames = np.asarray(cls.data["exposed_resnames"])

    def test_two_blobs_two_hotspots(self):
        clusters = detect_probe_clusters("A", self.grid, 0.2, self.exposure)
        self.assertEqual(len(clusters), 2)
        hotspots = merge_clusters({"A": clusters}, self.grid)
        self.assertEqual(len(hotspots), 2)
        for hotspot in hotspots:
            self.assertEqual(hotspot.probe_types, ("A",))
            self.assertGreaterEqual(hotspot.n_voxels, 7)

    def test_patch_residues(self):
        clusters = detect_probe_clusters("A", self.grid, 0.2, self.exposure)
        hotspots = merge_clusters({"A": clusters}, self.grid)
        patches = compute_patches(hotspots, self.exposure,
                                  self.resids, self.resnames)
        self.assertEqual(len(patches), 2)
        by_resid = {tuple(p.resids): p for p in patches.values()}
        self.assertIn((101,), by_resid)
        self.assertIn((202,), by_resid)
        self.assertEqual(by_resid[(101,)].resnames.tolist(), ["ALA"])
        self.assertEqual(by_resid[(202,)].resnames.tolist(), ["GLY"])

    def test_cross_probe_merge_duplicate_blob(self):
        clusters_a = detect_probe_clusters("A", self.grid, 0.2, self.exposure)
        # Probe B sees exactly the same two blobs (duplicate voxel sets).
        clusters_b = detect_probe_clusters("B", self.grid, 0.2, self.exposure)
        hotspots = merge_clusters({"A": clusters_a, "B": clusters_b},
                                  self.grid)
        self.assertEqual(len(hotspots), 2)
        for hotspot in hotspots:
            self.assertEqual(hotspot.probe_types, ("A", "B"))
            # identical sets -> union is not larger than one copy
            self.assertEqual(hotspot.n_voxels, clusters_a[0].n_voxels)

    def test_merge_order_independent(self):
        clusters = detect_probe_clusters("A", self.grid, 0.2, self.exposure)
        h1 = merge_clusters({"A": clusters, "B": clusters}, self.grid)
        h2 = merge_clusters({"B": list(reversed(clusters)),
                             "A": list(reversed(clusters))}, self.grid)
        sets1 = sorted(tuple(h.voxel_flat) for h in h1)
        sets2 = sorted(tuple(h.voxel_flat) for h in h2)
        self.assertEqual(sets1, sets2)

    def test_threshold_sweep_monotone(self):
        thresholds = [0.05, 0.1, 0.2, 0.4, 0.8, 0.95, 0.99]
        results = threshold_sweep(self.grid, self.exposure, thresholds)
        counts = [r["n_clusters"] for r in results]
        admissible = [r["n_admissible"] for r in results]
        self.assertEqual(counts, sorted(counts, reverse=True))
        self.assertEqual(admissible, sorted(admissible, reverse=True))
        self.assertEqual(counts[0], 2)
        self.assertEqual(counts[-1], 0)


if __name__ == "__main__":
    unittest.main()
