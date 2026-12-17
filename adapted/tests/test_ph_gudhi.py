"""Tests for M2 Task 2 GUDHI persistence + multiprocessing (unittest only).

Run: PYTHONPATH=tmp/gudhi_pkg python -m unittest discover -s adapted/tests \
         -p 'test_ph_gudhi.py' -v
"""

import os
import unittest

import numpy as np

from adapted.common import io
from adapted.common.constants import FEAT_DIMS
from adapted.pydais import ca_frames, ph_gudhi

TOP = os.path.join("tmp", "LFS-hrex", "lig1", "v1.pdb")
TRJ = os.path.join("tmp", "LFS-hrex", "lig1", "v1.xtc")
OUT = os.path.join("adapted", "out", "dais", "tests", "ph_gudhi")
os.makedirs(OUT, exist_ok=True)


class TestSyntheticCircle(unittest.TestCase):
    def test_circle_30_one_dominant_h1_no_h2(self):
        # At this Rips scale the 30-gon has one finite H1 loop and no H2.
        # (Larger scales enter higher Rips homotopy types; scale 1.8 is
        # just past loop death and before that regime.)
        n = 30
        angles = np.linspace(0.0, 2.0 * np.pi, n, endpoint=False)
        points = np.column_stack([
            np.cos(angles), np.sin(angles), np.zeros(n)])
        features = ph_gudhi.persistence_for_frame(
            points, frame_t=1, max_edge_length=1.8)
        h1 = [f for f in features if f.dim == 1]
        h2 = [f for f in features if f.dim == 2]
        self.assertEqual(len(h1), 1, features)
        self.assertEqual(len(h2), 0, features)
        self.assertGreater(h1[0].death - h1[0].birth, 1.0)
        self.assertGreaterEqual(len(h1[0].atoms), 3)
        self.assertEqual(h1[0].feature_id, 1)


class TestWorkerGuard(unittest.TestCase):
    def test_memory_worker_cap_scales_and_caps(self):
        small = ph_gudhi.worker_plan(121, 100)
        self.assertGreaterEqual(small["workers"], 1)
        self.assertLessEqual(small["workers"], small["cpu_count"])
        self.assertLessEqual(small["workers"], small["memory_cap"])
        huge = ph_gudhi.worker_plan(10000, 10)
        self.assertEqual(huge["workers"], 1)
        self.assertLess(huge["memory_cap"], small["memory_cap"])
        requested = ph_gudhi.worker_plan(121, 100, requested_workers=2)
        self.assertEqual(requested["workers"], 2)
        self.assertGreater(requested["available_ram_gib"], 0.0)


@unittest.skipUnless(os.path.exists(TOP) and os.path.exists(TRJ),
                     "LFS-HREX lig1 data not available")
class TestRealLig1Slice(unittest.TestCase):
    def test_25_frame_features_and_atom_sets(self):
        frame_path = os.path.join(OUT, "slice25.npz")
        extraction = ca_frames.extract_ca_frames(
            TOP, TRJ, frame_path, system="slice25",
            frame_indices=np.arange(25, dtype=np.int64))
        csv_path = os.path.join(OUT, "dais_features.csv")
        atoms_path = os.path.join(OUT, "feature_atoms.npz")
        stats = ph_gudhi.run_persistence(
            extraction["coords"], csv_path, atoms_path,
            system="slice25", n_workers=2, log_every=0)
        self.assertGreater(stats["n_features"], 0)
        self.assertEqual(stats["worker_plan"]["workers"], 2)
        self.assertGreater(stats["max_worker_rss_kib"], 0)
        self.assertGreater(stats["wall_seconds"], 0.0)

        rows = io.read_table(csv_path, "dais_features")
        features = ph_gudhi.read_feature_store(atoms_path)
        self.assertEqual(len(rows), len(features))
        self.assertEqual(len(rows), stats["n_features"])
        grouped = ph_gudhi.group_features_by_frame(features, n_frames=25)
        self.assertEqual(len(grouped), 25)
        self.assertTrue(all(len(frame) > 0 for frame in grouped))
        n_ca = extraction["coords"].shape[1]
        for row, feature in zip(rows, features):
            self.assertEqual(row["frame_t"], feature.frame_t)
            self.assertEqual(row["feature_id"], feature.feature_id)
            self.assertEqual(row["n_atoms"], len(feature.atoms))
            self.assertIn(feature.dim, FEAT_DIMS)
            self.assertGreater(feature.death, feature.birth)
            self.assertGreaterEqual(len(feature.atoms), feature.dim + 2)
            self.assertGreaterEqual(min(feature.atoms), 0)
            self.assertLess(max(feature.atoms), n_ca)