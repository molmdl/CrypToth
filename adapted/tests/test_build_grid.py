"""Mode-A grid-builder tests on the real LFS-HREX inputs (M1 Task 6).

Plain stdlib unittest.  Run with:
    python -m unittest discover -s adapted/tests -p 'test_*.py' -v
"""

import os
import unittest

import numpy as np

from adapted.common import constants
from adapted.common.weights import load_weights
from adapted.pyhotspot.build_grid import (
    build_weighted_occupancy,
    protein_heavy_selection,
    select_probe_type,
)
from adapted.pyhotspot.hotspot_stage import candidate_thresholds

LIG1 = os.path.join("tmp", "LFS-hrex", "lig1")
LIG8 = os.path.join("tmp", "LFS-hrex", "lig8")


class TestProbeIdentification(unittest.TestCase):
    def test_lig1_probe_and_protein(self):
        import MDAnalysis as mda
        u = mda.Universe(os.path.join(LIG1, "v1.pdb"))
        probe = select_probe_type(u)
        self.assertEqual(probe.resname, "L8A")
        self.assertEqual(probe.n_copies, 20)
        self.assertEqual(probe.n_heavy_total, 320)
        self.assertEqual(set(probe.heavy_per_copy), {16})
        protein = protein_heavy_selection(u)
        self.assertEqual(protein["indices"].size, 1016)
        self.assertEqual(int(protein["resids"].min()), 1)
        self.assertEqual(int(protein["resids"].max()), 121)

    def test_lig8_probe(self):
        import MDAnalysis as mda
        u = mda.Universe(os.path.join(LIG8, "v1.pdb"))
        probe = select_probe_type(u)
        self.assertEqual(probe.resname, "1K0")
        self.assertEqual(probe.n_copies, 20)
        self.assertEqual(probe.n_heavy_total, 480)


class TestFrameWeightConsistency(unittest.TestCase):
    def test_lig1_counts(self):
        import MDAnalysis as mda
        u = mda.Universe(os.path.join(LIG1, "v1.pdb"),
                         os.path.join(LIG1, "v1.xtc"))
        self.assertEqual(len(u.trajectory), 30008)
        w = load_weights(os.path.join(LIG1, "weights.xvg"),
                         len(u.trajectory))
        self.assertEqual(len(w), 30008)
        self.assertAlmostEqual(float(w.sum()), 1.0, places=12)

    def test_lig8_counts(self):
        import MDAnalysis as mda
        u = mda.Universe(os.path.join(LIG8, "v1.pdb"),
                         os.path.join(LIG8, "v1.xtc"))
        self.assertEqual(len(u.trajectory), 50008)
        w = load_weights(os.path.join(LIG8, "weights.xvg"),
                         len(u.trajectory))
        self.assertEqual(len(w), 50008)
        self.assertAlmostEqual(float(w.sum()), 1.0, places=12)


class TestWeightedOccupancy(unittest.TestCase):
    def test_small_slice_sum_and_determinism(self):
        import MDAnalysis as mda
        u = mda.Universe(os.path.join(LIG1, "v1.pdb"),
                         os.path.join(LIG1, "v1.xtc"))
        weights = load_weights(os.path.join(LIG1, "weights.xvg"),
                               len(u.trajectory))
        probe = select_probe_type(u)
        protein = protein_heavy_selection(u)
        kwargs = dict(
            probe=probe,
            protein_heavy_indices=protein["indices"],
            weights=weights,
            start=0,
            stop=20,
            stride=1,
            spacing=constants.GRID_SPACING_A,
            exposure_frames=5,
            pbc=True,
        )
        r1 = build_weighted_occupancy(u, **kwargs)
        r2 = build_weighted_occupancy(u, **kwargs)
        self.assertEqual(r1["n_selected"], 20)
        self.assertAlmostEqual(r1["occupancy_sum"], 1.0, places=9)
        self.assertAlmostEqual(r1["weighted_instances"], 320.0, places=6)
        self.assertAlmostEqual(r1["hist_sum"], 320.0, places=6)
        self.assertEqual(r1["occupancy"].shape, (67, 67, 67))
        self.assertEqual(r1["exposure_frame_numbers"].size, 5)
        np.testing.assert_array_equal(r1["occupancy"], r2["occupancy"])

    def test_candidate_thresholds(self):
        values = np.array([0.0, 1e-6, 1e-4, 1e-2])
        thresholds = candidate_thresholds(values, n_candidates=5)
        self.assertEqual(thresholds.size, 5)
        self.assertTrue(np.all(np.diff(thresholds) > 0))
        self.assertTrue(np.all(thresholds > 0))
        self.assertEqual(candidate_thresholds(np.zeros(3)).tolist(), [0.0])


if __name__ == "__main__":
    unittest.main()
