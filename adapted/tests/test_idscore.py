"""Tests for M2 Task 4 pairing/ID scoring (stdlib unittest only).

Run: PYTHONPATH=tmp/gudhi_pkg python -m unittest discover -s adapted/tests \
         -p 'test_idscore.py' -v
"""

import os
import unittest

import numpy as np

from adapted.common import io
from adapted.pydais import idscore, pair

OUT = os.path.join("adapted", "out", "dais", "tests", "idscore")
os.makedirs(OUT, exist_ok=True)

SQRT3_2 = np.sqrt(3.0) / 2.0


def bd_for_r(r):
    """Birth/death arrays with r=sqrt(b^2+d^2), theta=pi/3."""
    r = np.asarray(r, dtype=np.float64)
    return 0.5 * r, SQRT3_2 * r


def series_entry(anchor_id, dim, atoms, birth, death):
    return {
        "anchor_feature_id": anchor_id,
        "dim": dim,
        "anchor_atoms": tuple(atoms),
        "frame_t": list(range(1, len(birth) + 1)),
        "feature_id": [1] * len(birth),
        "birth": list(map(float, birth)),
        "death": list(map(float, death)),
    }


class TestPolarAndMAD(unittest.TestCase):
    def test_arctan2_avoids_b_zero_singularity(self):
        r, theta = idscore.polar_transform([0.0, 1.0], [1.0, 1.0])
        self.assertAlmostEqual(r[0], 1.0)
        self.assertAlmostEqual(theta[0], np.pi / 2.0)
        self.assertTrue(np.all(np.isfinite(theta)))

    def test_mad_rule_strict_and_scaled(self):
        values = np.ones(50)
        values[17] = 4.0
        values[33] = -3.0
        mask, info = idscore.mad_outlier_mask(values)
        self.assertEqual(np.flatnonzero(mask).tolist(), [17, 33])
        self.assertEqual(info["median"], 1.0)
        self.assertEqual(info["mad"], 0.0)
        # Strict bounds: a value equal to med + 5*mad is retained.
        mask2, _ = idscore.mad_outlier_mask(np.ones(10))
        self.assertFalse(np.any(mask2))


class TestPairing(unittest.TestCase):
    def test_unmatched_case_retained_and_boundary_rejected(self):
        case_series = {
            1: series_entry(1, 1, (0, 1, 2, 3), [1.0], [2.0]),
        }
        control_series = {
            1: series_entry(1, 1, (0, 1, 2, 4), [1.0], [2.0]),
        }
        pairs = pair.pair_systems("case", "ctrl", case_series,
                                  control_series)
        self.assertEqual(len(pairs), 1)
        self.assertFalse(pairs[0].matched)
        self.assertIsNone(pairs[0].control_anchor_id)
        scores, skipped = idscore.score_pairs(pairs, n_frames=1)
        self.assertEqual(scores, [])
        self.assertEqual(skipped[0]["pair_id"], 1)
        self.assertIn("novel", skipped[0]["reason"])

    def test_pair_matches_same_dim_and_overlap(self):
        case_series = {
            1: series_entry(1, 1, (0, 1, 2, 3), [1.0, 1.1], [2.0, 2.1]),
            2: series_entry(2, 2, (10, 11, 12, 13), [1.0, 1.1],
                            [2.0, 2.1]),
        }
        control_series = {
            5: series_entry(5, 1, (0, 1, 2, 3, 4), [1.0, 1.1],
                            [2.0, 2.1]),
            6: series_entry(6, 2, (10, 11, 12, 13), [1.0, 1.1],
                            [2.0, 2.1]),
        }
        pairs = pair.pair_systems("case", "ctrl", case_series,
                                  control_series)
        by_id = {p.pair_id: p for p in pairs}
        self.assertEqual(by_id[1].control_anchor_id, 5)
        self.assertEqual(by_id[2].control_anchor_id, 6)


class TestIDScore(unittest.TestCase):
    def test_identical_arms_zero_and_admitted(self):
        t = np.arange(50, dtype=np.float64)
        birth = 1.0 + 0.05 * np.sin(t)
        death = 2.0 + 0.05 * np.cos(t)
        score = idscore.score_series(
            birth, death, birth, death, case="a", control="a",
            pair_id=7, dim=1, n_frames=50)
        self.assertAlmostEqual(score["id_score"], 0.0, places=12)
        self.assertTrue(score["admitted"])
        self.assertAlmostEqual(score["y_case_1"], score["y_ctrl_1"],
                               places=12)
        np.testing.assert_array_equal(score["case_y_outliers"],
                                      score["ctrl_y_outliers"])

    def test_growing_radius_positive_id_over_5(self):
        n = 100
        factor = 1.0 + 0.2 * np.arange(n) / (n - 1.0)
        case_b, case_d = bd_for_r(factor)
        ctrl_b, ctrl_d = bd_for_r(np.ones(n))
        score = idscore.score_series(
            case_b, case_d, ctrl_b, ctrl_d, case="grow",
            control="const", pair_id=1, dim=1, n_frames=n)
        self.assertGreater(score["id_score"], 5.0)
        self.assertGreater(score["id_score"], 0.0)
        self.assertTrue(score["admitted"])
        # Constant-r control is referenced to the CASE r0 (M2-PLAN), so the
        # normalized control starts at 1/r0_ratio, not at its own 1.
        self.assertAlmostEqual(score["y_ctrl_1"], 1.0, places=10)

    def test_control_referenced_to_case_r0_and_gate(self):
        n = 30
        case_b, case_d = bd_for_r(np.ones(n))
        ctrl_b, ctrl_d = bd_for_r(np.full(n, 1.02))
        near = idscore.score_series(
            case_b, case_d, ctrl_b, ctrl_d, pair_id=1, dim=1,
            n_frames=n)
        self.assertAlmostEqual(near["y_case_1"], 1.0, places=10)
        self.assertAlmostEqual(near["y_ctrl_1"], 1.02, places=10)
        self.assertTrue(near["admitted"])

        ctrl_b, ctrl_d = bd_for_r(np.full(n, 1.10))
        far = idscore.score_series(
            case_b, case_d, ctrl_b, ctrl_d, pair_id=2, dim=1,
            n_frames=n)
        self.assertAlmostEqual(far["y_ctrl_1"], 1.10, places=10)
        self.assertFalse(far["admitted"])
        self.assertGreater(abs(far["id_score"]), 0.0)

    def test_mad_outliers_dropped_and_recorded(self):
        n = 100
        r = np.ones(n)
        r[17] = 4.0
        r[33] = 0.25
        case_b, case_d = bd_for_r(r)
        ctrl_b, ctrl_d = bd_for_r(np.ones(n))
        score = idscore.score_series(
            case_b, case_d, ctrl_b, ctrl_d, pair_id=3, dim=1,
            n_frames=n)
        self.assertEqual(score["case_y_outliers"].tolist(), [17, 33])
        self.assertEqual(score["ctrl_y_outliers"].tolist(), [])
        # Dropped from the fit -> the remaining constant baseline gives ~0.
        self.assertAlmostEqual(score["id_score"], 0.0, places=8)

    def test_common_observed_grid_does_not_extrapolate(self):
        n = 40
        case_b = 1.0 + 0.01 * np.arange(n)
        case_d = np.full(n, 2.0)
        ctrl_b = np.full(12, 1.0)
        ctrl_d = np.full(12, 2.0)
        score = idscore.score_series(
            case_b, case_d, ctrl_b, ctrl_d, pair_id=9, dim=1,
            n_frames=500)
        self.assertEqual(len(score["x_grid"]), 100)
        self.assertEqual(float(score["x_grid"][0]), 1.0)
        self.assertEqual(float(score["x_grid"][-1]), 12.0)
        self.assertTrue(np.all(np.isfinite(score["y_case_grid"])))
        self.assertTrue(np.all(np.isfinite(score["y_ctrl_grid"])))

    def test_deterministic_output_bytes(self):
        n = 60
        t = np.arange(n, dtype=np.float64)
        case_b = 1.0 + 0.01 * t
        case_d = np.full(n, 2.0)
        ctrl_b = np.full(n, 1.0)
        ctrl_d = np.full(n, 2.0)
        score = idscore.score_series(
            case_b, case_d, ctrl_b, ctrl_d, case="c", control="k",
            pair_id=1, dim=1, n_frames=n)
        dir_a = os.path.join(OUT, "det_a")
        dir_b = os.path.join(OUT, "det_b")
        paths_a = idscore.write_id_outputs(dir_a, [score], [])
        paths_b = idscore.write_id_outputs(dir_b, [score], [])
        for key in paths_a:
            with open(paths_a[key], "rb") as handle:
                bytes_a = handle.read()
            with open(paths_b[key], "rb") as handle:
                bytes_b = handle.read()
            self.assertEqual(bytes_a, bytes_b, key)
        rows = io.read_table(paths_a["id_features"], "id_features")
        self.assertEqual(len(rows), 1)
        self.assertEqual(rows[0]["pair_id"], 1)
        self.assertIn("id_score", rows[0])