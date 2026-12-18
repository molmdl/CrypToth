"""Stdlib unittest coverage for the M5 weighting extension.

Run: ``python -m unittest discover -s adapted/tests -p 'test_weighting*.py' -v``
No GUDHI/MDAnalysis imports are exercised here (pure numpy/pandas).
"""

import unittest
from types import SimpleNamespace

import numpy as np
import pandas as pd

from adapted.pyffscore.join import per_residue_stats
from adapted.pyffscore.scores import compute_ff_scores
from adapted.weighting.subsample import (
    SUBSAMPLE_MODE,
    complement_phase_picks,
    ess,
    pick_weighted_frames,
    resolve_mode,
)
from adapted.weighting.weighted_ff import (
    RUN_LABEL,
    ffScoresWeighted,
    normalize_hit_weights,
)


class SubsampleTests(unittest.TestCase):
    def test_mode_default_and_validation(self):
        self.assertEqual(SUBSAMPLE_MODE, "uniform")
        self.assertEqual(resolve_mode(), "uniform")
        self.assertEqual(resolve_mode("weighted"), "weighted")
        with self.assertRaises(ValueError):
            resolve_mode("bogus")

    def test_uniform_weights_evenly_spaced(self):
        # (a) 1/1000 weights, 100 picks -> stratum-centre picks, stride 10.
        weights = np.full(1000, 1.0 / 1000.0)
        picks = pick_weighted_frames(weights, 100)
        expected = np.arange(100, dtype=np.int64) * 10 + 4
        np.testing.assert_array_equal(picks, expected)
        self.assertTrue(np.all(np.diff(picks) == 10))
        # Ideal equal-cumulative-weight centroids, tolerance <= 1 index.
        ideal = (np.arange(100) + 0.5) * (1000.0 / 100.0) - 1.0
        self.assertLessEqual(float(np.abs(picks - ideal).max()), 1.0)
        linspace_picks = np.linspace(picks[0], picks[-1], 100)
        self.assertLessEqual(float(np.abs(picks - linspace_picks).max()),
                             1.0)

    def test_peaked_weights_concentrate_without_duplicates(self):
        # (b) strong peak + baseline: dense near the peak, unique picks,
        # and low-weight frames are still represented.
        x = np.arange(1000)
        weights = 0.01 + np.exp(-0.5 * ((x - 500) / 10.0) ** 2)
        picks = pick_weighted_frames(weights, 100)
        self.assertEqual(len(picks), 100)
        self.assertEqual(len(np.unique(picks)), 100)
        self.assertTrue(np.all(picks[:-1] < picks[1:]))
        near_peak = int(np.sum((picks >= 480) & (picks <= 520)))
        outside = int(np.sum((picks < 400) | (picks > 600)))
        self.assertGreater(near_peak, 4)     # uniform would give ~4
        self.assertGreater(outside, 0)       # low-weight frames retained

    def test_determinism(self):
        # (c) identical inputs -> identical picks.
        rng = np.random.default_rng(7)
        weights = rng.dirichlet(np.full(257, 0.2))
        first = pick_weighted_frames(weights, 64)
        second = pick_weighted_frames(weights, 64)
        np.testing.assert_array_equal(first, second)
        self.assertEqual(len(np.unique(first)), 64)

    def test_tie_breaking_prefers_lowest_index(self):
        # (d) target exactly between two cumulative values -> lowest i.
        picks = pick_weighted_frames(np.ones(3), 1)
        np.testing.assert_array_equal(picks, np.array([0]))
        picks = pick_weighted_frames(np.ones(4), 2)
        np.testing.assert_array_equal(picks, np.array([0, 2]))

    def test_complement_phase_disjoint_and_sorted(self):
        rng = np.random.default_rng(3)
        weights = rng.dirichlet(np.full(500, 0.1))
        a = pick_weighted_frames(weights, 50)
        b = complement_phase_picks(weights, 50, exclude=a)
        self.assertEqual(len(b), 50)
        self.assertEqual(len(np.unique(b)), 50)
        self.assertEqual(np.intersect1d(a, b).size, 0)
        self.assertTrue(np.all(b[:-1] < b[1:]))
        np.testing.assert_array_equal(
            b, complement_phase_picks(weights, 50, exclude=a))

    def test_invalid_inputs(self):
        with self.assertRaises(ValueError):
            pick_weighted_frames(np.ones(10), 0)
        with self.assertRaises(ValueError):
            pick_weighted_frames(np.ones(10), 11)
        with self.assertRaises(ValueError):
            pick_weighted_frames(np.zeros(10), 3)
        with self.assertRaises(ValueError):
            pick_weighted_frames(np.array([1.0, -1.0, 2.0]), 2)

    def test_ess(self):
        self.assertAlmostEqual(ess(np.full(1000, 1.0 / 1000.0)), 1000.0,
                               places=9)
        one_hot = np.zeros(1000)
        one_hot[0] = 1.0
        self.assertAlmostEqual(ess(one_hot), 1.0, places=12)
        self.assertAlmostEqual(ess(np.array([1.0, 2.0, 3.0])),
                               36.0 / 14.0, places=12)
        self.assertEqual(ess(np.zeros(5)), 0.0)


class WeightedFFTests(unittest.TestCase):
    def setUp(self):
        # Unequal hit multiplicities: residue 10 x2, 11 x1, 12 x3.
        self.hits = pd.DataFrame([
            {"case": "c", "pair_id": 1, "resid": 10, "abs_id": 6.0},
            {"case": "c", "pair_id": 2, "resid": 10, "abs_id": 8.0},
            {"case": "c", "pair_id": 3, "resid": 11, "abs_id": 10.0},
            {"case": "c", "pair_id": 4, "resid": 12, "abs_id": 4.0},
            {"case": "c", "pair_id": 5, "resid": 12, "abs_id": 6.0},
            {"case": "c", "pair_id": 6, "resid": 12, "abs_id": 8.0},
        ])
        self.stats = per_residue_stats(self.hits)
        self.hotspot_residues = pd.DataFrame([
            {"spot_id": 1, "resid": 10, "resname": "ALA"},
            {"spot_id": 1, "resid": 11, "resname": "GLY"},
            {"spot_id": 1, "resid": 12, "resname": "SER"},
            {"spot_id": 2, "resid": 11, "resname": "GLY"},
        ])

    def test_uniform_weights_bit_identical_to_pyffscore(self):
        hits = self.hits.assign(hit_weight=1.0)
        weighted = ffScoresWeighted(
            self.hotspot_residues, self.stats, hits,
            run=RUN_LABEL)
        reference = compute_ff_scores(
            self.stats, self.hotspot_residues, run=RUN_LABEL)
        self.assertEqual(RUN_LABEL, "machinery_null_weighted")
        for column in ("spot_id", "count", "ave_score", "cor_score"):
            np.testing.assert_array_equal(
                weighted[column].to_numpy(),
                reference[column].to_numpy())
        np.testing.assert_array_equal(
            weighted["ff_score_weighted"].to_numpy(),
            reference["cor_score"].to_numpy())
        self.assertTrue((weighted["run"] == RUN_LABEL).all())

    def test_uniform_invariance_with_scaled_equal_weights(self):
        # Any common scale (including raw 1/N WHAM weights) maps to 1.0.
        hits = self.hits.assign(hit_weight=1.0 / 30008.0)
        weighted = ffScoresWeighted(
            self.hotspot_residues, self.stats, hits, run=None)
        reference = compute_ff_scores(
            self.stats, self.hotspot_residues, run=None)
        np.testing.assert_array_equal(
            weighted["cor_score"].to_numpy(),
            reference["cor_score"].to_numpy())

    def test_nonuniform_hand_computed(self):
        weights = np.array([1.0, 3.0, 2.0, 1.0, 1.0, 2.0])
        hits = self.hits.assign(hit_weight=weights)
        out = ffScoresWeighted(
            self.hotspot_residues, self.stats, hits, run="x")
        # normalized weights = [0.6,1.8,1.2,0.6,0.6,1.2]
        # r10: W=2.4, m=2, mean_w=1.2, mean|ID|=7
        # r11: W=1.2, m=1, mean_w=1.2, mean|ID|=10
        # r12: W=2.4, m=3, mean_w=0.8, mean|ID|=6
        expected_count_1 = 6.0
        expected_ave_1 = (1.2 * 7.0 + 1.2 * 10.0 + 0.8 * 6.0) / 3.2
        expected_cor_1 = expected_count_1 * expected_ave_1 / 3.0
        row1 = out.loc[out["spot_id"] == 1].iloc[0]
        self.assertAlmostEqual(row1["count"], expected_count_1, places=12)
        self.assertAlmostEqual(row1["ave_score"], expected_ave_1, places=12)
        self.assertAlmostEqual(row1["cor_score"], expected_cor_1, places=12)
        self.assertAlmostEqual(row1["ff_score_weighted"], expected_cor_1,
                               places=12)
        row2 = out.loc[out["spot_id"] == 2].iloc[0]
        self.assertAlmostEqual(row2["count"], 1.2, places=12)
        self.assertAlmostEqual(row2["ave_score"], 10.0, places=12)
        self.assertAlmostEqual(row2["cor_score"], 12.0, places=12)

    def test_no_hits_gives_zero_not_nan(self):
        empty = pd.DataFrame({
            "resid": pd.Series(dtype="int64"),
            "abs_id": pd.Series(dtype="float64"),
            "hit_weight": pd.Series(dtype="float64"),
        })
        out = ffScoresWeighted(
            self.hotspot_residues, self.stats.iloc[0:0], empty, run=None)
        self.assertTrue((out["count"] == 0.0).all())
        self.assertTrue((out["ff_score_weighted"] == 0.0).all())
        self.assertFalse(out[["count", "ave_score", "cor_score",
                              "ff_score_weighted"]].isna().any().any())

    def test_normalize_hit_weights(self):
        np.testing.assert_array_equal(
            normalize_hit_weights(np.array([2.0, 2.0, 2.0])),
            np.ones(3))
        scaled = normalize_hit_weights(np.array([1.0, 3.0]))
        self.assertAlmostEqual(float(scaled.mean()), 1.0, places=12)
        with self.assertRaises(ValueError):
            normalize_hit_weights(np.array([0.0, 0.0]))


class HitWeightTests(unittest.TestCase):
    def test_case_arm_frame_weights_and_control_fallback(self):
        from adapted.weighting.run import compute_hit_weights

        resids = np.array([10, 11, 12, 13], dtype=np.int64)
        weights = np.array([0.1, 0.2, 0.3, 0.4], dtype=np.float64)
        picks_a = np.array([0, 1])
        picks_b = np.array([2, 3])
        case_series = {
            "frame_t": [1, 2], "feature_id": [1, 1],
        }
        control_series = {
            "frame_t": [1], "feature_id": [1],
        }
        pair = SimpleNamespace(
            pair_id=1, case_series=case_series,
            control_series=control_series)
        case_atoms = {(1, 1): (0, 1), (2, 1): (1, 2)}
        control_atoms = {(1, 1): (3,)}
        rows = [
            {"pair_id": 1, "resid": 10},
            {"pair_id": 1, "resid": 11},
            {"pair_id": 1, "resid": 12},
            {"pair_id": 1, "resid": 13},
        ]
        hit_weights, info = compute_hit_weights(
            [pair], rows, case_atoms, control_atoms, resids,
            picks_a, picks_b, weights)
        self.assertAlmostEqual(hit_weights[(1, 10)], 0.1, places=12)
        self.assertAlmostEqual(hit_weights[(1, 11)], 0.15, places=12)
        self.assertAlmostEqual(hit_weights[(1, 12)], 0.2, places=12)
        # resid 13 only in the control anchor -> control-arm weight 0.3
        self.assertAlmostEqual(hit_weights[(1, 13)], 0.3, places=12)
        self.assertEqual(info["n_case_arm"], 3)
        self.assertEqual(info["n_control_arm_fallback"], 1)
        self.assertEqual(info["n_mean_weight_fallback"], 0)


if __name__ == "__main__":
    unittest.main()
