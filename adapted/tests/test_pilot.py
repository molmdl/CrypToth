"""Unit tests for M4 pilot orchestration helpers (stdlib unittest only).

Covers the D-8 threshold-selection rule, the admitted pre-filter, |ID|
quantiles and the admitted-vs-unfiltered FF delta.  No trajectory/GUDHI
work and no deletion: test artifacts are written under
``adapted/out/pilot/tests/``.
"""

import os
import unittest

import numpy as np
import pandas as pd

from adapted.common import io
from adapted.pilot import run_pilot

TEST_OUT = os.path.join("adapted", "out", "pilot", "tests")


class ThresholdChoiceTests(unittest.TestCase):
    def _rows(self, counts, start=1.0e-5, ratio=1.5):
        rows = []
        threshold = start
        for count in counts:
            rows.append({
                "threshold": threshold,
                "n_voxels_above": 100,
                "n_admissible": 90,
                "raw_counts_by_probe": {"lig1": count},
                "n_raw_clusters": count,
                "n_post_merge_clusters": count,
            })
            threshold *= ratio
        return rows

    def test_author_band_midpoint(self):
        rows = self._rows([5, 22, 24, 25, 21, 8])
        choice = run_pilot.choose_threshold(rows)
        self.assertTrue(choice["band_found"])
        self.assertEqual(choice["n_raw_clusters_at_choice"], 22)
        self.assertEqual(choice["plateau"]["n_raw_clusters"],
                         [22, 24, 25, 21])
        expected = np.sqrt(rows[1]["threshold"] * rows[4]["threshold"])
        self.assertAlmostEqual(choice["threshold"], expected)
        self.assertEqual(choice["plateau"]["n_points"], 4)

    def test_no_band_uses_max_count_plateau(self):
        rows = self._rows([1, 2, 10, 10, 10, 8, 6])
        choice = run_pilot.choose_threshold(rows)
        self.assertFalse(choice["band_found"])
        self.assertEqual(choice["max_raw_clusters"], 10)
        self.assertEqual(choice["n_raw_clusters_at_choice"], 10)
        expected = np.sqrt(rows[2]["threshold"] * rows[4]["threshold"])
        self.assertAlmostEqual(choice["threshold"], expected)
        self.assertEqual(choice["bracket_low"]["n_raw_clusters"], 2)
        self.assertEqual(choice["bracket_high"]["n_raw_clusters"], 8)
        self.assertIn("POST-CHECKPOINT",
                      choice["threshold_set_mechanism"])

    def test_lig1_real_choice_file_if_present(self):
        path = os.path.join("adapted", "out", "pilot", "lig1",
                            "threshold_choice.json")
        if not os.path.exists(path):
            self.skipTest("Task-1 choice not generated yet")
        import json

        with open(path) as handle:
            choice = json.load(handle)
        self.assertFalse(choice["band_found"])
        self.assertEqual(choice["n_raw_clusters_at_choice"], 10)
        self.assertEqual(
            choice["n_post_merge_clusters_at_choice"], 10)
        self.assertAlmostEqual(choice["threshold"], 5.08016685165201e-05)


class AdmittedFilterTests(unittest.TestCase):
    def test_filter_matches_admitted_pair_ids(self):
        os.makedirs(TEST_OUT, exist_ok=True)
        features_path = os.path.join(TEST_OUT, "id_features_in.csv")
        residues_path = os.path.join(TEST_OUT, "id_residues_in.csv")
        outdir = os.path.join(TEST_OUT, "admitted")
        features = [
            {"case": "c", "control": "d", "pair_id": 1, "dim": 1,
             "id_score": 6.0, "y_case_1": 1.0, "y_ctrl_1": 1.01,
             "admitted": True},
            {"case": "c", "control": "d", "pair_id": 2, "dim": 1,
             "id_score": -9.0, "y_case_1": 1.0, "y_ctrl_1": 1.2,
             "admitted": False},
        ]
        residues = [
            {"case": "c", "pair_id": 1, "resid": 10},
            {"case": "c", "pair_id": 1, "resid": 11},
            {"case": "c", "pair_id": 2, "resid": 12},
        ]
        io.write_table(features_path, "id_features", features)
        io.write_table(residues_path, "id_residues", residues)
        report = run_pilot.filter_admitted(
            features_path, residues_path, outdir)
        self.assertEqual(report["n_id_features_after"], 1)
        self.assertEqual(report["n_id_residues_after"], 2)
        kept = io.read_table(
            os.path.join(outdir, "id_features.csv"), "id_features")
        self.assertEqual([row["pair_id"] for row in kept], [1])
        kept_residues = io.read_table(
            os.path.join(outdir, "id_residues.csv"), "id_residues")
        self.assertEqual(sorted(row["resid"] for row in kept_residues),
                         [10, 11])


class QuantileAndDeltaTests(unittest.TestCase):
    def test_abs_id_quantiles_subsets(self):
        rows = [
            {"id_score": -2.0, "admitted": True},
            {"id_score": 4.0, "admitted": True},
            {"id_score": -10.0, "admitted": False},
        ]
        admitted = run_pilot.abs_id_quantiles(rows, admitted_only=True)
        unfiltered = run_pilot.abs_id_quantiles(rows, admitted_only=False)
        self.assertEqual(admitted["n"], 2)
        self.assertEqual(unfiltered["n"], 3)
        self.assertAlmostEqual(admitted["values"]["0.5"], 3.0)
        self.assertAlmostEqual(unfiltered["values"]["1.0"], 10.0)

    def test_ff_delta_primary_minus_sidecar(self):
        primary = pd.DataFrame([
            {"spot_id": 1, "count": 1, "ave_score": 2.0,
             "cor_score": 0.5, "run": "machinery_null"},
            {"spot_id": 2, "count": 0, "ave_score": 0.0,
             "cor_score": 0.0, "run": "machinery_null"},
        ])
        sidecar = pd.DataFrame([
            {"spot_id": 1, "count": 3, "ave_score": 4.0,
             "cor_score": 1.5, "run": "machinery_null"},
            {"spot_id": 2, "count": 0, "ave_score": 0.0,
             "cor_score": 0.0, "run": "machinery_null"},
        ])
        delta = run_pilot.ff_delta_table(primary, sidecar)
        self.assertEqual(delta.loc[0, "delta_count"], -2)
        self.assertAlmostEqual(delta.loc[0, "delta_ave_score"], -2.0)
        self.assertAlmostEqual(delta.loc[0, "delta_cor_score"], -1.0)
        self.assertEqual(delta.loc[1, "delta_count"], 0)


if __name__ == "__main__":
    unittest.main()