"""Contract tests for adapted.common (M1 Task 1).

Plain stdlib unittest (pytest is not installed and installing is
forbidden).  Run with:

    python -m unittest discover -s adapted/tests -p 'test_*.py' -v

References: Koseki et al. 2025 (JCIM 65:5567,
doi:10.1021/acs.jcim.4c02111) and the DAIS paper (CSBJ 21:2950,
doi:10.1016/j.csbj.2023.05.009).  Clean-room; no AGPL text copied.
"""

import os
import unittest

import numpy as np

from adapted.common import grids, io, weights

OUT = os.path.join("adapted", "out", "test_io")
os.makedirs(OUT, exist_ok=True)


class TestTableContracts(unittest.TestCase):
    def _roundtrip(self, name, row):
        path = os.path.join(OUT, f"{name}.csv")
        io.write_table(path, name, [row])
        back = io.read_table(path, name)
        self.assertEqual(len(back), 1)
        return back[0]

    def test_hotspots_roundtrip(self):
        row = {"spot_id": 1, "n_voxels": 42, "probe_types": "A00;A01",
               "patch_n_residues": 7, "centroid_x": 1.5,
               "centroid_y": -2.25, "centroid_z": 3.0}
        back = self._roundtrip("hotspots", row)
        self.assertEqual(back["spot_id"], 1)
        self.assertEqual(back["n_voxels"], 42)
        self.assertEqual(back["probe_types"], "A00;A01")
        self.assertAlmostEqual(back["centroid_y"], -2.25)

    def test_hotspot_residues_roundtrip(self):
        back = self._roundtrip(
            "hotspot_residues",
            {"spot_id": 2, "resid": 117, "resname": "VAL"},
        )
        self.assertEqual(back, {"spot_id": 2, "resid": 117,
                                "resname": "VAL"})

    def test_spot_probe_roundtrip(self):
        back = self._roundtrip(
            "spot_probe", {"spot_id": 3, "probe_types": "A00;A01"})
        self.assertEqual(back["probe_types"], "A00;A01")

    def test_dais_features_roundtrip(self):
        back = self._roundtrip(
            "dais_features",
            {"system": "lig1", "frame_t": 5, "feature_id": 2, "dim": 1,
             "birth": 1.5, "death": 3.25, "n_atoms": 12},
        )
        self.assertEqual(back["n_atoms"], 12)
        self.assertAlmostEqual(back["death"], 3.25)

    def test_id_features_roundtrip_bool(self):
        back = self._roundtrip(
            "id_features",
            {"case": "lig1", "control": "water", "pair_id": 1, "dim": 2,
             "id_score": -6.5, "y_case_1": 1.0, "y_ctrl_1": 0.98,
             "admitted": True},
        )
        self.assertIs(back["admitted"], True)

    def test_id_residues_roundtrip(self):
        back = self._roundtrip(
            "id_residues", {"case": "lig1", "pair_id": 1, "resid": 42})
        self.assertEqual(back["resid"], 42)

    def test_ff_scores_roundtrip(self):
        back = self._roundtrip(
            "ff_scores",
            {"spot_id": 1, "count": 10, "ave_score": 7.5,
             "cor_score": 12.0},
        )
        self.assertEqual(back["count"], 10)
        self.assertNotIn("run", back)

    def test_ff_scores_with_run_roundtrip(self):
        path = os.path.join(OUT, "ff_scores_run.csv")
        io.write_table(path, "ff_scores", [
            {"spot_id": 1, "count": 3, "ave_score": 5.0,
             "cor_score": 2.0, "run": "t0"},
        ])
        back = io.read_table(path, "ff_scores")
        self.assertEqual(back[0]["run"], "t0")

    def test_malformed_rows_rejected(self):
        with self.assertRaises(ValueError):
            io.validate_row("hotspots", {"spot_id": 1})
        with self.assertRaises(ValueError):
            io.validate_row(
                "hotspots",
                {"spot_id": "x", "n_voxels": 1, "probe_types": "A00",
                 "patch_n_residues": 1, "centroid_x": 0, "centroid_y": 0,
                 "centroid_z": 0})
        with self.assertRaises(ValueError):
            io.validate_row(
                "hotspots",
                {"spot_id": 1, "n_voxels": 1, "probe_types": "A00",
                 "patch_n_residues": 1, "centroid_x": float("nan"),
                 "centroid_y": 0, "centroid_z": 0})
        with self.assertRaises(ValueError):
            io.validate_row("hotspot_residues",
                            {"spot_id": 1, "resid": 2, "resname": "VAL",
                             "extra": 1})

    def test_read_rejects_bad_header_and_extra_columns(self):
        bad_header = os.path.join(OUT, "bad_header.csv")
        with open(bad_header, "w") as handle:
            handle.write("spot_id,resid\n1,2\n")
        with self.assertRaises(ValueError):
            io.read_table(bad_header, "hotspot_residues")
        bad_row = os.path.join(OUT, "bad_row.csv")
        with open(bad_row, "w") as handle:
            handle.write("spot_id,resid,resname\n1,2,VAL,extra\n")
        with self.assertRaises(ValueError):
            io.read_table(bad_row, "hotspot_residues")


class TestVoxelAndTomlIO(unittest.TestCase):
    def test_voxel_npz_roundtrip(self):
        path = os.path.join(OUT, "hotspot_voxels.npz")
        vox = {1: np.array([[0, 1, 2], [3, 4, 5]], dtype=np.int32),
               2: np.zeros((0, 3), dtype=np.int32)}
        io.write_hotspot_voxels(path, vox)
        back = io.read_hotspot_voxels(path)
        self.assertEqual(sorted(back), [1, 2])
        np.testing.assert_array_equal(back[1], vox[1])
        self.assertEqual(back[2].shape, (0, 3))

    def test_spot_probe_toml(self):
        path = os.path.join(OUT, "spot_probe.toml")
        io.write_spot_probe_toml(path, {1: {"A00", "A01"}, 2: {"A01"}})
        with open(path) as handle:
            lines = [ln.strip() for ln in handle if ln.strip()]
        self.assertEqual(lines, ["Patch 0 = A00, A01", "Patch 1 = A01"])


class TestWeights(unittest.TestCase):
    def test_plain_weights_ok(self):
        path = os.path.join(OUT, "weights_ok.xvg")
        with open(path, "w") as handle:
            handle.write("# comment\n@ metadata\n0.25\n0.25\n0.25\n0.25\n")
        w = weights.load_weights(path, 4)
        self.assertEqual(w.shape, (4,))
        self.assertAlmostEqual(float(w.sum()), 1.0, places=12)

    def test_uniform_when_none(self):
        w = weights.load_weights(None, 8)
        np.testing.assert_allclose(w, np.full(8, 0.125))

    def test_frame_count_mismatch_rejected(self):
        path = os.path.join(OUT, "weights_badn.xvg")
        with open(path, "w") as handle:
            handle.write("0.5\n0.5\n")
        with self.assertRaises(ValueError):
            weights.load_weights(path, 3)

    def test_unnormalized_rejected(self):
        path = os.path.join(OUT, "weights_badsum.xvg")
        with open(path, "w") as handle:
            handle.write("1.0\n1.0\n")
        with self.assertRaises(ValueError):
            weights.load_weights(path, 2)

    def test_subset_weights_renormalized(self):
        w = np.array([0.1, 0.2, 0.3, 0.4])
        sub = weights.subset_weights(w, [0, 3])
        self.assertAlmostEqual(float(sub.sum()), 1.0, places=12)
        np.testing.assert_allclose(sub, [0.2, 0.8])


class TestGridIO(unittest.TestCase):
    def test_dx_roundtrip_and_binning(self):
        path = os.path.join(OUT, "grid_roundtrip.dx")
        values = np.arange(24, dtype=np.float64).reshape(2, 3, 4)
        origin = np.array([0.5, 0.5, 0.5])
        grids.write_dx(path, values, origin=origin, spacing=1.0)
        g = grids.read_dx(path)
        self.assertEqual(g.shape, (2, 3, 4))
        np.testing.assert_allclose(g.values, values, rtol=0, atol=1e-5)
        np.testing.assert_allclose(g.origin, origin, atol=1e-6)
        # gridData edges are cell BOUNDARIES (n+1 per axis); the first n
        # entries are the lower corners used as voxel positions:
        # origin - delta/2 + i*delta
        self.assertEqual(len(g.edges[0]), 3)
        np.testing.assert_allclose(g.edges[0][:2], [0.0, 1.0], atol=1e-6)
        pos = g.voxel_positions(np.array([[0, 0, 0], [1, 2, 3]]))
        np.testing.assert_allclose(pos, [[0.0, 0.0, 0.0],
                                         [1.0, 2.0, 3.0]], atol=1e-6)

    def test_bin_positions_fractional(self):
        pos = np.array([[0.0, 0.0, 0.0], [9.9, 9.9, 9.9],
                        [5.0, 5.0, 5.0], [-1.0, 20.0, 3.0]])
        idx = grids.bin_positions_to_voxel(pos, np.array([10.0] * 3),
                                           np.array([10, 10, 10]))
        np.testing.assert_array_equal(idx[0], [0, 0, 0])
        np.testing.assert_array_equal(idx[1], [9, 9, 9])
        np.testing.assert_array_equal(idx[2], [5, 5, 5])
        np.testing.assert_array_equal(idx[3], [0, 9, 3])  # clipped


if __name__ == "__main__":
    unittest.main()
