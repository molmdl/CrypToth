"""Tests for M2 Task 1 C-alpha frame extraction (stdlib unittest only).

Run: PYTHONPATH=tmp/gudhi_pkg python -m unittest discover -s adapted/tests \
         -p 'test_ca_frames.py' -v
"""

import hashlib
import os
import unittest

import numpy as np

from adapted.pydais import ca_frames

TOP = os.path.join("tmp", "LFS-hrex", "lig1", "v1.pdb")
TRJ = os.path.join("tmp", "LFS-hrex", "lig1", "v1.xtc")
OUT = os.path.join("adapted", "out", "dais", "tests", "ca_frames")
os.makedirs(OUT, exist_ok=True)


def sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


@unittest.skipUnless(os.path.exists(TOP) and os.path.exists(TRJ),
                     "LFS-HREX lig1 data not available")
class TestCaFrames(unittest.TestCase):
    def test_even_indices_deterministic_data_derived(self):
        a = ca_frames.even_frame_indices(30008, 500, 0)
        b = ca_frames.even_frame_indices(30008, 500, 0)
        np.testing.assert_array_equal(a, b)
        self.assertEqual(a.shape, (500,))
        self.assertEqual(int(a[0]), 0)
        self.assertEqual(a[:3].tolist(), [0, 60, 120])
        self.assertTrue(np.all(np.diff(a) > 0))
        self.assertLess(int(a[-1]), 30008)

        # lig8 has 50,008 frames: indices must be data-derived, never the
        # nominal 30,008 count.
        long_idx = ca_frames.even_frame_indices(50008, 500, 0)
        self.assertEqual(long_idx.shape, (500,))
        self.assertNotEqual(int(long_idx[1]), int(a[1]))
        self.assertLess(int(long_idx[-1]), 50008)

    def test_disjoint_phase_offset_subsets(self):
        a, b = ca_frames.disjoint_frame_indices(30008, 500)
        self.assertEqual(a.shape, (500,))
        self.assertEqual(b.shape, (500,))
        self.assertEqual(b[:3].tolist(), [30, 90, 150])
        self.assertEqual(np.intersect1d(a, b).size, 0)
        with self.assertRaises(ValueError):
            ca_frames.even_frame_indices(100, 101)
        # A full-stride phase offset aliases onto the neighbouring lattice
        # points for the non-divisible lig1 count; the disjointness guard
        # must reject it (the half-step default above is collision-free).
        with self.assertRaises(ValueError):
            ca_frames.disjoint_frame_indices(
                30008, 500, offset_a=0, offset_b=60)

    def test_extract_50_frame_slice_and_resids(self):
        path = os.path.join(OUT, "slice50.npz")
        result = ca_frames.extract_ca_frames(
            TOP, TRJ, path, system="test50",
            frame_indices=np.arange(50, dtype=np.int64))
        self.assertEqual(result["coords"].shape, (50, 121, 3))
        self.assertEqual(result["coords"].dtype, np.float32)
        self.assertEqual(result["resids"].shape, (121,))
        self.assertEqual(int(result["resids"][0]), 1)
        self.assertEqual(int(result["resids"][-1]), 121)
        self.assertEqual(result["n_frames_total"], 30008)
        np.testing.assert_array_equal(result["frame_indices"],
                                      np.arange(50))

        loaded = ca_frames.load_ca_frames(path)
        self.assertEqual(loaded["system"], "test50")
        self.assertEqual(loaded["n_frames_total"], 30008)
        np.testing.assert_array_equal(loaded["coords"], result["coords"])
        np.testing.assert_array_equal(loaded["resids"], result["resids"])

        # Coordinates are used as-is from the rotated-fit topology.
        import MDAnalysis as mda
        universe = mda.Universe(TOP, TRJ)
        ca = universe.select_atoms(ca_frames.CA_SELECTION)
        universe.trajectory[0]
        np.testing.assert_allclose(loaded["coords"][0], ca.positions,
                                   rtol=0, atol=0)
        np.testing.assert_array_equal(loaded["resids"], ca.resids)

        # Byte-identical NPZ on an identical rerun (numpy's ZIP timestamps
        # are fixed at 1980, so this is a true determinism check).
        first_hash = sha256(path)
        ca_frames.extract_ca_frames(
            TOP, TRJ, path, system="test50",
            frame_indices=np.arange(50, dtype=np.int64))
        self.assertEqual(sha256(path), first_hash)

    def test_resid_validation_raises(self):
        np.testing.assert_array_equal(
            ca_frames.validate_ca_resids([1, 2, 3]), [1, 2, 3])
        with self.assertRaises(ValueError):
            ca_frames.validate_ca_resids([1, None, 3])
        with self.assertRaises(ValueError):
            ca_frames.validate_ca_resids([1, 0, 3])