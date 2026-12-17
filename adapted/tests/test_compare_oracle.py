"""Oracle-comparison parser tests + conditional integration check (M1 Task 5).

Plain stdlib unittest.  The integration test runs only when the mode-B
outputs have been generated (``adapted/out/hotspot/sample``).
"""

import os
import unittest

import numpy as np

from adapted.common.grids import read_dx
from adapted.pilot.compare_oracle import (
    compare,
    coords_to_voxel_indices,
    parse_info_txt,
    parse_patch_pdb,
    parse_spot_probe,
    parse_stp_markers,
)
from adapted.pyhotspot.read_pmap import find_maxpmap

ORACLE = os.path.join("tmp", "cosmd_out", "multi")
SAMPLE = os.path.join("cosmdanalyzer", "sample_input", "multi")
OURS = os.path.join("adapted", "out", "hotspot", "sample")


class TestOracleParsers(unittest.TestCase):
    def test_spot_probe(self):
        sp = parse_spot_probe(os.path.join(ORACLE, "spot_probe.toml"))
        self.assertEqual(len(sp), 13)
        self.assertEqual(sp[1], {"A00", "A01"})
        self.assertEqual(sp[4], {"A00"})
        self.assertEqual(sp[13], {"A01"})

    def test_stp_markers_and_duplicates(self):
        markers = parse_stp_markers(
            os.path.join(ORACLE, "A00", "A00_out.pdb"))
        self.assertEqual(len(markers), 13)
        n_markers, coords = markers[1]
        self.assertEqual(n_markers, 26)
        # The original merge does not deduplicate overlapping members.
        self.assertEqual(np.unique(coords, axis=0).shape[0], 19)

    def test_patch_pdb(self):
        patch = parse_patch_pdb(
            os.path.join(ORACLE, "A00", "spots", "spot1.pdb"))
        self.assertIn((116, "CYS"), patch)
        self.assertIn((117, "VAL"), patch)

    def test_info_txt(self):
        info = parse_info_txt(os.path.join(ORACLE, "A00", "A00_info.txt"))
        self.assertEqual(len(info), 13)
        self.assertAlmostEqual(info[1]["gfe"], -3.010, places=3)

    def test_coords_to_voxel_indices(self):
        grid = read_dx(find_maxpmap(os.path.join(SAMPLE, "A00", "output")))
        markers = parse_stp_markers(
            os.path.join(ORACLE, "A00", "A00_out.pdb"))
        _, coords = markers[1]
        idx = coords_to_voxel_indices(coords, grid)
        self.assertEqual(idx.shape, (26, 3))
        self.assertEqual(np.unique(idx, axis=0).shape[0], 19)


@unittest.skipUnless(
    os.path.exists(os.path.join(OURS, "hotspot_voxels.npz")),
    "mode-B outputs not generated yet",
)
class TestComparisonIntegration(unittest.TestCase):
    def test_all_13_spots_match_with_identical_voxel_sets(self):
        result = compare(OURS, ORACLE, SAMPLE)
        summary = result["summary"]
        self.assertEqual(summary["n_oracle_spots"], 13)
        self.assertEqual(summary["n_our_spots"], 13)
        self.assertEqual(summary["n_matched"], 13)
        self.assertEqual(summary["probe_membership_exact"], 13)
        for rec in result["records"]:
            self.assertAlmostEqual(rec["voxel_jaccard"], 1.0, places=9)


if __name__ == "__main__":
    unittest.main()
