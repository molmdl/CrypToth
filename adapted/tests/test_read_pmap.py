"""Mode-B reader tests on the real shipped 2AM9 sample (M1 Task 2).

Plain stdlib unittest.  Run with:
    python -m unittest discover -s adapted/tests -p 'test_*.py' -v
"""

import os
import unittest
from pathlib import Path

from adapted.pyhotspot.read_pmap import (
    count_model_records,
    find_frame_pdbs,
    find_maxpmap,
    load_probe_sample,
)

SAMPLE = Path("cosmdanalyzer/sample_input/multi")
OUT = Path("adapted/out/test_read_pmap")
OUT.mkdir(parents=True, exist_ok=True)


class TestModeBReaders(unittest.TestCase):
    def test_maxpmap_only_not_gfe(self):
        for probe in ("A00", "A01"):
            dx = find_maxpmap(SAMPLE / probe / "output")
            self.assertTrue(dx.name.startswith("maxPMAP_"))
            self.assertIn("_nVH.dx", dx.name)
            self.assertNotIn("GFE", dx.name)
            self.assertNotIn("InvGFE", dx.name)

    def test_negative_gfe_only_dir_rejected(self):
        # A directory with only GFE/PMAP variants must NOT yield a grid.
        fake = OUT / "gfe_only"
        fake.mkdir(parents=True, exist_ok=True)
        (fake / "GFE_PMAP_fake_nVH.dx").write_text("dummy\n")
        (fake / "PMAP_fake_nVH.dx").write_text("dummy\n")
        with self.assertRaises(ValueError):
            find_maxpmap(fake)

    def test_frame_pdbs_and_model_counts(self):
        for probe in ("A00", "A01"):
            pdbs = find_frame_pdbs(SAMPLE / probe / "output")
            self.assertEqual([Path(p).parent.name for p in pdbs],
                             ["system0", "system1"])
            for pdb in pdbs:
                self.assertEqual(count_model_records(pdb), 21)

    def test_load_a00(self):
        s = load_probe_sample(SAMPLE / "A00" / "output", name="A00")
        self.assertEqual(s.grid.shape, (80, 80, 80))
        self.assertEqual(s.n_frames, 42)  # 21 models x 2 systems
        self.assertEqual(s.probe_resname, "A00")
        self.assertEqual(s.n_probe_heavy_atoms, 195)  # 65 copies x 3 heavy
        self.assertEqual(s.protein_positions.shape, (42, 2051, 3))
        self.assertEqual(s.probe_positions.shape, (42, 195, 3))
        self.assertEqual(s.reference_positions.shape, (2051, 3))

    def test_load_a01(self):
        s = load_probe_sample(SAMPLE / "A01" / "output", name="A01")
        self.assertEqual(s.grid.shape, (80, 80, 80))
        self.assertEqual(s.n_frames, 42)
        self.assertEqual(s.probe_resname, "A01")
        self.assertEqual(s.n_probe_heavy_atoms, 390)  # 65 copies x 6 heavy
        self.assertEqual(s.probe_positions.shape, (42, 390, 3))


if __name__ == "__main__":
    unittest.main()
