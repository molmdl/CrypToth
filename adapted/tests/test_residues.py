"""Tests for M2 Task 5 residue attribution (stdlib unittest only).

Run: PYTHONPATH=tmp/gudhi_pkg python -m unittest discover -s adapted/tests \
         -p 'test_residues.py' -v
"""

import os
import unittest

import numpy as np

from adapted.common import io
from adapted.pydais import residues
from adapted.pydais.pair import Pair

OUT = os.path.join("adapted", "out", "dais", "tests", "residues")
os.makedirs(OUT, exist_ok=True)


def entry(anchor_id, dim, atoms, birth, death):
    return {
        "anchor_feature_id": anchor_id,
        "dim": dim,
        "anchor_atoms": tuple(atoms),
        "frame_t": list(range(1, len(birth) + 1)),
        "feature_id": [1] * len(birth),
        "birth": list(map(float, birth)),
        "death": list(map(float, death)),
    }


def make_pair(case_atoms=(0, 2, 4), control_atoms=(2, 3, 5),
              matched=True):
    return Pair(
        case="lig1_t0a", control="lig1_t0b", pair_id=7, dim=1,
        case_anchor_id=7,
        control_anchor_id=3 if matched else None,
        case_series=entry(7, 1, case_atoms, [1.0], [2.0]),
        control_series=(entry(3, 1, control_atoms, [1.0], [2.0])
                        if matched else None),
    )


class TestResidueAttribution(unittest.TestCase):
    def setUp(self):
        self.resids = np.arange(101, 107, dtype=np.int64)

    def test_union_case_intersection_mappings(self):
        pair = make_pair()
        self.assertEqual(
            residues.residues_for_pair(pair, self.resids, mode="union"),
            [101, 103, 104, 105, 106])
        self.assertEqual(
            residues.residues_for_pair(pair, self.resids, mode="case"),
            [101, 103, 105])
        self.assertEqual(
            residues.residues_for_pair(
                pair, self.resids, mode="intersection"),
            [103])

    def test_no_auto_expansion_and_unmatched_case_only(self):
        pair = make_pair(case_atoms=(0, 2), control_atoms=(2, 3, 5))
        # Only the participating indices are mapped; residue 102 (index 1)
        # is not pulled in by proximity or sequence expansion.
        self.assertEqual(
            residues.residues_for_pair(pair, self.resids, mode="union"),
            [101, 103, 104, 106])
        novel = make_pair(case_atoms=(1, 4), matched=False)
        self.assertEqual(
            residues.residues_for_pair(novel, self.resids, mode="union"),
            [102, 105])

    def test_out_of_range_raises(self):
        pair = make_pair(case_atoms=(0, 9), matched=False)
        with self.assertRaises(ValueError):
            residues.residues_for_pair(pair, self.resids)

    def test_write_id_residues_roundtrip(self):
        path = os.path.join(OUT, "id_residues.csv")
        pairs = [make_pair(), make_pair(case_atoms=(1,), matched=False)]
        residues.write_id_residues(path, pairs, self.resids,
                                   mode="union")
        rows = io.read_table(path, "id_residues")
        self.assertTrue(all(row["case"] == "lig1_t0a" for row in rows))
        self.assertTrue(all(row["pair_id"] == 7 for row in rows))
        self.assertIn(101, [row["resid"] for row in rows])
        self.assertEqual(len(rows), len({(r["pair_id"], r["resid"])
                                         for r in rows}))