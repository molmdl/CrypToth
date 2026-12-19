"""Stage-2 apo-control / weighted-primary unit tests (stdlib unittest).

Covers the T1/T2/T3 pure-function contracts: data-derived disjoint apo
offsets, apo construct smoke extraction on the real read-only data,
retention/quantile/calibration helpers, the stage-2 admitted filter, the
reuse-vs-build decision, picks manifests, and FF ranking tie semantics.

References: Koseki et al. 2025 (J. Chem. Inf. Model. 65:5567,
doi:10.1021/acs.jcim.4c02111) and the DAIS paper (Comput. Struct.
Biotechnol. J. 21:2950, doi:10.1016/j.csbj.2023.05.009).  Clean-room
tests; not derived from AGPL sources.  Deviations: weighted primary vs
the unweighted published method (D-15 section 1), LOWESS smoothing
(D-3), 3.5 A radii (D-4), GUDHI backend (D-7).
"""

import csv
import json
import os
import unittest

import numpy as np

from adapted.common import io
from adapted.common.constants import ID_RETENTION_MIN, N_ARM_FRAMES
from adapted.control import arms as arms_mod
from adapted.control import pairs as pairs_mod
from adapted.pilot import run_real

TEST_ROOT = os.path.join("adapted", "out", "tests", "control")


def _test_dir(name):
    path = os.path.join(TEST_ROOT, f"{name}_{os.getpid()}")
    os.makedirs(path, exist_ok=True)
    return path


class TestApoArmLayout(unittest.TestCase):
    def test_labels_verbatim(self):
        self.assertEqual(arms_mod.REAL_COMPARISON,
                         "real_weighted_primary")
        self.assertEqual(arms_mod.UNIFORM_COMPARISON,
                         "uniform_mirror_sidecar")
        self.assertEqual(arms_mod.APO_NULL_COMPARISON,
                         "apo_vs_apo_machinery_null")
        self.assertEqual(
            run_real.RUN_LABELS[
                ("real_weighted", "admitted", "merged")],
            "real_weighted_admitted")
        self.assertEqual(
            run_real.RUN_LABELS[
                ("real_weighted", "unfiltered", "premerge")],
            "real_weighted_unfiltered_premerge")
        self.assertEqual(
            run_real.RUN_LABELS[
                ("uniform_mirror_sidecar", "admitted", "merged")],
            "real_uniform_admitted")

    def test_offsets_documented_values(self):
        offsets, sets = arms_mod.apo_arm_index_sets(80008)
        self.assertEqual(offsets, {
            "apo_ctrl": 0, "apo_null_a": 40, "apo_null_b": 80})
        offsets, _ = arms_mod.apo_arm_index_sets(30008)
        self.assertEqual(offsets["apo_null_a"], 15)
        self.assertEqual(offsets["apo_null_b"], 30)
        offsets, _ = arms_mod.apo_arm_index_sets(50008)
        self.assertEqual(offsets["apo_null_a"], 25)
        self.assertEqual(offsets["apo_null_b"], 50)

    def test_synthetic_sets_pairwise_disjoint(self):
        for n_frames, count in ((12345, N_ARM_FRAMES), (12345, 50),
                                (30008, N_ARM_FRAMES),
                                (50008, N_ARM_FRAMES)):
            offsets, sets = arms_mod.apo_arm_index_sets(n_frames, count)
            self.assertEqual(offsets["apo_ctrl"], 0)
            self.assertEqual(offsets["apo_null_a"],
                             n_frames // (4 * count))
            self.assertEqual(offsets["apo_null_b"],
                             n_frames // (2 * count))
            for name, values in sets.items():
                self.assertEqual(len(values), count)
                self.assertTrue(np.all(values >= 0))
                self.assertTrue(np.all(values < n_frames))
                self.assertTrue(np.all(np.diff(values) > 0), name)
            names = list(arms_mod.APO_SYSTEMS)
            for i, left in enumerate(names):
                for right in names[i + 1:]:
                    self.assertEqual(
                        np.intersect1d(sets[left], sets[right]).size, 0,
                        (n_frames, count, left, right))

    def test_collision_raises(self):
        # n_frames=1000, count=500 -> quarter offset 0 collides with
        # apo_ctrl; the layout must fail loudly rather than silently
        # reuse frames.
        with self.assertRaises(ValueError):
            arms_mod.apo_arm_index_sets(1000, 500)

    def test_real_apo_construct_smoke(self):
        out = os.path.join(_test_dir("apo_smoke"), "apo_smoke8.npz")
        indices = arms_mod.ca_frames.even_frame_indices(80008, 8, 0)
        result = arms_mod.ca_frames.extract_ca_frames(
            top=arms_mod.APO_TOP, trj=arms_mod.APO_TRJ, out_path=out,
            system="apo_smoke8", frame_indices=indices)
        self.assertEqual(result["coords"].shape, (8, 121, 3))
        self.assertTrue(np.array_equal(
            result["resids"], np.arange(1, 122, dtype=np.int64)))
        lig = arms_mod.ca_frames.extract_ca_frames(
            top=os.path.join("tmp", "LFS-hrex", "lig1", "v1.pdb"),
            trj=os.path.join("tmp", "LFS-hrex", "lig1", "v1.xtc"),
            out_path=os.path.join(_test_dir("lig1_smoke"),
                                  "lig1_smoke2.npz"),
            system="lig1_smoke2", frame_indices=[0, 1])
        self.assertEqual(list(result["resnames"]),
                         list(lig["resnames"]))
        self.assertEqual(result["n_frames_total"], 80008)


class TestRetentionAndQuantiles(unittest.TestCase):
    def test_retention_counts_and_calibration(self):
        rows = [
            {"id_score": -6.0, "admitted": True},
            {"id_score": -2.0, "admitted": True},
            {"id_score": 3.0, "admitted": False},
            {"id_score": 7.0, "admitted": True},
        ]
        retention = pairs_mod.retention_from_rows(rows)
        self.assertEqual(retention["n_scored"], 4)
        self.assertEqual(retention["n_admitted"], 3)
        self.assertEqual(retention["n_retained_unfiltered"], 2)
        self.assertEqual(retention["n_retained_admitted"], 2)
        self.assertEqual(retention["calibration_flag"],
                         pairs_mod.CALIBRATION_OK)
        self.assertFalse(retention["calibration_needed_D8"])

        empty = pairs_mod.retention_from_rows([
            {"id_score": 1.0, "admitted": True},
            {"id_score": 9.0, "admitted": False},
        ])
        self.assertEqual(empty["n_retained_admitted"], 0)
        self.assertEqual(empty["n_retained_unfiltered"], 1)
        self.assertTrue(empty["calibration_needed_D8"])
        self.assertEqual(empty["calibration_flag"],
                         pairs_mod.CALIBRATION_NEEDED)
        self.assertEqual(pairs_mod.calibration_flag(0),
                         "calibration_needed_D8")
        self.assertEqual(pairs_mod.calibration_flag(1), "ok")

    def test_quantile_csv_rows(self):
        rows = [
            {"id_score": -6.0, "admitted": True},
            {"id_score": -2.0, "admitted": True},
            {"id_score": 3.0, "admitted": False},
            {"id_score": 7.0, "admitted": True},
        ]
        all_row = pairs_mod.quantile_csv_row(
            "lig1", "real_weighted_primary", "some/pair", "all", rows)
        self.assertEqual(all_row["n"], 4)
        self.assertEqual(all_row["q0"], 2.0)
        self.assertEqual(all_row["q100"], 7.0)
        self.assertEqual(all_row["n_admitted"], 3)
        self.assertEqual(all_row["n_retained_admitted"], 2)
        self.assertEqual(all_row["calibration_flag"], "ok")
        admitted_row = pairs_mod.quantile_csv_row(
            "lig1", "real_weighted_primary", "some/pair", "admitted",
            rows)
        self.assertEqual(admitted_row["n"], 3)
        self.assertEqual(admitted_row["q0"], 2.0)
        self.assertEqual(admitted_row["q100"], 7.0)
        self.assertEqual(admitted_row["subset"], "admitted")

        empty_admitted = pairs_mod.quantile_csv_row(
            "lig2", "real_weighted_primary", "some/pair", "admitted",
            [{"id_score": 1.0, "admitted": False}])
        self.assertEqual(empty_admitted["n"], 0)
        self.assertIsNone(empty_admitted["q0"])
        self.assertEqual(empty_admitted["calibration_flag"],
                         "calibration_needed_D8")

    def test_admitted_filter_real(self):
        tmp = _test_dir("admitted_filter")
        features = os.path.join(tmp, "id_features.csv")
        residues = os.path.join(tmp, "id_residues.csv")
        io.write_table(features, "id_features", [
            {"case": "lig1_w0a", "control": "apo_ctrl", "pair_id": 1,
             "dim": 1, "id_score": 6.0, "y_case_1": 1.0,
             "y_ctrl_1": 1.0, "admitted": True},
            {"case": "lig1_w0a", "control": "apo_ctrl", "pair_id": 2,
             "dim": 1, "id_score": 7.0, "y_case_1": 1.0,
             "y_ctrl_1": 1.2, "admitted": False},
        ])
        io.write_table(residues, "id_residues", [
            {"case": "lig1_w0a", "pair_id": 1, "resid": 10},
            {"case": "lig1_w0a", "pair_id": 2, "resid": 20},
        ])
        outdir = os.path.join(tmp, "dais_admitted")
        report = pairs_mod.filter_admitted_real(
            features, residues, outdir,
            "real_weighted_primary admitted pre-filter (D-15)")
        kept = io.read_table(
            os.path.join(outdir, "id_features.csv"), "id_features")
        kept_residues = io.read_table(
            os.path.join(outdir, "id_residues.csv"), "id_residues")
        self.assertEqual([row["pair_id"] for row in kept], [1])
        self.assertEqual([row["pair_id"] for row in kept_residues], [1])
        self.assertEqual(report["n_id_features_after"], 1)
        self.assertEqual(report["n_id_residues_after"], 1)
        self.assertIn("real_weighted_primary", report["label"])


class TestCaseArmDecisions(unittest.TestCase):
    def test_stage1_reuse_decision(self):
        self.assertTrue(
            arms_mod.stage1_weighted_arm_available("lig1"))
        self.assertTrue(
            arms_mod.stage1_weighted_arm_available("lig8"))
        self.assertFalse(
            arms_mod.stage1_weighted_arm_available("lig3"))
        self.assertEqual(arms_mod.case_root_for("lig1"),
                         arms_mod.WEIGHTING_ROOT)
        self.assertEqual(arms_mod.case_root_for("lig8"),
                         arms_mod.WEIGHTING_ROOT)
        self.assertEqual(arms_mod.case_root_for("lig3"),
                         arms_mod.REAL_ROOT)

    def test_reuse_decision_path_table(self):
        tmp = _test_dir("reuse_table")
        for lig in ("lig1", "lig3"):
            self.assertFalse(
                arms_mod.stage1_weighted_arm_available(lig, tmp))
            base = os.path.join(tmp, f"{lig}_w0a")
            os.makedirs(os.path.join(base, "dais_frames"),
                        exist_ok=True)
            with open(os.path.join(base, "dais_series.npz"), "wb") as h:
                h.write(b"series")
            with open(os.path.join(
                    base, "dais_frames", f"{lig}_w0a.npz"), "wb") as h:
                h.write(b"frames")
            # Presence of frames + series is the plan's reuse contract;
            # params are only needed by the driver skip rule.
            self.assertTrue(
                arms_mod.stage1_weighted_arm_available(lig, tmp))

    def test_picks_manifest_fields(self):
        from adapted.weighting import subsample

        weights = np.linspace(1.0, 2.0, 1000, dtype=np.float64)
        weights = weights / weights.sum()
        picks = subsample.pick_weighted_frames(weights, 100, phase=0.0)
        manifest = arms_mod.build_picks_manifest(
            "ligX", weights, len(weights), picks)
        for key in ("picks_w0a", "ess_full", "ess_picked_w0a",
                    "n_frames", "weight_sum"):
            self.assertIn(key, manifest)
        self.assertEqual(len(manifest["picks_w0a"]), 100)
        self.assertEqual(manifest["n_frames"], 1000)
        self.assertGreater(manifest["ess_full"], 0.0)
        self.assertGreater(manifest["ess_picked_w0a"], 0.0)
        self.assertNotIn("picks_w0b", manifest)


class TestFfRanking(unittest.TestCase):
    def test_rank_min_ties_and_metadata(self):
        tmp = _test_dir("rank")
        hotspots = os.path.join(tmp, "hotspots.csv")
        io.write_table(hotspots, "hotspots", [
            {"spot_id": 1, "n_voxels": 10, "probe_types": "lig1",
             "patch_n_residues": 5, "centroid_x": 0.0,
             "centroid_y": 0.0, "centroid_z": 0.0},
            {"spot_id": 2, "n_voxels": 20, "probe_types": "lig2",
             "patch_n_residues": 6, "centroid_x": 1.0,
             "centroid_y": 1.0, "centroid_z": 1.0},
            {"spot_id": 3, "n_voxels": 30, "probe_types": "lig3",
             "patch_n_residues": 7, "centroid_x": 2.0,
             "centroid_y": 2.0, "centroid_z": 2.0},
        ])
        rows = [
            {"lig": "lig1", "filter": "admitted", "spot_id": 1,
             "count": 2, "ave_score": 1.0, "cor_score": 5.0},
            {"lig": "lig1", "filter": "admitted", "spot_id": 2,
             "count": 2, "ave_score": 1.0, "cor_score": 5.0},
            {"lig": "lig1", "filter": "admitted", "spot_id": 3,
             "count": 0, "ave_score": 0.0, "cor_score": 0.0},
        ]
        out = os.path.join(tmp, "ff_ranked.csv")
        ranked = pairs_mod.rank_ff_rows(rows, hotspots, out)
        by_spot = {row["spot_id"]: row for row in ranked}
        self.assertEqual(by_spot[1]["rank"], 1)
        self.assertEqual(by_spot[2]["rank"], 1)
        self.assertEqual(by_spot[3]["rank"], 3)
        self.assertEqual(by_spot[2]["n_voxels"], 20)
        self.assertEqual(by_spot[2]["probe_types"], "lig2")
        with open(out, newline="") as handle:
            written = list(csv.DictReader(handle))
        self.assertEqual(len(written), 3)


if __name__ == "__main__":
    unittest.main()