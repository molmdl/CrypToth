"""Fixture tests for pyffscore (M3 Tasks 1-2).

Plain stdlib ``unittest`` only (pytest is not installed and installing is
forbidden).  Run pattern-restricted because other module executors add
their own test files concurrently:

    python -m unittest discover -s adapted/tests -p 'test_pyff*.py' -v

All expected numbers are hand-computed from the fixture tables documented
in SUMMARY-M3 (no values are derived from the implementation under test).

References: Koseki et al. 2025 (J. Chem. Inf. Model. 65:5567,
doi:10.1021/acs.jcim.4c02111) and the DAIS paper (Comput. Struct.
Biotechnol. J. 21:2950, doi:10.1016/j.csbj.2023.05.009).  Clean-room
implementation; no AGPL source text copied.
"""

import csv
import json
import math
import os
import statistics
import subprocess
import sys
import unittest

REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
if REPO_ROOT not in sys.path:
    sys.path.insert(0, REPO_ROOT)

from adapted.common import constants, io  # noqa: E402
from adapted.pyffscore import (  # noqa: E402
    ID_RETENTION_MIN,
    LOCAL_CONSTANT_FALLBACK,
    MULTIRUN_RULE_LABEL,
    MULTIRUN_RULE_NOTE,
    MULTIRUN_SD_DROP,
)
from adapted.pyffscore import join, multirun, scores  # noqa: E402

OUT = os.path.join(REPO_ROOT, "adapted", "out", "pyff", "tests")
TASK1_DIR = os.path.join(OUT, "task1_inputs")
MULTIRUN_DIR = os.path.join(OUT, "multirun_inputs")
CLI_SCORE_DIR = os.path.join(OUT, "cli_score")
CLI_MULTI_DIR = os.path.join(OUT, "cli_multirun")
for _d in (TASK1_DIR, MULTIRUN_DIR, CLI_SCORE_DIR, CLI_MULTI_DIR):
    os.makedirs(_d, exist_ok=True)


# ---------------------------------------------------------------------------
# Task-1 fixture: 4 ID feature rows, 3 hotspots (one with no counted residues)
# ---------------------------------------------------------------------------

def id_feature_rows():
    return [
        # retained: |+6.0| >= 5
        {"case": "lig1", "control": "water", "pair_id": 1, "dim": 1,
         "id_score": 6.0, "y_case_1": 1.0, "y_ctrl_1": 0.99,
         "admitted": True},
        # retained: |-8.0| >= 5
        {"case": "lig1", "control": "water", "pair_id": 2, "dim": 1,
         "id_score": -8.0, "y_case_1": 1.0, "y_ctrl_1": 0.98,
         "admitted": True},
        # dropped: |+4.9| < 5
        {"case": "lig1", "control": "water", "pair_id": 3, "dim": 2,
         "id_score": 4.9, "y_case_1": 1.0, "y_ctrl_1": 0.97,
         "admitted": True},
        # retained exactly on the boundary: |-5.0| >= 5
        {"case": "lig1", "control": "water", "pair_id": 4, "dim": 2,
         "id_score": -5.0, "y_case_1": 1.0, "y_ctrl_1": 0.96,
         "admitted": False},
    ]


def id_residue_rows():
    rows = []
    for pair_id, resids in ((1, (10, 11, 12)),
                            (2, (11, 13)),
                            (3, (12, 20)),
                            (4, (20, 21))):
        for resid in resids:
            rows.append({"case": "lig1", "pair_id": pair_id,
                         "resid": resid})
    return rows


def hotspot_residue_rows():
    rows = []
    for spot_id, items in (
        (1, ((10, "ALA"), (11, "GLY"), (12, "SER"), (13, "VAL"))),
        (2, ((20, "THR"), (21, "LEU"))),
        (3, ((30, "MET"), (31, "PHE"))),
    ):
        for resid, resname in items:
            rows.append({"spot_id": spot_id, "resid": resid,
                         "resname": resname})
    return rows


def write_task1_inputs(directory=TASK1_DIR):
    paths = {
        "id_features": os.path.join(directory, "id_features.csv"),
        "id_residues": os.path.join(directory, "id_residues.csv"),
        "hotspot_residues": os.path.join(directory,
                                          "hotspot_residues.csv"),
    }
    io.write_table(paths["id_features"], "id_features", id_feature_rows())
    io.write_table(paths["id_residues"], "id_residues", id_residue_rows())
    io.write_table(paths["hotspot_residues"], "hotspot_residues",
                   hotspot_residue_rows())
    return paths


# ---------------------------------------------------------------------------
# Task-2 fixture: 5 runs; run r5 is a planted Tot.Count outlier
# ---------------------------------------------------------------------------

def _ff_row(spot_id, count, ave_score, cor_score, run):
    return {"spot_id": spot_id, "count": count, "ave_score": ave_score,
            "cor_score": cor_score, "run": run}


def multirun_rows_by_run():
    return {
        "r1": [_ff_row(1, 5, 6.75, 8.4375, "r1"),
               _ff_row(2, 2, 5.0, 5.0, "r1"),
               _ff_row(3, 0, 0.0, 0.0, "r1")],
        "r2": [_ff_row(1, 5, 7.0, 9.0, "r2"),
               _ff_row(2, 2, 6.0, 6.0, "r2"),
               _ff_row(3, 0, 0.0, 0.0, "r2")],
        "r3": [_ff_row(1, 5, 5.5, 7.0, "r3"),
               _ff_row(2, 2, 4.0, 4.0, "r3"),
               _ff_row(3, 0, 0.0, 0.0, "r3")],
        "r4": [_ff_row(1, 5, 6.5, 8.0, "r4"),
               _ff_row(2, 2, 5.5, 5.5, "r4"),
               _ff_row(3, 0, 0.0, 0.0, "r4")],
        "r5": [_ff_row(1, 20, 1.0, 2.0, "r5"),
               _ff_row(2, 10, 1.0, 1.0, "r5"),
               _ff_row(3, 0, 0.0, 0.0, "r5")],
    }


def write_multirun_inputs(directory=MULTIRUN_DIR):
    paths = []
    for run, rows in multirun_rows_by_run().items():
        path = os.path.join(directory, f"ff_scores_{run}.csv")
        io.write_table(path, "ff_scores", rows)
        paths.append(path)
    combined = os.path.join(directory, "ff_scores_all_runs.csv")
    all_rows = [row for rows in multirun_rows_by_run().values()
                for row in rows]
    io.write_table(combined, "ff_scores", all_rows)
    return paths, combined


def _by_spot(frame, value_col):
    return {int(row.spot_id): getattr(row, value_col)
            for row in frame.itertuples(index=False)}


class TestConstants(unittest.TestCase):
    def test_shared_constants_present(self):
        self.assertEqual(constants.ID_RETENTION_MIN, 5.0)
        self.assertEqual(constants.MULTIRUN_SD_DROP, 1.0)
        self.assertEqual(ID_RETENTION_MIN, 5.0)
        self.assertEqual(MULTIRUN_SD_DROP, 1.0)
        self.assertFalse(LOCAL_CONSTANT_FALLBACK)


class TestTask1JoinAndScores(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.paths = write_task1_inputs()

    def test_retention_boundary(self):
        features = join.read_id_features(self.paths["id_features"])
        with self.assertLogs("adapted.pyffscore.join", level="INFO") as logs:
            retained = join.retain_id_features(features)
        self.assertEqual(sorted(retained["pair_id"].tolist()), [1, 2, 4])
        self.assertIn("kept 3 of 4", "\n".join(logs.output))
        self.assertIn("1 dropped", "\n".join(logs.output))
        # boundary |ID| == 5.0 retained; 4.9 dropped
        self.assertNotIn(3, retained["pair_id"].tolist())
        self.assertIn(4, retained["pair_id"].tolist())

    def test_residue_means_and_double_count(self):
        stats, retained, expanded = join.build_residue_table(
            self.paths["id_features"], self.paths["id_residues"])
        self.assertEqual(len(retained), 3)
        # pair1 -> 10,11,12; pair2 -> 11,13; pair4 -> 20,21
        self.assertEqual(len(expanded), 7)
        by_resid = {int(r.resid): r for r in stats.itertuples(index=False)}
        # residue 11 is in TWO retained feature rows (|ID| 6 and 8)
        self.assertEqual(int(by_resid[11].n_retained_features), 2)
        self.assertAlmostEqual(float(by_resid[11].mean_abs_id), 7.0)
        # residue 12 only sees pair1: pair3 (|ID| 4.9) was dropped
        self.assertEqual(int(by_resid[12].n_retained_features), 1)
        self.assertAlmostEqual(float(by_resid[12].mean_abs_id), 6.0)
        self.assertAlmostEqual(float(by_resid[13].mean_abs_id), 8.0)
        self.assertAlmostEqual(float(by_resid[20].mean_abs_id), 5.0)
        self.assertAlmostEqual(float(by_resid[21].mean_abs_id), 5.0)

    def test_ff_scores_hand_computed(self):
        stats, _, _ = join.build_residue_table(
            self.paths["id_features"], self.paths["id_residues"])
        hotspots = scores.read_hotspot_residues(
            self.paths["hotspot_residues"])
        with self.assertLogs("adapted.pyffscore.scores", level="INFO") as logs:
            table = scores.compute_ff_scores(stats, hotspots, run="t0")
        values = _by_spot(table, "count")
        aves = _by_spot(table, "ave_score")
        cors = _by_spot(table, "cor_score")

        # spot1: residues 10,11,12,13 -> multiplicities 1,2,1,1 => Count 5
        # per-residue means 6,7,6,8 -> Ave = 27/4 = 6.75
        # Cor = 5 * 6.75 / 4 = 8.4375
        self.assertEqual(values[1], 5)
        self.assertAlmostEqual(aves[1], 6.75)
        self.assertAlmostEqual(cors[1], 8.4375)
        # spot2: residues 20,21 -> multiplicities 1,1 => Count 2
        # means 5,5 -> Ave 5.0; Cor = 2*5/2 = 5.0
        self.assertEqual(values[2], 2)
        self.assertAlmostEqual(aves[2], 5.0)
        self.assertAlmostEqual(cors[2], 5.0)
        # spot3: residues 30,31 in no retained row -> zeros (never NaN)
        self.assertEqual(values[3], 0)
        self.assertEqual(aves[3], 0.0)
        self.assertEqual(cors[3], 0.0)
        self.assertTrue(all(math.isfinite(v) for v in cors.values()))
        self.assertTrue(all(r == "t0" for r in table["run"]))
        joined_logs = "\n".join(logs.output)
        self.assertIn("ZERO counted residues", joined_logs)
        self.assertIn("FF spot 3", joined_logs)

    def test_ff_scores_writer_roundtrip(self):
        stats, _, _ = join.build_residue_table(
            self.paths["id_features"], self.paths["id_residues"])
        hotspots = scores.read_hotspot_residues(
            self.paths["hotspot_residues"])
        table = scores.compute_ff_scores(stats, hotspots, run="t0")
        path = os.path.join(OUT, "task1_ff_scores.csv")
        scores.write_ff_scores(path, table)
        back = io.read_table(path, "ff_scores")
        self.assertEqual(len(back), 3)
        self.assertTrue(all(row["run"] == "t0" for row in back))
        self.assertEqual(back[0], {"spot_id": 1, "count": 5,
                                   "ave_score": 6.75, "cor_score": 8.4375,
                                   "run": "t0"})

    def test_schema_rejects_unknown_columns(self):
        bad_features = os.path.join(OUT, "bad_id_features_extra.csv")
        with open(bad_features, "w") as handle:
            handle.write("case,control,pair_id,dim,id_score,y_case_1,"
                         "y_ctrl_1,admitted,extra\n"
                         "lig1,water,1,1,6.0,1.0,0.99,true,oops\n")
        with self.assertRaises(ValueError):
            join.read_id_features(bad_features)

        bad_hotspots = os.path.join(OUT, "bad_hotspot_residues_extra.csv")
        with open(bad_hotspots, "w") as handle:
            handle.write("spot_id,resid,resname,extra\n1,10,ALA,oops\n")
        with self.assertRaises(ValueError):
            scores.read_hotspot_residues(bad_hotspots)


class TestMultirun(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.paths, cls.combined = write_multirun_inputs()

    def test_outlier_excluded_and_averages_hand_computed(self):
        averaged, stats, meta = multirun.average_ff_scores(self.paths)
        # Tot.Count = 7,7,7,7,30 -> mean 11.6; sample SD = sqrt(103.97)
        self.assertEqual(meta["n_runs"], 5)
        self.assertAlmostEqual(meta["mean_of_means_tot_count"], 11.6)
        self.assertAlmostEqual(meta["sd_tot_count"],
                               statistics.stdev([7, 7, 7, 7, 30]))
        self.assertEqual(meta["dropped_runs"], ["r5"])
        self.assertEqual(meta["retained_runs"],
                         ["r1", "r2", "r3", "r4"])
        by_spot = _by_spot(averaged, MULTIRUN_RULE_LABEL)
        # retained Cor.Score means:
        # spot1: (8.4375 + 9 + 7 + 8)/4 = 8.109375
        # spot2: (5 + 6 + 4 + 5.5)/4   = 5.125
        self.assertAlmostEqual(by_spot[1], 8.109375)
        self.assertAlmostEqual(by_spot[2], 5.125)
        self.assertEqual(by_spot[3], 0.0)
        retained_flags = {r.run: r.retained
                          for r in stats.itertuples(index=False)}
        self.assertFalse(retained_flags["r5"])

    def test_grouping_by_run_within_one_file(self):
        averaged, _, meta = multirun.average_ff_scores([self.combined])
        self.assertEqual(meta["n_runs"], 5)
        self.assertEqual(meta["dropped_runs"], ["r5"])
        by_spot = _by_spot(averaged, MULTIRUN_RULE_LABEL)
        self.assertAlmostEqual(by_spot[1], 8.109375)

    def test_single_run_passthrough_without_run_column(self):
        path = os.path.join(MULTIRUN_DIR, "ff_scores_single_no_run.csv")
        io.write_table(path, "ff_scores", [
            {"spot_id": 1, "count": 5, "ave_score": 6.75,
             "cor_score": 8.4375},
            {"spot_id": 2, "count": 2, "ave_score": 5.0,
             "cor_score": 5.0},
        ])
        averaged, stats, meta = multirun.average_ff_scores([path])
        self.assertEqual(meta["n_runs"], 1)
        self.assertEqual(meta["dropped_runs"], [])
        self.assertEqual(meta["sd_tot_count"], 0.0)
        by_spot = _by_spot(averaged, MULTIRUN_RULE_LABEL)
        self.assertEqual(by_spot[1], 8.4375)
        self.assertEqual(by_spot[2], 5.0)
        self.assertEqual(stats["run"].tolist(), ["run1"])

    def test_strict_threshold_no_drop_when_all_equal(self):
        rows = []
        for run in ("a", "b", "c"):
            rows.append(_ff_row(1, 4, 2.0, 3.0, run))
        path = os.path.join(MULTIRUN_DIR, "ff_scores_equal.csv")
        io.write_table(path, "ff_scores", rows)
        averaged, _, meta = multirun.average_ff_scores([path])
        self.assertEqual(meta["dropped_runs"], [])
        self.assertEqual(meta["sd_tot_count"], 0.0)
        by_spot = _by_spot(averaged, MULTIRUN_RULE_LABEL)
        self.assertEqual(by_spot[1], 3.0)


class TestCLI(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.task1_paths = write_task1_inputs()
        cls.multirun_paths, _ = write_multirun_inputs()

    def _run_cli(self, args):
        proc = subprocess.run(
            [sys.executable, "-m", "adapted.pyffscore.run"] + args,
            cwd=REPO_ROOT, capture_output=True, text=True)
        self.assertEqual(proc.returncode, 0,
                         msg=f"stdout:\n{proc.stdout}\nstderr:\n{proc.stderr}")
        return proc

    def test_scoring_cli_end_to_end(self):
        self._run_cli([
            "--id-features-csv", self.task1_paths["id_features"],
            "--id-residues-csv", self.task1_paths["id_residues"],
            "--hotspot-residues-csv", self.task1_paths["hotspot_residues"],
            "--run", "t0", "--out", CLI_SCORE_DIR, "--quiet",
        ])
        ff_path = os.path.join(CLI_SCORE_DIR, "ff_scores.csv")
        self.assertTrue(os.path.isfile(ff_path))
        rows = io.read_table(ff_path, "ff_scores")
        self.assertEqual([r["spot_id"] for r in rows], [1, 2, 3])
        self.assertEqual(rows[0]["count"], 5)
        self.assertAlmostEqual(rows[0]["cor_score"], 8.4375)
        self.assertTrue(all(r["run"] == "t0" for r in rows))

        params_path = os.path.join(CLI_SCORE_DIR, "params_pyffscore.json")
        self.assertTrue(os.path.isfile(params_path))
        with open(params_path) as handle:
            params = json.load(handle)
        self.assertEqual(params["constants"]["ID_RETENTION_MIN"], 5.0)
        self.assertEqual(params["constants"]["MULTIRUN_SD_DROP"], 1.0)
        self.assertEqual(params["retention"]["n_retained_feature_rows"], 3)
        self.assertEqual(params["ff_rule"]["multirun_rule_label"],
                         "ff_score_notebook_rule")
        self.assertIn("documented-approximation",
                      params["ff_rule"]["multirun_rule_note"])
        self.assertTrue(os.path.isfile(
            os.path.join(CLI_SCORE_DIR, "pyffscore.log")))

    def test_multirun_cli_end_to_end(self):
        self._run_cli([
            "--ff-scores-csvs"] + self.multirun_paths + [
            "--out", CLI_MULTI_DIR, "--quiet",
        ])
        averaged_path = os.path.join(CLI_MULTI_DIR,
                                     "ff_scores_averaged.csv")
        self.assertTrue(os.path.isfile(averaged_path))
        with open(averaged_path, newline="") as handle:
            reader = csv.DictReader(handle)
            self.assertEqual(reader.fieldnames,
                             ["spot_id", "ff_score_notebook_rule"])
            rows = list(reader)
        by_spot = {int(r["spot_id"]): float(r["ff_score_notebook_rule"])
                   for r in rows}
        self.assertAlmostEqual(by_spot[1], 8.109375)
        self.assertAlmostEqual(by_spot[2], 5.125)
        self.assertEqual(by_spot[3], 0.0)

        stats_path = os.path.join(CLI_MULTI_DIR, "multirun_run_stats.csv")
        self.assertTrue(os.path.isfile(stats_path))
        with open(stats_path, newline="") as handle:
            stats_rows = list(csv.DictReader(handle))
        self.assertEqual(len(stats_rows), 5)
        dropped = [r["run"] for r in stats_rows if r["retained"] == "false"]
        self.assertEqual(dropped, ["r5"])

        with open(os.path.join(CLI_MULTI_DIR,
                               "params_pyffscore.json")) as handle:
            params = json.load(handle)
        self.assertEqual(params["multirun"]["dropped_runs"], ["r5"])
        self.assertEqual(params["ff_rule"]["multirun_rule_note"],
                         MULTIRUN_RULE_NOTE)
        self.assertIn("Estimate-Average-Scores.R missing upstream",
                      params["ff_rule"]["multirun_rule_note"])


if __name__ == "__main__":
    unittest.main()