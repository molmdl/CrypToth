"""Tests for M2 Task 3 feature tracking (stdlib unittest only).

Run: PYTHONPATH=tmp/gudhi_pkg python -m unittest discover -s adapted/tests \
         -p 'test_track.py' -v
"""

import os
import unittest

import numpy as np

from adapted.pydais import track
from adapted.pydais.ph_gudhi import Feature

OUT = os.path.join("adapted", "out", "dais", "tests", "track")
os.makedirs(OUT, exist_ok=True)


def F(t, fid, dim, b, d, atoms):
    return Feature(frame_t=t, feature_id=fid, dim=dim, birth=b,
                   death=d, atoms=tuple(atoms))


class TestTracking(unittest.TestCase):
    def test_moving_match_and_vanishing_feature_stops(self):
        frames = [
            [F(1, 1, 1, 1.0, 2.0, (0, 1, 2, 3)),
             F(1, 2, 1, 1.0, 2.0, (10, 11, 12, 13)),
             F(1, 3, 2, 0.5, 1.5, (20, 21, 22, 23))],
            [F(2, 1, 1, 1.1, 2.1, (0, 1, 2, 3, 4)),
             F(2, 2, 1, 1.1, 2.1, (10, 11, 12, 14)),
             F(2, 3, 2, 0.5, 1.4, (20, 21, 22, 23))],
            [F(3, 1, 1, 1.2, 2.2, (0, 1, 2, 3, 5)),
             F(3, 2, 1, 1.0, 2.0, (10, 11, 12, 13)),
             F(3, 3, 2, 0.5, 1.3, (20, 21, 22, 23))],
            [],
        ]
        series = track.track_system(frames)
        self.assertEqual(series[1]["frame_t"], [1, 2, 3])
        self.assertEqual(series[1]["feature_id"], [1, 1, 1])
        # B's frame-2 overlap is exactly 0.75 -> rejected; no revival at
        # frame 3 even though that frame has an exact match.
        self.assertEqual(series[2]["frame_t"], [1])
        self.assertEqual(series[3]["frame_t"], [1, 2, 3])
        # Empty frame 4 terminates everything; no invented continuation.
        self.assertTrue(all(entry["frame_t"][-1] <= 3
                            for entry in series.values()))

    def test_overlap_boundary_strict(self):
        anchors = [F(1, 1, 1, 1.0, 2.0, (0, 1, 2, 3))]
        reject = track.track_system([
            anchors,
            [F(2, 1, 1, 1.0, 2.0, (0, 1, 2, 4))],  # 3/4 = 0.75
        ])
        self.assertEqual(reject[1]["frame_t"], [1])
        accept = track.track_system([
            anchors,
            [F(2, 1, 1, 1.0, 2.0, (0, 1, 2, 3, 4))],  # 4/5 = 0.8
        ])
        self.assertEqual(accept[1]["frame_t"], [1, 2])

    def test_one_to_one_greedy_resolves_collision(self):
        anchors = [
            F(1, 1, 1, 1.0, 2.0, (0, 1, 2, 3)),
            F(1, 2, 1, 1.0, 2.0, (0, 1, 2, 3, 4)),
        ]
        candidates = [
            F(2, 1, 1, 1.0, 2.0, (0, 1, 2, 3, 4)),
            F(2, 2, 1, 1.0, 2.0, (0, 1, 2, 3, 5)),
        ]
        series = track.track_system([anchors, candidates])
        # B-X = 1.0 first; A then takes Y (0.8) rather than colliding on X.
        self.assertEqual(series[2]["feature_id"], [2, 1])
        self.assertEqual(series[1]["feature_id"], [1, 2])

    def test_series_npz_roundtrip(self):
        frames = [
            [F(1, 1, 1, 1.0, 2.0, (0, 1, 2, 3)),
             F(1, 2, 2, 0.5, 1.5, (7, 8, 9, 10))],
            [F(2, 1, 1, 1.1, 2.1, (0, 1, 2, 3, 4)),
             F(2, 2, 2, 0.6, 1.4, (7, 8, 9, 10))],
        ]
        series = track.track_system(frames)
        path = os.path.join(OUT, "series.npz")
        frame_indices = np.array([100, 200], dtype=np.int64)
        track.save_series(path, "synthetic", series, n_frames=2,
                          frame_indices=frame_indices)
        loaded = track.load_series(path)
        self.assertEqual(loaded["system"], "synthetic")
        self.assertEqual(loaded["n_frames"], 2)
        np.testing.assert_array_equal(loaded["frame_indices"],
                                      frame_indices)
        self.assertEqual(loaded["series"][1]["frame_t"], [1, 2])
        self.assertEqual(loaded["series"][1]["anchor_atoms"],
                         (0, 1, 2, 3))
        self.assertEqual(loaded["series"][2]["dim"], 2)

    def test_set_overlap(self):
        self.assertEqual(track.set_overlap((0, 1, 2, 3), (0, 1, 2, 4)),
                         0.75)
        self.assertEqual(track.set_overlap((), ()), 0.0)
        self.assertEqual(track.set_overlap((1, 2), (1, 2, 3)), 2 / 3)