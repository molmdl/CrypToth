"""Within-system feature tracking from frame-1 anchors (M2 Task 3).

Each frame-1 feature is an anchor.  For every later frame the anchor is
matched to the same-dimension feature maximizing the participating-set
overlap ``|A n B| / max(|A|, |B|)``; a match is accepted only when the
overlap is **strictly** greater than ``OVERLAP_ACCEPT`` (0.75).  Within a
frame, candidate pairs are processed greedily by descending overlap with
one-to-one assignment (ties broken by ascending anchor/candidate feature
ID).  The first unmatched frame terminates that anchor's series: later
frames are NA, never an invented second-best continuation.

References: Koseki et al. 2025 (J. Chem. Inf. Model. 65:5567,
doi:10.1021/acs.jcim.4c02111) and the DAIS paper (Comput. Struct.
Biotechnol. J. 21:2950, doi:10.1016/j.csbj.2023.05.009).  Clean-room
implementation of EXPLORE-REPORT section 5; no AGPL source text copied.
Deviations: GUDHI birth/death-simplex vertex sets replace Dionysus cycle
locations (EXPLORE-REPORT sections 5 and 8); the matcher is deterministic
and one-to-one within a frame.
"""

import logging
import os

import numpy as np

from adapted.common.constants import OVERLAP_ACCEPT
from adapted.pydais.ph_gudhi import Feature

logger = logging.getLogger(__name__)


def set_overlap(set_a, set_b):
    """Return ``|A n B| / max(|A|, |B|)`` (0.0 for two empty sets)."""
    a = set(int(x) for x in set_a)
    b = set(int(x) for x in set_b)
    if not a and not b:
        return 0.0
    denom = max(len(a), len(b))
    if denom == 0:
        return 0.0
    return len(a & b) / float(denom)


def greedy_assignment(anchor_features, candidate_features,
                      threshold=OVERLAP_ACCEPT, one_to_one=True):
    """Match anchors to candidates by descending dim-matched overlap.

    Returns
    -------
    dict[int, tuple[int, float]]
        anchor list index -> (candidate list index, overlap), only for
        accepted pairs.  Acceptance is strict ``overlap > threshold``.
    """
    anchors = list(anchor_features)
    candidates = list(candidate_features)
    if not anchors or not candidates:
        return {}

    if not one_to_one:
        matches = {}
        for ai, anchor in enumerate(anchors):
            best = None
            for ci, cand in enumerate(candidates):
                if int(anchor.dim) != int(cand.dim):
                    continue
                ov = set_overlap(anchor.atoms, cand.atoms)
                if ov <= threshold:
                    continue
                key = (-ov, int(cand.feature_id), ci)
                if best is None or key < best[0]:
                    best = (key, ci, ov)
            if best is not None:
                matches[ai] = (best[1], best[2])
        return matches

    pairs = []
    for ai, anchor in enumerate(anchors):
        for ci, cand in enumerate(candidates):
            if int(anchor.dim) != int(cand.dim):
                continue
            ov = set_overlap(anchor.atoms, cand.atoms)
            if ov > threshold:
                pairs.append((-ov, int(anchor.feature_id),
                              int(cand.feature_id), ai, ci, ov))
    pairs.sort(key=lambda item: item[:5])
    used_a = set()
    used_c = set()
    matches = {}
    for _, _, _, ai, ci, ov in pairs:
        if ai in used_a or ci in used_c:
            continue
        used_a.add(ai)
        used_c.add(ci)
        matches[ai] = (ci, ov)
    return matches


def track_system(frame_features, threshold=OVERLAP_ACCEPT, one_to_one=True):
    """Track frame-1 anchors through a list of per-frame feature lists.

    Parameters
    ----------
    frame_features : list[list[Feature]]
        Index 0 is frame 1.  Empty frames are allowed (they terminate all
        still-active series).

    Returns
    -------
    dict[int, dict]
        anchor feature_id -> series dict with ``dim``, ``anchor_atoms``,
        ``frame_t`` (starts at 1), ``feature_id``, ``birth``, ``death``.
    """
    frames = [list(f) for f in frame_features]
    if not frames:
        return {}
    anchors = sorted(frames[0], key=lambda f: f.feature_id)
    series = {}
    active = []
    for anchor in anchors:
        series[int(anchor.feature_id)] = {
            "anchor_feature_id": int(anchor.feature_id),
            "dim": int(anchor.dim),
            "anchor_atoms": tuple(int(a) for a in anchor.atoms),
            "frame_t": [1],
            "feature_id": [int(anchor.feature_id)],
            "birth": [float(anchor.birth)],
            "death": [float(anchor.death)],
        }
        active.append(int(anchor.feature_id))

    anchor_by_id = {int(a.feature_id): a for a in anchors}
    for t in range(2, len(frames) + 1):
        if not active:
            break
        candidates = sorted(frames[t - 1], key=lambda f: f.feature_id)
        active_features = [anchor_by_id[aid] for aid in active]
        matches = greedy_assignment(
            active_features, candidates, threshold=threshold,
            one_to_one=one_to_one)
        still_active = []
        for ai, anchor_id in enumerate(active):
            if ai not in matches:
                continue  # series stops here; later frames stay NA
            ci, _ = matches[ai]
            cand = candidates[ci]
            entry = series[anchor_id]
            entry["frame_t"].append(int(t))
            entry["feature_id"].append(int(cand.feature_id))
            entry["birth"].append(float(cand.birth))
            entry["death"].append(float(cand.death))
            still_active.append(anchor_id)
        active = still_active
    return series


def save_series(path, system, series, n_frames, frame_indices=None):
    """Write the per-system tracked-series table as a compressed NPZ."""
    anchor_ids = sorted(int(a) for a in series)
    atom_indices = []
    atom_offsets = [0]
    frame_t_flat = []
    feature_id_flat = []
    birth_flat = []
    death_flat = []
    series_offsets = [0]
    dims = []
    for anchor_id in anchor_ids:
        entry = series[anchor_id]
        dims.append(int(entry["dim"]))
        atom_indices.extend(int(a) for a in entry["anchor_atoms"])
        atom_offsets.append(len(atom_indices))
        frame_t_flat.extend(int(t) for t in entry["frame_t"])
        feature_id_flat.extend(int(f) for f in entry["feature_id"])
        birth_flat.extend(float(b) for b in entry["birth"])
        death_flat.extend(float(d) for d in entry["death"])
        series_offsets.append(len(frame_t_flat))
    payload = {
        "system": np.asarray(str(system)),
        "n_frames": np.int64(n_frames),
        "anchor_feature_id": np.asarray(anchor_ids, dtype=np.int64),
        "dim": np.asarray(dims, dtype=np.int64),
        "atom_indices": np.asarray(atom_indices, dtype=np.int64),
        "atom_offsets": np.asarray(atom_offsets, dtype=np.int64),
        "frame_t": np.asarray(frame_t_flat, dtype=np.int64),
        "feature_id": np.asarray(feature_id_flat, dtype=np.int64),
        "birth": np.asarray(birth_flat, dtype=np.float64),
        "death": np.asarray(death_flat, dtype=np.float64),
        "series_offsets": np.asarray(series_offsets, dtype=np.int64),
    }
    if frame_indices is not None:
        payload["frame_indices"] = np.asarray(
            frame_indices, dtype=np.int64)
    parent = os.path.dirname(os.path.abspath(path))
    os.makedirs(parent, exist_ok=True)
    with open(path, "wb") as handle:
        np.savez_compressed(handle, **payload)
    logger.info("Tracked %d anchor series over %d frames -> %s",
                len(anchor_ids), n_frames, path)
    return path


def load_series(path):
    """Load a series NPZ written by :func:`save_series` (no pickle)."""
    with np.load(path, allow_pickle=False) as data:
        payload = {key: data[key] for key in data.files}
    anchor_ids = np.asarray(payload["anchor_feature_id"], dtype=np.int64)
    dims = np.asarray(payload["dim"], dtype=np.int64)
    atom_indices = np.asarray(payload["atom_indices"], dtype=np.int64)
    atom_offsets = np.asarray(payload["atom_offsets"], dtype=np.int64)
    frame_t = np.asarray(payload["frame_t"], dtype=np.int64)
    feature_id = np.asarray(payload["feature_id"], dtype=np.int64)
    birth = np.asarray(payload["birth"], dtype=np.float64)
    death = np.asarray(payload["death"], dtype=np.float64)
    series_offsets = np.asarray(payload["series_offsets"], dtype=np.int64)
    if atom_offsets.size != len(anchor_ids) + 1:
        raise ValueError(f"{path}: atom_offsets length mismatch")
    if series_offsets.size != len(anchor_ids) + 1:
        raise ValueError(f"{path}: series_offsets length mismatch")
    series = {}
    for i, anchor_id in enumerate(anchor_ids):
        s0, s1 = series_offsets[i], series_offsets[i + 1]
        a0, a1 = atom_offsets[i], atom_offsets[i + 1]
        series[int(anchor_id)] = {
            "anchor_feature_id": int(anchor_id),
            "dim": int(dims[i]),
            "anchor_atoms": tuple(
                int(a) for a in atom_indices[a0:a1]),
            "frame_t": [int(t) for t in frame_t[s0:s1]],
            "feature_id": [int(f) for f in feature_id[s0:s1]],
            "birth": [float(b) for b in birth[s0:s1]],
            "death": [float(d) for d in death[s0:s1]],
        }
    frame_indices = None
    if "frame_indices" in payload:
        frame_indices = np.asarray(
            payload["frame_indices"], dtype=np.int64)
    return {
        "system": str(payload["system"]),
        "n_frames": int(payload["n_frames"]),
        "frame_indices": frame_indices,
        "series": series,
    }


def series_anchor_features(series):
    """Build frame-1 :class:`Feature` objects from a series dict."""
    features = []
    for anchor_id in sorted(series):
        entry = series[anchor_id]
        features.append(Feature(
            frame_t=1,
            feature_id=int(anchor_id),
            dim=int(entry["dim"]),
            birth=float(entry["birth"][0]),
            death=float(entry["death"][0]),
            atoms=tuple(int(a) for a in entry["anchor_atoms"]),
        ))
    return features