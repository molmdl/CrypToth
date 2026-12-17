"""Case/control pairing of frame-1 anchor feature sets (M2 Task 4a).

The same dim-matched greedy overlap matcher as within-system tracking is
applied between the case anchor set and the control anchor set.  Matching
is one-to-one by descending overlap (strictly ``> OVERLAP_ACCEPT``).  Every
case anchor is retained: an unmatched case anchor is a novel feature with
``control_anchor_id = None`` (its control series is NA), not a fabricated
match.  Pair IDs are the case anchor feature IDs, so ``id_features.csv``
and ``id_residues.csv`` join without a second mapping table.

References: Koseki et al. 2025 (J. Chem. Inf. Model. 65:5567,
doi:10.1021/acs.jcim.4c02111) and the DAIS paper (Comput. Struct.
Biotechnol. J. 21:2950, doi:10.1016/j.csbj.2023.05.009).  Clean-room
implementation of EXPLORE-REPORT section 5; no AGPL source text copied.
Deviations: GUDHI birth/death-simplex vertex sets replace Dionysus cycle
locations; pairing is a deterministic one-to-one greedy interpretation of
the overlap rule (duplicate-free case/control assignment).
"""

import csv
import logging
import os
from dataclasses import dataclass

from adapted.common.constants import OVERLAP_ACCEPT
from adapted.pydais.track import greedy_assignment, series_anchor_features

logger = logging.getLogger(__name__)


@dataclass
class Pair:
    """One case-anchor / optional-control-anchor pairing."""

    case: str
    control: str
    pair_id: int
    dim: int
    case_anchor_id: int
    control_anchor_id: object  # int or None
    case_series: dict
    control_series: object  # dict or None

    @property
    def matched(self):
        return self.control_anchor_id is not None


def pair_systems(case_name, control_name, case_series, control_series,
                 threshold=OVERLAP_ACCEPT, one_to_one=True):
    """Pair case and control tracked series by frame-1 anchor overlap.

    Parameters
    ----------
    case_series, control_series : dict[int, dict]
        Outputs of :func:`adapted.pydais.track.track_system`.

    Returns
    -------
    list[Pair]
        Case-anchor order; unmatched case features retained with a None
        control.
    """
    case_anchors = series_anchor_features(case_series)
    control_anchors = series_anchor_features(control_series)
    control_by_id = {int(f.feature_id): f for f in control_anchors}
    matches = greedy_assignment(
        case_anchors, control_anchors, threshold=threshold,
        one_to_one=one_to_one)
    pairs = []
    for ai, case_feature in enumerate(case_anchors):
        case_id = int(case_feature.feature_id)
        control_id = None
        control_entry = None
        if ai in matches:
            ci, _ = matches[ai]
            control_id = int(control_anchors[ci].feature_id)
            control_entry = control_series[control_id]
            if control_id not in control_by_id:  # defensive
                raise KeyError(f"control anchor {control_id} missing")
        pairs.append(Pair(
            case=str(case_name),
            control=str(control_name),
            pair_id=case_id,
            dim=int(case_feature.dim),
            case_anchor_id=case_id,
            control_anchor_id=control_id,
            case_series=case_series[case_id],
            control_series=control_entry,
        ))
    n_matched = sum(1 for p in pairs if p.matched)
    logger.info(
        "Paired %s vs %s: %d case anchors, %d matched, %d novel",
        case_name, control_name, len(pairs), n_matched,
        len(pairs) - n_matched)
    return pairs


def write_pairs_csv(path, pairs):
    """Write the full pair map (including NA controls) as a local CSV.

    This is a pydais-local diagnostic table, not a PLAN-REPORT section-4
    handoff schema; the authoritative scored handoff is ``id_features.csv``.
    """
    parent = os.path.dirname(os.path.abspath(path))
    os.makedirs(parent, exist_ok=True)
    fields = ["case", "control", "pair_id", "dim", "case_anchor_id",
              "control_anchor_id", "case_n_frames", "control_n_frames",
              "matched"]
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for pair in pairs:
            writer.writerow({
                "case": pair.case,
                "control": pair.control,
                "pair_id": int(pair.pair_id),
                "dim": int(pair.dim),
                "case_anchor_id": int(pair.case_anchor_id),
                "control_anchor_id": ("" if pair.control_anchor_id is None
                                     else int(pair.control_anchor_id)),
                "case_n_frames": len(pair.case_series["frame_t"]),
                "control_n_frames": (0 if pair.control_series is None
                                    else len(pair.control_series["frame_t"])),
                "matched": bool(pair.matched),
            })
    return path