"""M5 WHAM weight-aware extension (post-pilot, labeled variant).

Pure composition over the pydais/pyffscore library functions; the M2/M3
modules and ``adapted/pydais/run.py`` are not modified.  Uniform mirror
numbers are never overwritten: weighted outputs carry
``run=machinery_null_weighted`` and live under
``adapted/out/weighting/``.
"""

from adapted.weighting.subsample import (
    SUBSAMPLE_MODE,
    SUBSAMPLE_MODES,
    complement_phase_picks,
    ess,
    pick_weighted_frames,
    resolve_mode,
)
from adapted.weighting.weighted_ff import (
    RUN_LABEL,
    ffScoresWeighted,
    normalize_hit_weights,
)

__all__ = [
    "SUBSAMPLE_MODE",
    "SUBSAMPLE_MODES",
    "ess",
    "pick_weighted_frames",
    "complement_phase_picks",
    "resolve_mode",
    "RUN_LABEL",
    "ffScoresWeighted",
    "normalize_hit_weights",
]