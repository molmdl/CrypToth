"""pyffscore — retained ID change-points -> per-hotspot FF scores (M3).

Pure-tabular stage of the clean-room CrypToth adaptation:

* retain ID feature rows with ``|ID| >= ID_RETENTION_MIN`` (paper value
  5.0; the LOWESS-smoothed ID scale is ours, so the scale MUST be
  re-verified on pilot data — DECISIONS D-8);
* expand retained rows to their attributed residues and average |ID| per
  residue;
* join to hotspot patch residues and compute Count / Ave.Score / Cor.Score
  (EXPLORE-REPORT section 5; M3-PLAN Task 1);
* multi-run averaging with the >1-SD Tot.Count outlier drop described in
  ``CrypToth.ipynb`` cell 29 (M3-PLAN Task 2).

References: Koseki et al. 2025 (J. Chem. Inf. Model. 65:5567,
doi:10.1021/acs.jcim.4c02111) and the DAIS paper (Comput. Struct.
Biotechnol. J. 21:2950, doi:10.1016/j.csbj.2023.05.009).  Clean-room
implementation from the method descriptions; no AGPL source text copied.

Deviations: LOWESS (statsmodels) replaces MARS ``earth()`` in the ID
stage (D-3), so the published |ID| >= 5 retention scale is not guaranteed
identical and is a pilot-calibration item (D-8); the multi-run final
average is a documented approximation because
``Estimate-Average-Scores.R`` is missing upstream (EXPLORE-REPORT 8.4).
"""

try:  # orchestrator-added shared constants (M3-PLAN / DECISIONS D-8)
    from adapted.common.constants import ID_RETENTION_MIN, MULTIRUN_SD_DROP
except ImportError:  # pragma: no cover - only if the shared file regresses
    ID_RETENTION_MIN = 5.0
    MULTIRUN_SD_DROP = 1.0
    LOCAL_CONSTANT_FALLBACK = True
else:
    LOCAL_CONSTANT_FALLBACK = False

MULTIRUN_RULE_LABEL = "ff_score_notebook_rule"
"""Output column name for the multi-run averaged FF score."""

MULTIRUN_RULE_NOTE = (
    "documented-approximation (Estimate-Average-Scores.R missing upstream)"
)
"""Provenance note required by M3-PLAN Task 2 / EXPLORE-REPORT 8.4."""

AVE_SCORE_DEFINITION = (
    "unweighted mean of per-residue mean |ID| over counted hotspot "
    "residues (M3-PLAN Task 1 / EXPLORE-REPORT section 5)"
)

__all__ = [
    "ID_RETENTION_MIN",
    "MULTIRUN_SD_DROP",
    "LOCAL_CONSTANT_FALLBACK",
    "MULTIRUN_RULE_LABEL",
    "MULTIRUN_RULE_NOTE",
    "AVE_SCORE_DEFINITION",
]