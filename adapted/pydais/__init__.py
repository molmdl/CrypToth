"""Pure-Python DAIS structural-change machinery (M2 of the adaptation).

Pipeline: C-alpha frame extraction (MDAnalysis, coordinates used as-is from
the user's rotated-fit merged HREX stream, DECISIONS D-12) -> per-frame
Vietoris-Rips persistent homology (GUDHI via ``PYTHONPATH=tmp/gudhi_pkg``,
never installed, D-7) -> frame-1-anchored greedy feature tracking -> case /
control pairing -> polar transform, MAD outlier rule, case-referenced
normalization, LOWESS smoothing (D-3 substitute for ``earth()``/MARS) ->
signed ID scores -> residue attribution.

Validation status (D-2): MACHINERY / PLUMBING VALIDATION ONLY.  No
water-only control arm and no t1 repeat exist, so ID scores are not
method-validated here; the lig1_t0a vs lig1_t0b run is a pseudo-null
machinery check.

References: Koseki et al. 2025 (J. Chem. Inf. Model. 65:5567,
doi:10.1021/acs.jcim.4c02111) and the DAIS paper (Comput. Struct.
Biotechnol. J. 21:2950, doi:10.1016/j.csbj.2023.05.009).  Clean-room
implementation from EXPLORE-REPORT section 5 and M2-PLAN; no AGPL source
text copied except the explicitly flagged D-6 R-consult in ``idscore.py``
(MAD outlier rule semantics, AGPL-3.0 derivative header there).

Deviations: LOWESS (statsmodels) replaces MARS ``earth()`` (D-3); GUDHI
``persistence_pairs()`` birth/death-simplex vertex sets replace Dionysus
representative-cycle locations (EXPLORE-REPORT sections 5 and 8 -- not
bit-identical, same matching role); theta uses ``arctan2`` (avoids the
original's b=0 singularity, EXPLORE-REPORT 3.3); uniform frame subsampling
(D-5; weight-aware variant is M5); case-referenced r0 normalization per
M2-PLAN (a deliberate fix that makes the ADMIT_GATE non-trivial).
"""