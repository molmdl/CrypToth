"""Stage-2 apo-control and REAL case-vs-control composition (D-15).

This package is a pure-composition layer over the immutable stage-1
modules (``adapted.pydais.*``, ``adapted.weighting.*``,
``adapted.pyffscore.*`` and ``adapted.common.*``).  It builds the
user-provided apo cMD control arms, the apo-vs-apo machinery null, the
weighted-primary real pairs (WHAM-stratified case arm vs uniform apo
control), the uniform-mirror sidecar pairs, and the merged-fullset FF
joins.  No stage-1 module source is edited.

Run labels (binding, D-15): ``real_weighted_primary`` /
``uniform_mirror_sidecar`` / ``apo_vs_apo_machinery_null``; stage-1
``machinery_null*`` labels are never re-branded.

References: Koseki et al. 2025 (J. Chem. Inf. Model. 65:5567,
doi:10.1021/acs.jcim.4c02111) and the DAIS paper (Comput. Struct.
Biotechnol. J. 21:2950, doi:10.1016/j.csbj.2023.05.009).  Clean-room
implementation from the method descriptions; not derived from AGPL
sources.  Registered deviations: weighted-primary case arms vs the
unweighted published method (D-5 -> D-15 section 1), LOWESS smoothing
(D-3), 3.5 A radii (D-4), GUDHI persistence backend (D-7), and the
8 x 1 us apo cMD control replacing the original 5 x 5 ns WAT runs
(D-2 un-postpone / D-15 section 6).
"""