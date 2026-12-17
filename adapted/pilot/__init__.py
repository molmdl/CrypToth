"""Pilot integration and oracle-comparison utilities (M1 creates
``compare_oracle.py``; M4 adds ``run_pilot.py``).

References: Koseki et al. 2025 (JCIM 65:5567,
doi:10.1021/acs.jcim.4c02111) and the DAIS paper (CSBJ 21:2950,
doi:10.1016/j.csbj.2023.05.009).  Clean-room implementation; no AGPL
source text copied.
Deviations: 3.5 A radii (D-4); Shrake-Rupley exposure approximation;
WHAM-weighted-mean aggregation replacing the original max-over-runs;
LOWESS (statsmodels) replaces MARS earth() in M2 (n/a in M1).
"""
