"""Pure-Python CrypToth adaptation for LFS-HREX sampling.

Clean-room implementation of the CrypToth analysis stages (hotspot detection,
DAIS structural-change analysis, FF scoring) for WHAM-reweighted LFS-HREX
trajectories.  No AGPL source text is copied from ``cosmdanalyzer`` or
``DAIS``; the method is re-implemented from the publications and the
exploration-stage specification (``adaptplans/0_explore/``).

References
----------
* Koseki et al. 2025, J. Chem. Inf. Model. 65:5567,
  doi:10.1021/acs.jcim.4c02111 (CrypToth method).
* DAIS paper, Comput. Struct. Biotechnol. J. 21:2950,
  doi:10.1016/j.csbj.2023.05.009 (persistent-homology structural-change
  analysis).

Deviations from the original pipeline (documented per module as well)
---------------------------------------------------------------------
* Exposed-atom admittance / patch radii use the paper value 3.5 A
  (DECISIONS D-4), not the original code's 5.0 A.
* LOWESS (statsmodels) replaces MARS ``earth()`` smoothing in the DAIS
  stage (M2; not used in M1).
* The original's geometric exposed-atom test is approximated by a
  textbook Shrake-Rupley SASA (64 test points/atom, heavy atoms only,
  max-over-pooled-frames) in M1.
* WHAM-weighted mean accumulation over the single merged HREX stream
  replaces the original ``aggregation: max`` over independent MSMD runs
  (D-12); the occupancy grid is a weighted fraction of
  (frame, heavy-atom) instances.
"""

__version__ = "0.1.0"
TOOL_NAME = "adapted-cryptoth"
