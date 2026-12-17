"""pyhotspot: occupancy grids -> hotspots -> patches -> APOL markers (M1).

Two input modes share one hotspot stage (DECISIONS D-13):

* mode B (``read_pmap``) consumes the shipped 2AM9 sample
  (``maxPMAP_*_nVH.dx`` + ``*_position_check2.pdb`` frame sets) exactly as
  the original cosmdanalyzer did, for oracle comparison;
* mode A (``build_grid``) builds WHAM-weighted heavy-atom occupancy grids
  from LFS-HREX ``v1.pdb``/``v1.xtc``/``weights.xvg``.

References: Koseki et al. 2025 (JCIM 65:5567,
doi:10.1021/acs.jcim.4c02111) and the DAIS paper (CSBJ 21:2950,
doi:10.1016/j.csbj.2023.05.009).  Clean-room implementation; no AGPL
source text copied.

Deviations: 3.5 A admittance/patch radii (D-4; original code 5.0 A);
exposure is a textbook Shrake-Rupley SASA approximation (64 points/atom,
heavy atoms, max over pooled frames) of the original geometric test;
mode-A occupancy is a WHAM-weighted mean over the single merged HREX
stream replacing the original max-over-runs aggregation; LOWESS is
M2-only (n/a here).
"""

# Submodules are imported explicitly by callers (avoids import cycles
# while the package is being assembled): read_pmap, exposure,
# hotspot_stage, patches, apol, build_grid, run.
