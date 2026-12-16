# CrypToth Adaptation — License & Dependency Inspection

*Session date: 2026-12-08/09. All findings below were verified in this exploration session from local
files, upstream repositories/CRAN pages, or the *installed* package metadata in the local conda
environments (the "py3" and "prolif" conda envs on this machine).
Items **not** verified here are explicitly flagged.*

---

## 1. The CrypToth software stack is AGPL (non-commercial) — the key finding

### 1.1 CrypToth repository (this clone)

`LICENSE` (repo root; governs `cosmdanalyzer/`, `source/FF-score_calculator/PU-Change-Point.R`,
`CrypToth.ipynb`, input files):

> CrypToth is licensed under different terms for non-commercial and commercial use.
> If you wish to use CrypToth for commercial purposes, please contact AIST Solutions Co. [...]
> Copyright (c) National Institute of Advanced Industrial Science and Technology (AIST), 2025
> --- Non-commercial License (use for academic or personal purposes) ---
> This program is free software: you can redistribute it and/or modify it under the terms of the
> GNU Affero General Public License as published by the Free Software Foundation, either version 3
> of the License. [...]

Commercial contacts named in the file: Okayama University (j-koseki-at-okayama-u.ac.jp, per file) and
AIST Solutions Co. (Tsukuba; contact form URL in file).

### 1.2 DAIS repository (cloned, gitignored, at `DAIS/`)

`DAIS/LISENCE` (note the filename typo in the upstream repo):

> DAIS is free software: you can redistribute it and/or modify it under the terms of the GNU Affero
> General Public License [...] Copyright (c) J. Koseki, 2025
> Summary:
> - You may copy, distribute, and modify this program, provided you publish the source code of your modifications.
> - If you use this program to provide a service over a network, you must also make the source code of your modifications available to users of the service.
> - Commercial use is permitted, but you must comply with the license terms.

### 1.3 cosmdanalyzer (Python, in-repo)

- No separate license file in `cosmdanalyzer/`; its README header states
  "Copyright (c) Chie Motono and Kenichiro Imai, AIST, 2024" and the `pyproject.toml` declares **no
  license field**. It is covered by the repo-root `LICENSE` (AGPL-3, non-commercial dual license) like
  the rest of the repository. *Flag: technically unverified whether AIST intended a different license
  for this sub-project; treat as repo-AGPL.*

### 1.4 The paper (provided as `ci4c02111.pdf` / `ci4c02111_paper.txt`)

Koseki J, Motono C, Yanagisawa K, Kudo G, Yoshino R, Hirokawa T, Imai K.
*CrypToth: Cryptic Pocket Detection through Mixed-Solvent Molecular Dynamics Simulations-Based
Topological Data Analysis.* J. Chem. Inf. Model. 2025, 65(11):5567–5575. DOI: 10.1021/acs.jcim.4c02111
(preprint: bioRxiv, DOI: 10.1101/2024.07.10.602991).

Page-1 footer: "This article is licensed under CC-BY-NC-ND 4.0". This constrains *the article text and
figures* (no commercial reuse, no modified redistribution of the article itself). It does **not**
restrict implementing the method described in the article. The DAIS method paper is separately:
Koseki J et al., *Comput. Struct. Biotechnol. J.* 2023, 21:2950–2959 (CSBJ is open access).

---

## 2. What AGPL means for the adaptation work (plain summary, not legal advice)

| Action | License consequence |
|---|---|
| Run unmodified CrypToth/DAIS/cosmdanalyzer internally (this lab, academic) | Unrestricted. Output data (hotspots, scores, PDBs) are **not** derivatives of the code. |
| Publish results produced with the original pipeline (papers/figures) | Unrestricted (results are data; cite the papers). |
| Modify their code (fixes, tweaks) or **port/translate it** (incl. a Python "port" of the R/Python logic) | The modified/portions are derivative works → **AGPL-3.0 applies to those portions**; must publish source if you distribute them or offer them as a network service. Commercial use additionally requires the CrypToth commercial license. |
| Independent reimplementation of the method from the papers + this exploration's method documentation | Copyright protects *code*, not algorithms. A clean-room implementation can carry any license you choose (cite CrypToth/DAIS papers). |

**Recommendation for this project:** implement the adapted pipeline from the *method descriptions*
(the paper's Methods/Figure 1, the CrypToth README/notebook protocol, and the workflow trace in
`EXPLORE-REPORT.md`), not by code translation. Keep the original clones only for validation runs and
reference. Any tool written under this policy can be released freely (e.g., MIT/BSD) by the authors.

---

## 3. Direct dependencies of the original pipeline

### 3.1 Simulation / system-building side (exprorer_msmd, external, MIT)

`exprorer_msmd` (github.com/keisuke-yanagisawa/exprorer_msmd) — **MIT license** (verified from the
repo). Used by CrypToth for MSMD runs (GROMACS), box packing, and the PMAP grids. Not needed for the
analysis-side adaptation (see report), but MIT is permissive anyway.

Engines it wraps (original pipeline only; not needed in the adapted, analysis-only workflow):

| Software | License | Verified from |
|---|---|---|
| GROMACS | **LGPL-2.1** (COPYING header verified: "GNU LESSER GENERAL PUBLIC LICENSE Version 2.1") | github.com/gromacs/gromacs `COPYING` |
| AmberTools (tleap, cpptraj, ...) | "components are mostly released under the **GPL**; a few components public domain/other open-source; *sander* has LGPL" | ambermd.org/AmberTools.php (verbatim) |
| PACKMOL | **MIT** today (repo archived Nov 2026; succeeded by Packmol.jl). The 18.169-era release license **not re-verified** — only relevant if redistributing the original system-building stack. | github.com/m3g/packmol |
| Gaussian 16 (probe RESP charges) | Proprietary (commercial). Replaceable by any RESP workflow (e.g., AmberTools' own `antechamber`/`respgen`/`resp`, `psi4` — LGPL, **not verified here**) if ever regenerating probes. | paper |

### 3.2 Analysis side — R stack (the "is DAIS-in-R okay?" question)

| Package | Version (verified) | License | Status |
|---|---|---|---|
| **TDA** (ripsDiag; Dionysus/GUDHI/PHAT backends) | 1.9.4 (2025-02-02) | **GPL-3** | Active on CRAN (an earlier archival episode is over; sources also in CRAN Archive). Note: TDA bundles C++ GUDHI/Dionysus/PHAT — see `inst/COPYRIGHTS` inside TDA for the bundled-license detail (**not verified here**) before redistributing R env bundles. |
| bio3d | 2.4-5 | **GPL-2 \| GPL-3** | Active |
| earth (MARS smoothing) | 5.3.6 | **GPL-3** | Active |
| data.table, readr, tidyr, stringr, dplyr, tidyverse, kernlab, openxlsx, Rtsne, mclust, gplots, pheatmap | — | **Not individually verified** in this session; CRAN-ubiquitous GPL-2/3 and MIT packages. Only matter for running, which is unrestricted. Verify individually only if you redistribute a bundled R environment. | README lists these as required |
| r-base (conda-TDA.yml) | R 4.3.1 (yml) | GPL-2/3 | — |

GPL-family R packages impose **no** restriction on running them and using their outputs.

### 3.3 Analysis side — Python stack actually needed

Verified from *installed* `importlib.metadata` in this machine's environments:

| Package / env | Version | License (installed metadata) |
|---|---|---|
| MDAnalysis — **py3 env** | 2.7.0 | **GPLv3+** |
| MDAnalysis — **prolif env** | 2.10.0 | **LGPLv3+** *(same library, later release under a weaker copyleft — relicensing between 2.7 and 2.10; check the exact upstream terms before distributing either)* |
| griddataformats (GridData/Grid OpenDX) | 1.0.2 | **LGPLv3** |
| mdtraj | 1.10.0 | LGPLv2.1+ |
| RDKit — **only in prolif env** (missing in py3) | 2025.9.3 | **BSD-3-Clause** |
| prolif (prolif env) | 2.0.3 | Apache-2.0 |
| numpy / scipy / scikit-learn / pandas / statsmodels / networkx / seaborn | 1.26.4 / 1.14.1 / 1.5.2 / 2.2.3 / 0.14.3 / 3.3 / 0.13.2 | **BSD** |
| matplotlib | 3.9.2 | PSF-style (matplotlib license) |
| biopython | 1.84 | "Freely Distributable" (permissive Biopython license) |
| PyYAML / netCDF4 | 6.0.3 / 1.7.1 | MIT |
| mda-xdrlib | 0.2.0 | PSF |

 Needed by cosmdanalyzer, not present in py3 env: **rdkit** (BSD-3; `pip/conda install rdkit` would be the only missing runtime dep; note `tomli` is replaceable by stdlib `tomllib` via a 2-line shim — a `tomli.py` shim was written to the repo's gitignored `tmp/shims/tomli.py` for the prelim test).

### 3.4 Pure-Python TDA additions (for the DAIS-core rewrite path)

| Package | License | Verified from |
|---|---|---|
| GUDHI (python module + C++ core) | **MIT** ("Copyright (c) 2014 The GUDHI developers", repo-root LICENSE) | github.com/GUDHI/gudhi-devel — **in local use since 2026-12-09:** wheel `gudhi-3.13.0-cp312-...whl` (user-downloaded from PyPI, SHA-256 `d7ce5290…` verified, gitignored `tmp/`, PYTHONPATH import; no installation into any env) |
| ripser.py | **MIT** (package + core C++ Ripser by U. Bauer) | github.com/scikit-tda/Ripser.py (superseded by the GUDHI route — no longer required) |
| persim (scikit-tda) | MIT per scikit-tda umbrella — **not individually fetched**; verify before shipping | — |

These are the only **new** dependencies an all-Python adaptation would need (one of them; GUDHI is the
primary recommendation because of representative-pair vertex locations).

---

## 4. Endangered/missing-packaging notes (affects "run-as-is" feasibility, not legality)

- `cosmdanalyzer` requires `tomli` (py<3.11); with py>=3.11 stdlib `tomllib` suffices (shim used in the
  prelim test).
- DAIS repo ships **no** `PDB_for-TDA.bash` (GROMACS-trajectory→DAIS-PDB prep; referenced by READMEs)
  and **no** `Estimate-Average-Scores.R` (final FF averaging; referenced by README + notebook). The
  ID-score-in-filename behavior exists only in the **parallel** variants of scripts 07/08
  (`R-script_parallel computing/`), not the serial ones. See EXPLORE-REPORT.md.

## 5. Bottom line

- **Academic, internal use + publication of results:** everything above is fine as-is (AGPL/GPL/LGPL/MIT/BSD
  all permit unrestricted use and publication of results).
- **If code derived from CrypToth/DAIS/cosmdanalyzer will be distributed**: those portions must be
  AGPL-3.0; commercial use needs the dual-license; independent reimplementation avoids this.
- **Safe engineering choice for this repo:** reference-only originals (gitignored or clearly fenced) +
  clean-room Python implementation of the method, MIT/BSD-licensed by us, citing the papers.
