# Preliminary Run Test — cosmdanalyzer in existing conda environments

*Session: 2026-12-09. Goal: verify that the CrypToth hotspot stage runs **unmodified** inside the
existing conda environments, with no package installation (per AGENTS.md), and characterize its
runtime/determinism. A `tomli` → stdlib-`tomllib` shim was the only code-adjacent intervention
(allowed: "you may add to python path").*

## 1. Environment facts (measured)

| Aspect | Result |
|---|---|
| `py3` (active) | Python 3.12.6; MDAnalysis 2.7.0, numpy 1.26.4, scipy 1.14.1, sklearn 1.5.2, griddataformats 1.0.2 (`import gridData`) — **no `rdkit`**, **no `R`/`Rscript` anywhere on PATH** |
| `prolif` | Python 3.14.1; **rdkit 2025.9.3**, gridData 1.0.2, numpy 2.3.5, MDAnalysis 2.10.0 |
| `gmxMMPBSA`, `py3_0`, `quickice` | gridData present, no rdkit |
| AmberTools26 build-in miniconda | no R binaries |
| `gfortran` | present on this cluster — only relevant to the (unused) DAIS Fortran frame splitter |

Negative control (py3 env):

```
$ cd cosmdanalyzer && python -c "from src import main"
ModuleNotFoundError: No module named 'rdkit'   (from src/chem/rdkitutil.py: `from rdkit import Chem`)
```

**Conclusion:** `rdkit` is the *only* missing hard dependency of cosmdanalyzer in the active env
(`tomli` is stdlib-replaceable; `gridData` already installed; no R present, so DAIS cannot run as-is
anywhere on this machine without a new R conda env).

## 2. Test setup

Shim (created at the repo's gitignored `tmp/shims/tomli.py`, added to `PYTHONPATH`; the verified
reference outputs are persisted under repo `tmp/cosmd_out/` instead of the ephemeral system-tmp
location used during the historical run):

```python
from tomllib import load, loads  # stdlib since 3.11
```

Command (run from the `cosmdanalyzer/` directory, unmodified source, `setting.toml` as shipped,
inside the activated **`prolif`** conda env — interpreter invoked as plain `python`; paths
repo-relative):

```bash
PYTHONPATH=../tmp/shims PYTHONUNBUFFERED=1 \
  python -u cosmdanalyzer.py \
  -s setting.toml ../tmp/cosmd_out/multi sample_input/multi -v
```

Sample: `sample_input/multi` = probes A00 (dimethyl ether) + A01 (benzene), each = 2 runs × 21 MODEL
frames (~4,700 atoms/frame incl. explicit H) + 80×80×80 Å (1 Å voxel) `maxPMAP_*_nVH.dx`.

## 3. Results

- **Runs to completion — no code changes, no installing.** Stdout record:
  ```
  n_hotspot = 13
  calc system A00, n_frame = 42
  ..........................................
  calc system A01, n_frame = 42
  ..........................................
  ```
  → 13 cross-probe hotspots detected from the two PMAPs (paper's canonical 2AM9 test case reports 18
  hotspots for the full 6-probe data; 13 from a 2-probe subset is consistent).

- **Runtime:** ≈ 12–15 min wall for this 2-probe × 42-frame sample on one core (100% CPU). The
  dominant cost is the pure-Python exposed-atom (solvent-accessibility) computation per frame
  (`solidcalc` + vp-trees) and the hand-rolled DBSCAN over thresholded voxels — a scipy/cKDTree-based
  rewrite would be ≥10× faster, but no rewrite is needed *just to run it*.

- **Determinism:** two independent runs produced **fully byte-identical output trees**
  (`diff -r` clean; `spot_probe.toml` and `all_info.txt` byte-equal). Good for reproducibility claims.

- **Output inventory** (matches README exactly): `all_info.txt` (frame-count-weighted mean of the 9
  score components per patch), `spot_probe.toml` (`Patch i = A00, A01` composition lines), per probe
  `{PID}/{PID}_out.pdb` (hotspot voxels as `APOL STP` pseudo-atoms in the final frame, e.g.
  `HETATM 1 APOL STP C 1 7.705 -1.971 4.577 ...`), `{PID}/{PID}.pml` (PyMOL script — this is what
  rdkit is actually used for at output time), `{PID}/{PID}_info.txt` (per-system scores), and
  `{PID}/spots/spotN.pdb` (patch residue atoms, e.g. `ATOM 930 O CYS 116 ...` — the source data for
  the "U-spots" residue tables the FF-score stage consumes).
  `spot_probe.toml` sample: `Patch 0 = A00, A01 / Patch 5 = A01 / ...` (cross-probe merge at ≥20 %
  overlap working as documented).

- **Compatibility notes:** rdkit 2025.9.3 satisfies the pyproject pin (`^2022.9.4`) in practice;
  gridData 1.0.2 loads the 80³ OpenDX under numpy 2.3.5 without issue; Python 3.14 runs the
  `X | Y`-union-typed source fine. One operational gotcha: **launch with `python -u`/
  `PYTHONUNBUFFERED=1`** — stdout is otherwise block-buffered and the log stays empty until exit
  (one buffered run's log was lost entirely while its *artifact outputs* completed fine).

## 4. Consequences for the adaptation

1. `cosmdanalyzer` is **runnable today** in the `prolif` env (only env with rdkit) for validation
   runs against the shipped sample — useful as a reference oracle for our clean-room `pyhotspot`.
2. For the *adapted* pipeline we do **not** need to keep cosmdanalyzer: rdkit is used only as a
   PDB→molecule wrapper (element tables, masses, conformers) + PyMOL-script writer; MDAnalysis covers
   everything in the `py3` env (its GPLv3+/LGPLv3+ status is immaterial for internal use; see
   `LICENSES.md`).
3. No cpptraj/tleap/fpocket/R were needed to produce the complete hotspot stage outputs.

---

## 5. GUDHI wheel validation — no-install TDA setup in the `py3` env (2026-12-09, follow-up)

**Policy compliance:** the wheel was downloaded **by the user** (AGENTS.md forbids me from
installing/downloading) from https://pypi.org/project/gudhi/#files into the gitignored `tmp/`
directory of this repo. Nothing was pip-installed into any environment; GUDHI is imported purely via
`PYTHONPATH` (same pattern as the `tomli` shim), so both envs remain untouched and reversible.

**Facts verified:**

| Check | Result |
|---|---|
| File | `tmp/gudhi-3.13.0-cp312-cp312-manylinux_2_27_x86_64.manylinux_2_28_x86_64.whl` (4,461,745 bytes) |
| SHA-256 | `d7ce52905d147a7e599607758843c7f37525c98e7aeaca87cbbbcbd3adb71598` — **matches PyPI** |
| Platform fit | py3 env = CPython 3.12.6, x86-64, system glibc 2.28 → cp312 manylinux_2_27/2_28 wheel compatible (wheel ships its own vendored libs in `gudhi.libs/`) |
| Unpacking | unzipped (add-only) to **`tmp/gudhi_pkg/`** — a compiled `.so` cannot be imported straight from a wheel zip, hence the unpack step; the original `.whl` remains alongside |
| Import in py3 | `gudhi 3.13.0` imports cleanly; only runtime dep is numpy (1.26.4 present) |

**DAIS-style smoke test** (`tmp/gudhi_smoke_test.py`, self-inserts `tmp/gudhi_pkg` into
`sys.path`): replays DAIS script 01 on a real frame of the CrypToth sample — 250 protein Cα of
`2am9_A00_position_check2.pdb` MODEL 1 (probe A00 excluded), `RipsComplex(max_edge_length=20)` →
`SimplexTree(max_dimension=3)` → `compute_persistence` → `persistence_pairs()`:

```
gudhi version: 3.13.0
C-alpha points extracted: 250   (0.06 s)
simplex tree: 3,627,442 simplices (0.1 s to build)
persistence computed in 2.0 s
H0: 250 intervals (249 with persistence > 1 A; max pers 4.00 A)
H1: 201 intervals (32 with persistence > 1 A; max pers 5.68 A)
H2:  17 intervals  (3 with persistence > 1 A; max pers 2.59 A)
persistence_pairs(): 468 pairs (0.0 s)
example H1 representative pairs (birth-vertices -> death-vertices), C alpha indices:
    [35, 38] -> [36, 37, 38]
    [49, 52] -> [49, 51, 52]
    [122, 125] -> [123, 124, 125]
peak RSS: 1.20 GB
SMOKE TEST PASSED
```

**Implications (supersede the earlier "minutes per frame" estimate):**

- The DAIS `01-CA_location` equivalent runs in **≈ 2 s per frame** (single core, 250-residue protein)
  with ~1.2 GB peak RAM → 500 frames ≈ **20 core-minutes per system**; the full CrypToth-scale
  bookkeeping (say ~30 case/control systems per protein) is a few parallel core-hours per protein —
  no obstacle. The R original was slower than this.
- **Feature locations work out of the box**: `persistence_pairs()` returns birth/death-simplices as
  Cα-index vertex sets — the direct analogue of DAIS's `cycleLocation` post-processing (not guaranteed
  bit-identical to Dionysus representative cycles; matching threshold 0.75 is robust to this).
- **Scale caveat for larger proteins:** full Rips to 20 Å grows steeply with point count (250 Cα →
  3.6 M simplices). For targets much beyond ~400 residues, budget memory first and, if needed, use
  `max_edge_length` per-protein tuning or gudhi's sparse-Rips/witness options — a pilot-scale check,
  not a blocker.

**Reproduce:** `python tmp/gudhi_smoke_test.py` (py3 env; script resolves its own path).
