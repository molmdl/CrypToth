# DATA-INVENTORY — adaptation planning stage (verified 2026-12-17)

Facts about the input data available to the pure-Python CrypToth adaptation (planning
stage, `adaptplans/1_plan/`). Built strictly under DECISIONS.md **D-11**: user-designated
locations + this repo's own files only. No filesystem search beyond that was performed.

Evidence labels used below:
- **[verified]** — directly inspected on disk in this session
- **[user]** — stated by the user (authoritative)
- **[UNVERIFIED]** — plausible but not yet backed by evidence; must be confirmed by an
  execution-time smoke test

---

## 1. Designated case data — `tmp/LFS-hrex/` (user-curated symlink set)

Layout, uniform across all 10 probe dirs **[verified]**:

```
tmp/LFS-hrex/<lig>/            lig ∈ {lig1, lig2, ..., lig9, lig10}
    v1.pdb                     trjconv single-frame box representative (~202 kB, lig1)
    v1.xtc                     GROMACS trajectory (symlink into LFS storage, 299 MB lig1)
    weights.xvg                headerless, one WHAM float per line
```

Frame/weight counts **[verified, `wc -l`]**:

| Probe set | lignames | frames = weight lines |
|---|---|---|
| Nominal (9) | lig1–lig7, lig9, lig10 | 30,008 |
| **Long (1)** | **lig8** | **50,008** |

- Total weighted frames in set: 320,080.
- Weights **sum to exactly 1.0** (probability-normalized over the merged stream;
  mean = 1/N) **[verified for lig1 and lig8]**.
- File sizes consistent with counts (`v1.xtc`: lig1 299 MB vs lig8 572 MB) **[verified]**.
- **NOT present**: `ligMQO` — still running **[user]**.

Trajectory semantics **[user, BINDING — see DECISIONS.md D-12]**:
- `v1.xtc` = production repeat **t0** (the first repeat; t1–t3 pending for ≥4 ligands).
- **Merged trajectory of 8 HREX replicas, NO demux** — frames interleave clone streams;
  WHAM weights pair frame-by-frame with this merged stream.
- **Rotated-fit** (alignment applied upstream by the user).

Probe-molecule identification **[UNVERIFIED → smoke test]**:
- No HETATM lines at the head of `v1.pdb` **[verified]** → probe molecules are identified
  via the user's established `sdf_receptors.py` conventions (per-type selection rules
  over ATOM/HETATM records). The **first execution smoke test must prove** the selection
  rules return a sensible per-ligand probe set (molecule count, element composition).

## 2. Repo-internal validation inputs — shipped 2AM9 sample + captured oracle

Sample inputs (the exact inputs the oracle run consumed) **[verified]**:

```
cosmdanalyzer/sample_input/multi/A00/output/
    maxPMAP_2am9_A00_nVH.dx          # thresholded probability-occupancy grid
    system0/ , system1/
        2am9_A00_nVH.dx              # raw VH grid
        PMAP_2am9_A00_nVH.dx         # probability PMAP grid
        GFE_2am9_A00_nVH.dx          # grid free-energy variant
        InvGFE_2am9_A00_nVH.dx       # inverse-GFE variant
        2am9_A00_position_check.pdb
        2am9_A00_position_check2.pdb # frame set consumed per HANDOFF §4
cosmdanalyzer/sample_input/multi/A01/output/   # same structure for probe A01
```

Oracle outputs (reference comparison target, byte-identical across two runs per
PRELIM-TEST.md) **[verified]**:

```
tmp/cosmd_out/multi/
    all_info.txt                    # per-patch descriptor scores: score, gfe, size,
                                   #   protrusion, convexity, compactness,
                                   #   hydrophobicity, charge_density, flexibility,
                                   #   fpocket — Patches 1..13
    spot_probe.toml                 # per-patch remaining-probe membership table
    A00/ A01/                       # per-probe dirs:
        A0X_info.txt                #   same descriptor block per probe
        A0X_out.pdb                 #   APOL-marker PDB
        A0X.pml                     #   PyMOL session
        spots/spot{1..13}.pdb       #   13 hotspot structures per probe
```

Mode-B comparison = our `pyhotspot` hotspots vs the oracle above, with the documented
radius deviation (3.5 Å vs original 5.0 Å, DECISIONS.md D-4) — compare with tolerance,
and state the deviation in every comparison report.

## 3. Deferred / missing (documented gates — not current blockers)

| Item | Status | Consequence in plans |
|---|---|---|
| Water-only controls | none stored; **postponed** (disk) **[user, D-2]** | case-vs-water arm = future gate; not planned work now |
| t1+ production repeats | still running **[user]** | t0-vs-t1 null test deferred until t1 is symlinked |
| ligMQO | still running **[user]** | excluded from pilot Phase II |
| Pre-existing BRD4 occupancy grids | none **[user]** | mode A builds grids end-to-end from trajectories + weights (conventions of `sdf_receptors.py`); no grid reuse |

## 4. Execution-time verification checklist (MUST be encoded as task criteria in plans)

1. **Per-lig frame/weight consistency**: `n_frames(Universe(v1.pdb, v1.xtc)) ==
   len(weights.xvg)` via MDAnalysis in `py3` — proof case: lig8 (50,008 ≠ nominal).
2. **Weight normalization**: `sum(weights) ≈ 1.0` (tol 1e-6); asserted by the loader.
3. **Probe selection smoke test**: `sdf_receptors.py`-convention selection returns
   sensible probe molecule sets per lig (count + composition eyeballed vs v1.pdb).
4. **PBC / rotated-fit handling**: small frame-slice run through the grid builder BEFORE
   full ingestion; memory guard + log-under-output-dir per the user's conventions.
5. **No hardcoded counts**: every count/shape is data-derived (D-12); any constant that
   looks like a frame count is a bug.
6. **Read-only data discipline**: `tmp/LFS-hrex/` files are symlinks into LFS storage —
   never moved, renamed, modified, or deleted (also: never rm anything, anywhere —
   AGENTS.md).
