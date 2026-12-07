---
license: apache-2.0
tags:
  - string-theory
  - t-duality
  - k3-surface
  - lean4
  - topological-data-analysis
  - reproducibility
  - correction
---

# Tiered Formal and Numerical Methods for T-Duality on K3 × T²
## Kernel-Checked Lattice Facts, By-Construction Lean Models, and Exploratory Simulations

**Author:** Xavier Callens (SocrateAI Lab | SymbioticFactory Research)
**Version:** 3.0 (2026-12-06), 24 pages. **Code:** [xaviercallens/SocrateAI-Scientific-DualScaleSimulator](https://github.com/xaviercallens/SocrateAI-Scientific-DualScaleSimulator)

> **Correction notice.** This repository used to hold the first version of the manuscript (2026-09-10), titled "Mechanized
> T-Duality and Frontier String Dynamics on K3 × T² … Lean 4 Certification". That version said that several physics results
> were verified in Lean 4 "with zero sorry and zero axioms", that a numerical pipeline formed a closed loop with Lean checks,
> and that the solver had measured speedups and cost reductions. These claims are **withdrawn**. The earlier files remain in
> this repository's history. Read [`CORRECTION_NOTICE.md`](./CORRECTION_NOTICE.md) and the manuscript's appendix (C1–C44).

## What the manuscript establishes, by evidence tier

- **Kernel-checked (tier A).** These results are in the public LeanMaster library (release v2.2.0, standard axioms only):
  - the inversion of the generalized metric at B = 0 by the O(d,d;ℤ) T-duality generator;
  - the involution of factorized T-duality;
  - the rank 22 and signature (3,19) of the K3 lattice;
  - the D3 tadpole arithmetic;
  - one rational identity among Mathieu-moonshine coefficients.

  They do not cover the field-level Buscher rules.
- **By construction (tiers B/C).** The repository's own Lean files compile with standard axioms only (74 theorems in 15
  libraries). Their physical statements, however, hold by construction of hand-coded definitions.
- **Exploratory numerics (tier X).** Each comes with its source file and commit:
  - moduli flow;
  - a dimensionless Symmetron problem;
  - a geodesic mass gap;
  - tachyon roll-down;
  - a flat-space Coleman bounce (not Coleman–De Luccia);
  - a seeded, pre-registered Langevin + TDA Mapper re-run. Seed 0 gives 234 nodes, 638 edges and cycle rank 412; five
    seeds were run. Its cluster labels are thresholds, not defect identifications.
- **Design only.** Lean–integrator coupling, dual-frame co-simulation and serverless execution. No benchmark or cost figure
  is claimed.

## Files

| file | content |
|---|---|
| `T_duality_Alone.pdf`, `T_duality_Alone.tex`, `figures/` | manuscript v3.0, with its source and figures |
| `CORRECTION_NOTICE.md` | what changed since the first version, and what stands |
| `DATA_ERRATA.md` | false or misleading flags in older result files |
| `tda_mapper_rerun_v1.tar.gz` | the pre-registered Mapper re-run: pre-registration, script, five seeds, determinism and provenance checks |
| `LICENSE` | Apache License 2.0 |
| `MANIFEST_SHA256.txt` | SHA-256 of every file, with the source commit |

The Zenodo record (concept DOI [10.5281/zenodo.22683564](https://doi.org/10.5281/zenodo.22683564), all versions) also carries a full source snapshot.
