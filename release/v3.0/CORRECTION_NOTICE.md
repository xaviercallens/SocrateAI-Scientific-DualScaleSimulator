# Correction notice: manuscript v3.0 (2026-12-06) replaces all earlier versions

**Paper.** *Tiered Formal and Numerical Methods for T-Duality on K3 × T²: Kernel-Checked Lattice Facts, By-Construction Lean
Models, and Exploratory Simulations*, by Xavier Callens. Earlier titles: "Mechanized T-Duality and Frontier String Dynamics on
K3 × T² …" (first public version, 2026-09-10, Zenodo record 22683565) and "Tiered Formal and Numerical Methods for T-Duality
and Frontier String Dynamics on K3 × T² …" (2026-09-18 to 2026-09-21).

**Main point.** The first public version said that several physics results were formally verified in Lean 4, and that a
numerical pipeline formed a closed loop with Lean checks. Neither claim was supported by the repository, and both are
withdrawn. Version 3.0 sorts every remaining claim into one of four groups:
- kernel-checked (narrow, listed below);
- true by construction of hand-coded definitions;
- exploratory numerics, each with its source file and commit;
- design only.

The appendix of the manuscript lists all 44 corrections (C1–C44), each with its date, the original claim and the evidence.

## Withdrawn or corrected (summary; see the appendix for each item)

- **"Verified in Lean 4 with zero sorry and zero axioms" (C1, C2).** This was said of Buscher involutions, tadpole
  cancellation, Atiyah–Singer, the Swampland Distance Conjecture, Sen's conjecture and a c-theorem. Withdrawn. The repository's
  own Lean statements hold by construction of their definitions; they do not verify the physics their names refer to.
- **Inconsistent axioms (C16, C17, 2026-12-05).**
  - All five axioms of `proofs/BuscherRules.lean` imply `False`.
  - Three axioms of `proofs/LeanscratchDB/HoloAlg.lean` imply `False`.
  - Both files were removed from the build. The CI axiom audit now reports 15 libraries and 74 theorems, all depending only
    on `propext`, `Classical.choice` and `Quot.sound`; the earlier figure was 83 theorems, 5 failing (C18).
- **Computations that were not what they were called (C3, C4, C10, C12).**
  - The "Coleman–De Luccia instanton" is a flat-space Coleman bounce.
  - The integration never ran on rusty-SUNDIALS.
  - The O7⁻ assignment at the 16 Kummer points is withdrawn in favour of Tripathy–Trivedi.
  - The bounce values φ(0) = 2.05, R_c = 2.82 and S_E = 137.15 are withdrawn.
- **Performance and cost (C5, C14, C15, C20, C21).**
  - The speedups (1,520×, 7.1×) and cost reductions are withdrawn: no harness or log exists.
  - There are no in-loop Rust assertions, no SIMD, no socket IPC and no BDF integrator.
  - The two figures drawn from hand-written formulas are deleted.
- **Numbers (C6–C9, C13).**
  - min(y) = 0.289 is the value of a clamp, not a dynamical minimum.
  - |γ − 1| ≈ 2.48·10⁻⁶ was never computed.
  - The stationary point of the potential is τ = i/√12, not τ = i.
- **TDA Mapper statistics (C11, C23, C24, C41–C44).**
  - The earlier counts (187 nodes, 557 edges, cycle rank 376, "58 vortex cores") came from a run with a vortex-winding bug,
    fixed in commit `c2e82ea`.
  - They are replaced by a seeded re-run, pre-registered under the git tag `prereg-tda-mapper-rerun-v1`. Seed 0 gives 234
    nodes, 638 edges and cycle rank 412; five seeds were run.
  - Its cluster labels are thresholds, not defect identifications.
  - The earlier run was seeded and is reproducible (C44). An earlier correction that called it unseeded was itself wrong.

## What stands (kernel-checked, tier A)

These results are in the public LeanMaster library, release v2.2.0, and depend only on the standard axioms:
- the inversion of the generalized metric at B = 0 by the O(d,d;ℤ) T-duality generator;
- the involution property of factorized T-duality;
- the rank 22 and signature (3,19) of the K3 lattice;
- the arithmetic of the D3 tadpole budget;
- one rational identity among Mathieu-moonshine coefficients.

They concern the integer charge action. They do not cover the field-level Buscher rules, and a review of the statements
against their intended meaning is pending.

## Result files

The committed result JSON files of earlier runs are kept unchanged as archives. Their false or misleading flags (for example
`sundials_integrated: true`, `tadpole_cancellation_certified: true`) are listed with evidence in `DATA_ERRATA.md`.

---
Repository: https://github.com/xaviercallens/SocrateAI-Scientific-DualScaleSimulator · Generated-by: Claude (Opus 5.5),
2026-12-07, from the manuscript's correction appendix | Reviewed-by: Xavier (en attente)
