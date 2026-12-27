# Publication and framing rules (rewritten 2026-12-07 for manuscript v3.0)

These rules govern all writing about the manuscript `papers/T-dulaity alone/T_duality_Alone.tex`: revisions, cover
letters, abstracts, referee replies and talks. The earlier version of this file told agents to emphasize speedups, cost
reductions, nanosecond in-loop assertions and a closed verification loop. The manuscript withdrew all of these. Do not
reuse them.

## 1. Positioning
- Present the work as v3.0 does: a tiered report of what a Lean 4 + simulation project on K3 × T² has and has not
  established.
- Lead with the separation of evidence tiers, not with performance or with physics claims.
- Tier A is kernel-checked in LeanMaster v2.2.0. It covers the integer O(d,d;ℤ) action on the generalized metric at
  B = 0, the involution of factorized T-duality, K3 lattice rank and signature, D3 tadpole arithmetic and one moonshine
  identity. It does **not** cover field-level Buscher rules. A statement review is pending.
- The repository's own Lean files compile with standard axioms only, but their physical statements hold by construction.
  Say so wherever they are cited.

## 2. Numbers
- Each number cited must come with its source file and commit, as in the manuscript, and must be tier X unless stated
  otherwise.
- The TDA Mapper statistics are those of the pre-registered re-run (`experiments/tda_mapper_rerun_v1/`, seed 0: 234
  nodes, 638 edges, cycle rank 412; five seeds). The 186/528, 187/557 and 170/480 sets are superseded (see
  `DATA_ERRATA.md`).
- No speedup, latency, cost or benchmark figure exists. Do not write one.

## 3. Double field theory and topological T-duality
- The duality "locks", the section condition, dual-frame co-simulation and non-geometric flux handling are **design
  only**. No code implements them (manuscript, section "Design").
- Formalizing topological T-duality from first principles would need the Gysin sequence, Courant algebroids and twisted
  K-theory. None of these is formalized here.

## 4. Phenomenology and Swampland
- The Langevin model is a toy. "AttractorVacuum / DomainWall / CosmicString" are threshold labels.
- Embeddings into D-branes, D1-strings or orientifolds are not worked out. Any such sentence needs an explicit
  conjecture marker.
- The geodesic mass-gap, Symmetron, tachyon and flat-space bounce runs are exploratory. The Symmetron run is
  dimensionless and says nothing about the Cassini bound. The bounce is not Coleman–De Luccia. No c-theorem is derived.

## 5. Venues
- The manuscript claims no new physical result. Its natural readership is computational physics and formal methods.
- The cover letters in `papers/T-dulaity alone/submission/` (rewritten 2026-12-07) are the reference wording.
- Choosing a venue is the author's decision.
