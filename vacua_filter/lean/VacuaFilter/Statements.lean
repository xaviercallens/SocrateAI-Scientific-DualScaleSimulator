/-
Vacua filter, Layer F -- FROZEN STATEMENTS.

This file holds statements only, as propositions. It is read-only to any agent: proofs live in
`Proofs.lean` and may not change a statement. Its sha256, and those of `Defs.lean` and `Data.lean`
on which it rests, are listed in `vacua_filter/FROZEN.json`; `vacua_filter/tools/check_frozen.py`
refuses a tree in which any of them has changed.

Status 2026-11-29: statements of VF-J1 (the K3 lattice) and VF-J2 (the Nikulin table and the
Borcea–Voisin numbers) written by the session's author. **Not yet reviewed by the owner.**

What a proof of these propositions certifies (tier A): the finite arithmetic stated, on the data of
`Data.lean`. What it does not certify: that the data describe K3 surfaces or Calabi–Yau threefolds.
That link is literature (tier L). In particular:
  * `k3_unimodular` states that the Gram matrix has an integer inverse; "unimodular" is that.
  * `k3_signature` states that an integer congruence P^T G P = diag(D), with P invertible over the
    rationals (P Q = m I, m ≠ 0), has 3 positive and 19 negative diagonal entries. That this number
    pair is the signature is Sylvester's law of inertia, which is not proved here.
  * `bv_enriques` records (11, 11) for the triple (10, 10, 0) as the value of the fixed-curve
    formula at N = N′ = 0. That this is the Hodge pair of the free quotient (K3 × T²)/ℤ₂ is printed
    in Ferrara–Harvey–Strominger–Vafa, arXiv:hep-th/9505162, section 2 (tier L).
-/
import VacuaFilter.Data

namespace VacuaFilter
namespace Stmt

/-! ### VF-J2: the Nikulin table and the Borcea–Voisin numbers -/

/-- The conditions as printed give exactly 75 triples. -/
def nikulin_count : Prop := table.length = 75

/-- 16 triples have δ = 0 and 59 have δ = 1. -/
def nikulin_delta : Prop :=
  (table.filter fun t => t.d == 0).length = 16 ∧ (table.filter fun t => t.d == 1).length = 59

/-- The enumeration made here equals the one made in Python (`tools/nikulin_table.py`). -/
def nikulin_matches_python : Prop := table = pythonTable

/-- Away from (10, 10, 0), the fixed-curve form equals h¹¹ = 5 + 3r − 2a, h²¹ = 65 − 3r − 2a. -/
def bv_hodge : Prop :=
  ∀ t ∈ table, t ≠ (⟨10, 10, 0⟩ : Triple) →
    h11 t = 5 + 3 * (t.r : Int) - 2 * (t.a : Int) ∧ h21 t = 65 - 3 * (t.r : Int) - 2 * (t.a : Int)

/-- At (10, 10, 0) the fixed-curve form gives (11, 11), where the (r, a) form would give (15, 15). -/
def bv_enriques : Prop :=
  h11 ⟨10, 10, 0⟩ = 11 ∧ h21 ⟨10, 10, 0⟩ = 11 ∧ (5 + 3 * 10 - 2 * 10 : Int) = 15 ∧ (65 - 3 * 10 - 2 * 10 : Int) = 15

/-- The Euler number 2(h¹¹ − h²¹) equals 12(r − 10) on all 75 triples. -/
def bv_euler : Prop := ∀ t ∈ table, 2 * (h11 t - h21 t) = 12 * ((t.r : Int) - 10)

/-- Both numbers are positive on all 75 triples. -/
def bv_positive : Prop := ∀ t ∈ table, 0 < h11 t ∧ 0 < h21 t

/-- Where the image of a triple under r ↦ 20 − r is in the table, it exchanges h¹¹ and h²¹. -/
def bv_mirror : Prop :=
  ∀ t ∈ table, mirror t ∈ table → h11 (mirror t) = h21 t ∧ h21 (mirror t) = h11 t

/-- Exactly 12 triples have no image under r ↦ 20 − r in the table. -/
def bv_mirror_missing : Prop := (table.filter fun t => !(table.contains (mirror t))).length = 12

/-! ### VF-J1: the K3 lattice 3U ⊕ 2E8(−1) -/

/-- The Gram matrix is 22 × 22 and symmetric. -/
def k3_shape : Prop := isSquare 22 k3Gram = true ∧ transpose k3Gram = k3Gram

/-- Even: every diagonal entry is even. -/
def k3_even : Prop := diagEven k3Gram = true

/-- Unimodular: the Gram matrix has an integer inverse. -/
def k3_unimodular : Prop := mul k3Gram k3Inverse = identity 22 ∧ mul k3Inverse k3Gram = identity 22

/-- A congruence diagonalisation with 3 positive and 19 negative entries. -/
def k3_signature : Prop :=
  mul (mul (transpose k3P) k3Gram) k3P = diagonal k3D
    ∧ mul k3P k3Q = scalar 22 k3m ∧ k3m ≠ 0
    ∧ k3D.length = 22
    ∧ (k3D.filter fun x => decide (0 < x)).length = 3
    ∧ (k3D.filter fun x => decide (x < 0)).length = 19

end Stmt
end VacuaFilter
