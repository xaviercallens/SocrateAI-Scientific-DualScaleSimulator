/-
Vacua filter, Layer F -- DEFINITIONS for the K3 × K3 flux rows (VF-J3; frozen with the statements).

Setting (tier L: Aspinwall–Kallosh, arXiv:hep-th/0506014; Braun–Kimura–Watari, arXiv:1401.5908).
Two attractive K3 surfaces with transcendental forms q_j = (a_j, b_j, c_j), Gram Q_j = ((2a, b), (b, 2c)),
D_j = 4ac − b² > 0. A flux is an integer 2 × 2 matrix N; G² = tr(Nᵀ Q₁ N Q₂); tadpole G²/2 ≤ 24.
With M = Q₁ N Q₂ and s² = D₁ D₂, the condition that G has no (2,0)⊗(2,0) part reads, after clearing
denominators, `type1 = 0` and `type2 = 0` below (derivation: `tools/k3k3_census.py`).

What a certified row means: the arithmetic conditions hold for the witness matrix. That such a
matrix is a supersymmetric flux on K3 × K3 is the cited literature, not proved here.
-/
import VacuaFilter.Defs

namespace VacuaFilter

/-- A binary form a x² + b x y + c y². -/
structure Form where
  a : Int
  b : Int
  c : Int
deriving DecidableEq, Repr

def Form.disc (q : Form) : Int := 4 * q.a * q.c - q.b * q.b

def Form.gram (q : Form) : Mat := [[2 * q.a, q.b], [q.b, 2 * q.c]]

/-- Positive definite and reduced: −a < b ≤ a ≤ c, and b ≥ 0 when a = c. -/
def Form.reduced (q : Form) : Bool :=
  decide (0 < q.a) && decide (q.a ≤ q.c) && decide (-q.a < q.b) && decide (q.b ≤ q.a)
    && (q.a != q.c || decide (0 ≤ q.b)) && decide (0 < q.disc)

/-- The reduced form of the conjugate class (a, −b, c). -/
def Form.conj (q : Form) : Form :=
  if q.b ≠ 0 ∧ q.b ≠ q.a ∧ q.a < q.c then ⟨q.a, -q.b, q.c⟩ else q

/-- Lexicographic order on (a, b, c). -/
def Form.le (p q : Form) : Bool :=
  decide (p.a < q.a) || (p.a == q.a && (decide (p.b < q.b) || (p.b == q.b && decide (p.c ≤ q.c))))

/-- (p₁, p₂) ≤ (q₁, q₂), lexicographically. -/
def pairLe (p1 p2 q1 q2 : Form) : Bool :=
  (p1 != q1 && p1.le q1) || (p1 == q1 && p2.le q2)

/-- A row: a flux value, a pair of forms, a witness matrix N, and s with s² = D₁ D₂. -/
structure FluxRow where
  flux : Nat
  q1 : Form
  q2 : Form
  n11 : Int
  n12 : Int
  n21 : Int
  n22 : Int
  s : Int
deriving DecidableEq, Repr

def entry (m : Mat) (i j : Nat) : Int := (m.getD i []).getD j 0

def FluxRow.N (r : FluxRow) : Mat := [[r.n11, r.n12], [r.n21, r.n22]]

/-- M = Q₁ N Q₂. -/
def FluxRow.M (r : FluxRow) : Mat := mul (mul r.q1.gram r.N) r.q2.gram

/-- G² = tr(Nᵀ Q₁ N Q₂). -/
def FluxRow.gSquared (r : FluxRow) : Int :=
  r.n11 * entry r.M 0 0 + r.n12 * entry r.M 0 1 + r.n21 * entry r.M 1 0 + r.n22 * entry r.M 1 1

def FluxRow.type1 (r : FluxRow) : Int :=
  4 * r.q1.c * r.q2.c * entry r.M 0 0 - 2 * r.q1.c * r.q2.b * entry r.M 0 1
    - 2 * r.q2.c * r.q1.b * entry r.M 1 0 + (r.q1.b * r.q2.b - r.s) * entry r.M 1 1

def FluxRow.type2 (r : FluxRow) : Int :=
  (2 * r.q2.c * entry r.M 1 0 - r.q2.b * entry r.M 1 1) * r.q1.disc
    + (2 * r.q1.c * entry r.M 0 1 - r.q1.b * entry r.M 1 1) * r.s

/-- The certificate of a row. -/
def FluxRow.ok (r : FluxRow) : Bool :=
  r.q1.reduced && r.q2.reduced
    && decide (0 ≤ r.s) && (r.q1.disc * r.q2.disc == r.s * r.s)
    && (r.N != [[0, 0], [0, 0]])
    && (r.gSquared == 2 * (r.flux : Int)) && decide (0 < r.flux) && decide (r.flux ≤ 24)
    && (r.type1 == 0) && (r.type2 == 0)

/-- The pair is written in its canonical form: ordered, and minimal under simultaneous conjugation. -/
def FluxRow.canonical (r : FluxRow) : Bool :=
  let c1 := r.q1.conj
  let c2 := r.q2.conj
  let lo := if c1.le c2 then c1 else c2
  let hi := if c1.le c2 then c2 else c1
  r.q1.le r.q2 && pairLe r.q1 r.q2 lo hi

def FluxRow.key (r : FluxRow) : Nat × Form × Form := (r.flux, r.q1, r.q2)

end VacuaFilter
