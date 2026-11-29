/-
Vacua filter, Layer F -- DEFINITIONS for the intersection numbers of the toric bases (VF-J4b;
frozen with the statements).

For a smooth complete toric threefold with rays v_i and toric divisors D_i, the numbers
κ(i, j, k) = D_i·D_j·D_k are fixed by: symmetry; κ = 1 on a cone and 0 on any other triple of
distinct divisors; κ(i, i, j) = 0 when D_i and D_j do not meet; and the linear relations
Σ_i ⟨e, v_i⟩ D_i = 0. `interOK` checks exactly these on a given table, and that
c₁³ = Σ κ(i, j, k) is the stated value and c₁·c₂ = Σ_k Σ_{i<j} κ(i, j, k) is 24.

`eulerSVW` and `tadpoleSVW` are the values of the formula of Sethi–Vafa–Witten for an elliptic
fourfold with a section and a smooth Weierstrass model (literature, `LITERATURE_PINS.md` §5).
`noForcedCusp` is a necessary condition for that smoothness, read off the certified multiplicities;
that it is sufficient is not proved here.
-/
import VacuaFilter.ToricData

namespace VacuaFilter

structure Inter where
  kappa : List (List (List Int))
  c1cube : Int
  smooth : Bool
deriving Repr

def Inter.k (t : Inter) (i j k : Nat) : Int := ((t.kappa.getD i []).getD j []).getD k 0

def sumRange (n : Nat) (f : Nat → Int) : Int := (List.range n).foldl (fun acc i => acc + f i) 0

def allRange (n : Nat) (p : Nat → Bool) : Bool := (List.range n).all p

def interOK (b : Base) (t : Inter) : Bool :=
  let n := b.rays.length
  (t.kappa.length == n) && t.kappa.all (fun m => (m.length == n) && m.all fun r => r.length == n)
    && allRange n (fun i => allRange n fun j => allRange n fun k =>
          (t.k i j k == t.k j i k) && (t.k i j k == t.k i k j))
    && allRange n (fun i => allRange n fun j => allRange n fun k =>
          !(decide (i < j) && decide (j < k)) || (t.k i j k == (if b.cones.contains [i, j, k] then 1 else 0)))
    && allRange n (fun i => allRange n fun j =>
          !(decide (i < j) && !(b.walls.contains [i, j])) || ((t.k i i j == 0) && (t.k i j j == 0)))
    && allRange 3 (fun a => allRange n fun j => allRange n fun k =>
          sumRange n (fun i => comp (b.ray i) a * t.k i j k) == 0)
    && (sumRange n (fun i => sumRange n fun j => sumRange n fun k => t.k i j k) == t.c1cube)
    && (sumRange n (fun k => sumRange n fun j => sumRange n fun i => if i < j then t.k i j k else 0) == 24)

/-- No stratum on which generic (f, g) are forced to vanish to orders (≥ 1, ≥ 2). -/
def Base.noForcedCusp (b : Base) : Bool :=
  b.faces.all fun f => !(decide (1 ≤ f.multF) && decide (2 ≤ f.multG))

/-- χ = 12 (c₁c₂ + 30 c₁³) with c₁c₂ = 24. -/
def eulerSVW (c1cube : Int) : Int := 12 * (24 + 30 * c1cube)

/-- χ/24 = 12 + 15 c₁³. -/
def tadpoleSVW (c1cube : Int) : Int := 12 + 15 * c1cube

end VacuaFilter
