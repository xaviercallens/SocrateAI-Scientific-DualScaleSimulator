/-
Vacua filter, Layer F -- DEFINITIONS (frozen with the statements).

Core Lean only: no Mathlib, no other dependency. Everything here is a computable function on
natural numbers, integers and lists, so that every statement of `Statements.lean` is decidable and
is checked by the kernel.

What these definitions are, and are not. They encode finite, discrete data. That a triple (r, a, δ)
satisfying `isNikulin` is realised by a K3 surface with a non-symplectic involution, and that the
numbers `h11`, `h21` are Hodge numbers of a Borcea–Voisin threefold, is the content of theorems of
Nikulin, Voisin and Borcea (tier L, `LITERATURE_PINS.md`); nothing here proves it.
-/

namespace VacuaFilter

/-- A triple (r, a, δ). -/
structure Triple where
  r : Nat
  a : Nat
  d : Nat
deriving DecidableEq, Repr

/-- Conditions 1)–7) for the existence of an even 2-elementary lattice with invariants
(t₊, t₋, a, δ), as printed in Alexeev–Nikulin, arXiv:math/0406536, Theorem 9.9.
`s8`, `s4` are t₊ − t₋ modulo 8 and 4, computed in ℕ (−t₋ ≡ 7 t₋ mod 8, ≡ 3 t₋ mod 4). -/
def latticeExists (tp tm a d : Nat) : Bool :=
  let s8 := (tp + 7 * tm) % 8
  let s4 := (tp + 3 * tm) % 4
  decide (a ≤ tp + tm)
    && ((tp + tm + a) % 2 == 0)
    && (d != 0 || s4 == 0)
    && (a != 0 || (d == 0 && s8 == 0))
    && (a != 1 || (s8 == 1 || s8 == 7))
    && (!(a == 2 && s8 == 4) || d == 0)
    && (!(d == 0 && a == tp + tm) || s8 == 0)

/-- The triple is in Nikulin's list: both (1, r−1, a, δ) and (2, 20−r, a, δ) satisfy 1)–7). -/
def isNikulin (t : Triple) : Bool :=
  decide (1 ≤ t.r) && decide (t.r ≤ 20) && decide (t.d ≤ 1)
    && latticeExists 1 (t.r - 1) t.a t.d && latticeExists 2 (20 - t.r) t.a t.d

/-- All (r, a, δ) with r ≤ 20, a ≤ 22, δ ≤ 1, in lexicographic order. -/
def candidates : List Triple :=
  (List.range 21).flatMap fun r =>
    (List.range 23).flatMap fun a =>
      (List.range 2).map fun d => (⟨r, a, d⟩ : Triple)

/-- Nikulin's list, enumerated here from the conditions. -/
def table : List Triple := candidates.filter isNikulin

/-- (N, N′): the number of fixed curves and the sum of their genera
(Artebani–Sarti–Taki, arXiv:0903.3481, Theorem 3.1). -/
def fixedLocus (t : Triple) : Nat × Nat :=
  if t = (⟨10, 10, 0⟩ : Triple) then (0, 0)
  else if t = (⟨10, 8, 0⟩ : Triple) then (2, 2)
  else ((t.r - t.a) / 2 + 1, (22 - t.r - t.a) / 2)

/-- h¹¹ = 11 + 5N − N′ (Cattaneo–Garbagnati, arXiv:1312.3481, Proposition 4.1). -/
def h11 (t : Triple) : Int := 11 + 5 * ((fixedLocus t).1 : Int) - ((fixedLocus t).2 : Int)

/-- h²¹ = 11 + 5N′ − N. -/
def h21 (t : Triple) : Int := 11 + 5 * ((fixedLocus t).2 : Int) - ((fixedLocus t).1 : Int)

/-- The image of a triple under r ↦ 20 − r. -/
def mirror (t : Triple) : Triple := ⟨20 - t.r, t.a, t.d⟩

/-! Integer matrices as lists of rows. -/

abbrev Mat := List (List Int)

def dot (u v : List Int) : Int := (List.zipWith (· * ·) u v).foldl (· + ·) 0

def column (m : Mat) (j : Nat) : List Int := m.map fun row => row.getD j 0

def transpose (m : Mat) : Mat := (List.range (m.headD []).length).map (column m)

def mul (a b : Mat) : Mat :=
  let bt := transpose b
  a.map fun row => bt.map fun c => dot row c

def scalar (n : Nat) (m : Int) : Mat :=
  (List.range n).map fun i => (List.range n).map fun j => if i = j then m else 0

def identity (n : Nat) : Mat := scalar n 1

def diagonal (d : List Int) : Mat :=
  (List.range d.length).map fun i => (List.range d.length).map fun j => if i = j then d.getD i 0 else 0

def isSquare (n : Nat) (m : Mat) : Bool := m.length == n && m.all fun row => row.length == n

def diagEven (m : Mat) : Bool := (List.range m.length).all fun i => (m.getD i []).getD i 1 % 2 == 0

end VacuaFilter
