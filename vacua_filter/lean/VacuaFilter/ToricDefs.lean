/-
Vacua filter, Layer F -- DEFINITIONS for family VF-E4 (VF-J4; frozen with the statements).

A generic elliptic fibration y² = x³ + f x + g over a smooth complete toric threefold, f a section
of −4K, g of −6K. The rules encoded here are those of the literature pinned in
`LITERATURE_PINS.md` §5; nothing in this file proves them.

  * monomials of f (g): lattice points m with ⟨m, v⟩ ≥ −4 (−6) for every ray v;
  * multiplicity of a monomial along a stratum S: the sum over its rays of ⟨m, v⟩ + 4 (+ 6);
  * a `Face` carries, for one stratum, the multiplicities of generic f and g, a witness monomial
    for each (upper bound) and integers μ, l with μ·Σ_{i∈S} v_i = Σ_j l_j v_j, l ≥ 0 (lower bound);
  * a `Resid` concerns a divisor on which (f, g) vanish to orders (≥4, 5) or (3, ≥6): the leading
    coefficient of g (resp. f) there. Two distinct leading monomials: it vanishes on a curve, where
    the orders reach (4, 6). One only: six one-sided bounds prove it is the only one.

Fan: `fanOK` checks that every cone has determinant ±1, every wall lies in exactly two cones on
opposite sides, and the vector `w` lies in exactly one cone and on no wall. That these facts imply
a complete fan without overlap is an argument made outside Lean.
-/
import VacuaFilter.Defs

namespace VacuaFilter

/-- Kodaira type of the generic fibre over a divisor, from the orders of f and g alone. -/
inductive Kod where
  | I0 | II | III | IV | I0s | IVs | IIIs | IIs | nonMinimal
deriving DecidableEq, Repr

def kodaira (a b : Int) : Kod :=
  if 4 ≤ a ∧ 6 ≤ b then .nonMinimal
  else if a = 0 ∨ b = 0 then .I0
  else if b = 1 then .II
  else if a = 1 then .III
  else if b = 2 then .IV
  else if a = 2 ∨ b = 3 then .I0s
  else if b = 4 then .IVs
  else if a = 3 then .IIIs
  else .IIs

structure Face where
  S : List Nat
  multF : Int
  multG : Int
  mF : List Int
  mG : List Int
  mu : Int
  l : List Int
deriving DecidableEq, Repr

structure Dir where
  mu : Int
  l : List Int
  t : Int
deriving DecidableEq, Repr

structure Resid where
  i : Nat
  n : Int
  m0 : List Int
  m1 : List Int
  unique : Bool
  dirs : List Dir
deriving DecidableEq, Repr

structure Base where
  name : String
  rays : List (List Int)
  cones : List (List Nat)
  w : List Int
  admitted : Bool
  faces : List Face
  resid : List Resid
deriving Repr

def comp (v : List Int) (k : Nat) : Int := v.getD k 0

def idx (c : List Nat) (k : Nat) : Nat := c.getD k 0

def det3 (a b c : List Int) : Int :=
  comp a 0 * (comp b 1 * comp c 2 - comp b 2 * comp c 1)
    - comp a 1 * (comp b 0 * comp c 2 - comp b 2 * comp c 0)
    + comp a 2 * (comp b 0 * comp c 1 - comp b 1 * comp c 0)

def vadd (u v : List Int) : List Int := List.zipWith (· + ·) u v

def vscale (k : Int) (v : List Int) : List Int := v.map fun x => k * x

def unitVec (k : Nat) (s : Int) : List Int := (List.range 3).map fun a => if a = k then s else 0

def Base.ray (b : Base) (i : Nat) : List Int := b.rays.getD i [0, 0, 0]

def Base.vsum (b : Base) (S : List Nat) : List Int := S.foldl (fun acc i => vadd acc (b.ray i)) [0, 0, 0]

/-- Σ_j l_j v_j. -/
def Base.comb (b : Base) (l : List Int) : List Int := (List.zipWith vscale l b.rays).foldl vadd [0, 0, 0]

/-! ### The fan -/

def Base.coneDet (b : Base) (c : List Nat) : Int :=
  det3 (b.ray (idx c 0)) (b.ray (idx c 1)) (b.ray (idx c 2))

def wallsOf (c : List Nat) : List (List Nat) :=
  [[idx c 0, idx c 1], [idx c 0, idx c 2], [idx c 1, idx c 2]]

def Base.walls (b : Base) : List (List Nat) := (b.cones.flatMap wallsOf).eraseDups

def thirdRay (c wl : List Nat) : Nat := (c.filter fun i => !wl.contains i).headD 0

def Base.wallOK (b : Base) (wl : List Nat) : Bool :=
  let cs := b.cones.filter fun c => wl.all fun i => c.contains i
  let va := b.ray (idx wl 0)
  let vb := b.ray (idx wl 1)
  (cs.length == 2)
    && decide (det3 va vb (b.ray (thirdRay (cs.getD 0 []) wl)) * det3 va vb (b.ray (thirdRay (cs.getD 1 []) wl)) < 0)

/-- Coefficients of `w` on the rays of a cone (the cone has determinant ±1). -/
def Base.cramer (b : Base) (c : List Nat) : List Int :=
  let va := b.ray (idx c 0)
  let vb := b.ray (idx c 1)
  let vc := b.ray (idx c 2)
  let d := det3 va vb vc
  [det3 b.w vb vc * d, det3 va b.w vc * d, det3 va vb b.w * d]

def Base.fanOK (b : Base) : Bool :=
  b.rays.all (fun v => v.length == 3) && (b.w.length == 3)
    && b.cones.all (fun c => (c.length == 3) && decide (idx c 0 < idx c 1) && decide (idx c 1 < idx c 2)
          && decide (idx c 2 < b.rays.length))
    && b.cones.all (fun c => b.coneDet c == 1 || b.coneDet c == -1)
    && b.walls.all b.wallOK
    && b.cones.all (fun c => (b.cramer c).all fun x => x != 0)
    && ((b.cones.filter fun c => (b.cramer c).all fun x => decide (0 < x)).length == 1)

/-! ### Multiplicities on the strata -/

def Base.inPoly (b : Base) (n : Int) (m : List Int) : Bool :=
  (m.length == 3) && b.rays.all fun v => decide (-n ≤ dot m v)

def Base.mult (b : Base) (S : List Nat) (n : Int) (m : List Int) : Int :=
  S.foldl (fun acc i => acc + dot m (b.ray i) + n) 0

def Base.faceOK (b : Base) (f : Face) : Bool :=
  let k : Int := (f.S.length : Int)
  let L : Int := f.l.foldl (· + ·) 0
  b.inPoly 4 f.mF && (b.mult f.S 4 f.mF == f.multF)
    && b.inPoly 6 f.mG && (b.mult f.S 6 f.mG == f.multG)
    && decide (0 < f.mu) && (f.l.length == b.rays.length) && f.l.all (fun x => decide (0 ≤ x))
    && (vscale f.mu (b.vsum f.S) == b.comb f.l)
    && decide (f.mu * (f.multF - 4 * k - 1) < -(4 * L))
    && decide (f.mu * (f.multG - 6 * k - 1) < -(6 * L))

/-- Every ray, every wall and every cone. -/
def Base.strata (b : Base) : List (List Nat) :=
  (List.range b.rays.length).map (fun i => [i]) ++ b.walls ++ b.cones

def Base.facesComplete (b : Base) : Bool :=
  b.strata.all (fun S => b.faces.any fun f => f.S == S) && b.faces.all (fun f => b.strata.contains f.S)

def Base.orders (b : Base) (i : Nat) : Int × Int :=
  match b.faces.find? fun f => f.S == [i] with
  | some f => (f.multF, f.multG)
  | none => (0, 0)

/-! ### Curves inside a divisor -/

/-- 6 if the leading coefficient of g has to be examined on the divisor, 4 for f, 0 if neither. -/
def Base.needs (b : Base) (i : Nat) : Int :=
  let o := b.orders i
  if 4 ≤ o.1 ∧ o.2 = 5 then 6 else if o.1 = 3 ∧ 6 ≤ o.2 then 4 else 0

/-- On the slice {⟨m, v_j⟩ ≥ −n, ⟨m, v_i⟩ = −1}: s·m_k ≥ s·(m0)_k. -/
def Base.dirOK (b : Base) (r : Resid) (d : Dir) (k : Nat) (s : Int) : Bool :=
  let L : Int := d.l.foldl (· + ·) 0
  decide (0 < d.mu) && (d.l.length == b.rays.length) && d.l.all (fun x => decide (0 ≤ x))
    && (d.l.getD r.i 1 == 0)
    && (vscale d.mu (unitVec k s) == vadd (b.comb d.l) (vscale d.t (b.ray r.i)))
    && decide (d.mu * (s * comp r.m0 k - 1) < -(r.n * L) - d.t)

def Base.residOK (b : Base) (r : Resid) : Bool :=
  (b.needs r.i == r.n) && (r.n == 4 || r.n == 6)
    && b.inPoly r.n r.m0 && (dot r.m0 (b.ray r.i) == -1)
    && (if r.unique then
          (r.dirs.length == 6)
            && b.dirOK r (r.dirs.getD 0 ⟨0, [], 0⟩) 0 1 && b.dirOK r (r.dirs.getD 1 ⟨0, [], 0⟩) 0 (-1)
            && b.dirOK r (r.dirs.getD 2 ⟨0, [], 0⟩) 1 1 && b.dirOK r (r.dirs.getD 3 ⟨0, [], 0⟩) 1 (-1)
            && b.dirOK r (r.dirs.getD 4 ⟨0, [], 0⟩) 2 1 && b.dirOK r (r.dirs.getD 5 ⟨0, [], 0⟩) 2 (-1)
        else
          b.inPoly r.n r.m1 && (dot r.m1 (b.ray r.i) == -1) && (r.m1 != r.m0))

/-- One entry for each divisor that needs one, none for the others. -/
def Base.residComplete (b : Base) : Bool :=
  (List.range b.rays.length).all fun i =>
    (b.resid.filter fun r => r.i == i).length == (if b.needs i == 0 then 0 else 1)

/-! ### Verdict -/

def Face.nonMinimal (f : Face) : Bool :=
  if f.S.length == 3 then decide (8 ≤ f.multF) && decide (12 ≤ f.multG)
  else decide (4 ≤ f.multF) && decide (6 ≤ f.multG)

def Base.minimal (b : Base) : Bool :=
  b.faces.all (fun f => !f.nonMinimal) && b.resid.all (fun r => r.unique)

def Base.labels (b : Base) : List Kod :=
  (List.range b.rays.length).map fun i => kodaira (b.orders i).1 (b.orders i).2

end VacuaFilter
