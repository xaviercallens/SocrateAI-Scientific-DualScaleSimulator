/-
Vacua filter, Layer F -- DEFINITIONS for the gauge algebra forced on a toric divisor (VF-J7; frozen with the statements).

A generic Weierstrass model over a toric base; on the toric divisor D_i the orders (a, b) of f, g are the certified ones (`Base.orders`,
VF-J4). The algebra is read from the Kodaira type and, for IV, I0* and IV*, from the leading coefficients (LITERATURE_PINS.md section 7:
Morrison-Taylor 1412.6112v4, Grassi-Morrison 1109.0042v2, Anderson-Taylor 1405.2074v4 section 9). `Base.gaugeRule` is the pinned table,
read for generic coefficients:
  IV: su3 iff the leading coefficient of g (monomials with <m, v_i> = b - 6) is a single monomial whose order <m, v_j> + 6 along every
      curve D_i D_j (j adjacent to i) is even, else su2; IV*: e6 or f4 by the same test;
  I0* (2, 3): so8 iff f2 and g3 are single monomials with 3 ord_j(f2) = 2 ord_j(g3) for every adjacent j, else g2;
  I0* (2, >= 4): so8 iff f2 is a single monomial with every ord_j even, else so7;
  I0* (>= 3, 3): so8 iff g3 is a single monomial with every ord_j divisible by 3, else g2;
  III su2, III* e7, II* e8; I0 and II none.
A `Lead` concerns one leading coefficient, the monomials m with <m, v_j> >= -n for every j and <m, v_i> = c. It carries either two
distinct such monomials (the coefficient is not a single monomial) or one monomial m0 and six one-sided bounds s m_k >= s (m0)_k (it is
the only one): mu s e_k = sum_{j != i} l_j v_j + t v_i with mu > 0, l >= 0, and mu (s (m0)_k - 1) < -n sum l + t c.
NOT proved here ([D] in the pins): that a generic section with two or more monomials is not a square or a cube; the evenness, cube and
proportionality tests on the adjacent curves; that Anderson-Taylor's reading applies beyond P^1-bundles. The table itself is tier L.
-/
import VacuaFilter.ToricInterDefs

namespace VacuaFilter

inductive Alg where
  | none | su2 | su3 | g2 | so7 | so8 | f4 | e6 | e7 | e8
deriving DecidableEq, Repr

structure Lead where
  n : Int
  c : Int
  m0 : List Int
  m1 : List Int
  unique : Bool
  dirs : List Dir
deriving DecidableEq, Repr

structure GDiv where
  i : Nat
  alg : Alg
  leads : List Lead
deriving DecidableEq, Repr

/-- On the slice {<m, v_j> >= -n, <m, v_i> = c}: s m_k >= s (m0)_k. -/
def Base.sliceDirOK (b : Base) (i : Nat) (L : Lead) (d : Dir) (k : Nat) (s : Int) : Bool :=
  let S : Int := d.l.foldl (· + ·) 0
  decide (0 < d.mu) && (d.l.length == b.rays.length) && d.l.all (fun x => decide (0 ≤ x))
    && (d.l.getD i 1 == 0)
    && (vscale d.mu (unitVec k s) == vadd (b.comb d.l) (vscale d.t (b.ray i)))
    && decide (d.mu * (s * comp L.m0 k - 1) < -(L.n * S) + d.t * L.c)

def noDir : Dir := ⟨0, [], 0⟩

/-- The certificate is about the coefficient (n, c) the rule asks for, and it is valid. -/
def Base.leadOK (b : Base) (i : Nat) (n c : Int) (L : Lead) : Bool :=
  (L.n == n) && (L.c == c) && b.inPoly n L.m0 && (dot L.m0 (b.ray i) == c)
    && (if L.unique then
          (L.dirs.length == 6)
            && b.sliceDirOK i L (L.dirs.getD 0 noDir) 0 1 && b.sliceDirOK i L (L.dirs.getD 1 noDir) 0 (-1)
            && b.sliceDirOK i L (L.dirs.getD 2 noDir) 1 1 && b.sliceDirOK i L (L.dirs.getD 3 noDir) 1 (-1)
            && b.sliceDirOK i L (L.dirs.getD 4 noDir) 2 1 && b.sliceDirOK i L (L.dirs.getD 5 noDir) 2 (-1)
        else
          b.inPoly n L.m1 && (dot L.m1 (b.ray i) == c) && (L.m1 != L.m0))

/-- The rays j != i that share a cone with ray i (the curves D_i D_j). -/
def Base.adj (b : Base) (i : Nat) : List Nat :=
  (List.range b.rays.length).filter fun j => (j != i) && b.cones.any fun c => c.contains i && c.contains j

/-- Orders of a monomial of f (n = 4) or g (n = 6) along the curves D_i D_j. -/
def Base.ordsAlong (b : Base) (i : Nat) (n : Int) (m : List Int) : List Int :=
  (b.adj i).map fun j => dot m (b.ray j) + n

def noLead : Lead := ⟨0, 0, [], [], false, []⟩

/-- The algebra on D_i given certificates for the leading coefficients it needs; `none` (the option) if they are missing or invalid. -/
def Base.gaugeRule (b : Base) (i : Nat) (ls : List Lead) : Option Alg :=
  let fa := (b.orders i).1
  let gb := (b.orders i).2
  let L0 := ls.getD 0 noLead
  let L1 := ls.getD 1 noLead
  match kodaira fa gb with
  | .I0 => if ls.isEmpty then some .none else none
  | .II => if ls.isEmpty then some .none else none
  | .III => if ls.isEmpty then some .su2 else none
  | .IIIs => if ls.isEmpty then some .e7 else none
  | .IIs => if ls.isEmpty then some .e8 else none
  | .nonMinimal => none
  | .IV =>
      if ls.length == 1 && b.leadOK i 6 (gb - 6) L0 then
        some (if L0.unique && (b.ordsAlong i 6 L0.m0).all (fun o => o % 2 == 0) then .su3 else .su2)
      else none
  | .IVs =>
      if ls.length == 1 && b.leadOK i 6 (gb - 6) L0 then
        some (if L0.unique && (b.ordsAlong i 6 L0.m0).all (fun o => o % 2 == 0) then .e6 else .f4)
      else none
  | .I0s =>
      if fa = 2 ∧ gb = 3 then
        if ls.length == 2 && b.leadOK i 4 (-2) L0 && b.leadOK i 6 (-3) L1 then
          some (if L0.unique && L1.unique
                  && (List.zipWith (fun p q => 3 * p == 2 * q) (b.ordsAlong i 4 L0.m0) (b.ordsAlong i 6 L1.m0)).all id
                then .so8 else .g2)
        else none
      else if fa = 2 then
        if ls.length == 1 && b.leadOK i 4 (-2) L0 then
          some (if L0.unique && (b.ordsAlong i 4 L0.m0).all (fun o => o % 2 == 0) then .so8 else .so7)
        else none
      else
        if ls.length == 1 && b.leadOK i 6 (-3) L0 then
          some (if L0.unique && (b.ordsAlong i 6 L0.m0).all (fun o => o % 3 == 0) then .so8 else .g2)
        else none

/-- One entry for every divisor whose algebra is not `none`, none for the others; each entry's algebra is the rule's. -/
def Base.gaugeOK (b : Base) (gs : List GDiv) : Bool :=
  gs.all (fun g => decide (g.i < b.rays.length))
    && (List.range b.rays.length).all fun i =>
      match gs.filter (fun g => g.i == i) with
      | [] => b.gaugeRule i [] == some .none
      | [g] => (g.alg != .none) && (b.gaugeRule i g.leads == some g.alg)
      | _ => false

/-- Divisors carrying algebra `a` on the admitted fans of a list. -/
def algCount (a : Alg) (l : List (Base × List GDiv)) : Nat :=
  (l.map fun p => if p.1.admitted then (p.2.filter fun g => g.alg == a).length else 0).sum

def allAlgs : List Alg := [.su2, .su3, .g2, .so7, .so8, .f4, .e6, .e7, .e8]

/-- The counts in the order su2, su3, g2, so7, so8, f4, e6, e7, e8. -/
def algCounts (l : List (Base × List GDiv)) : List Nat := allAlgs.map fun a => algCount a l

def admCount (l : List (Base × List GDiv)) : Nat := (l.filter fun p => p.1.admitted).length

end VacuaFilter
