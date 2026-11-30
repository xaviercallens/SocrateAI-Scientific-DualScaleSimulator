/-
Vacua filter, Layer F -- DEFINITIONS for the cut certificates (VF-J4e; frozen with the statements).

A lower bound ⟨m, t⟩ ≥ b for every lattice point m of the monomial polytope {⟨m, v_j⟩ ≥ −n} is proved
by a chain of Chvátal–Gomory steps. Constraints, in order: the rays (u_j = v_j, b_j = −n), then the
cuts. A step (t, b, μ, l) is valid against the constraints before it when μ > 0, l ≥ 0 has one entry per
constraint, Σ l_j u_j = μ t and μ (b − 1) < Σ l_j b_j: then μ⟨m, t⟩ ≥ Σ l_j b_j > μ (b − 1) and, as
⟨m, t⟩ is an integer, ⟨m, t⟩ ≥ b. The rest of a `BaseT` reuses the earlier definitions: `core` is a
`Base` whose faces carry the multiplicities and witness monomials (their own μ, l are unused and set
to 0, []), and `lowF`, `lowG` carry, for each face in the same order, the step with t = Σ_{i∈S} v_i
and b = multiplicity − n |S| against ALL constraints (rays and every cut).
That the integer-point argument is a proof of the lower bound is a mathematical fact, not proved here.
-/
import VacuaFilter.ToricSmallDefs

namespace VacuaFilter

structure Cut where
  t : List Int
  b : Int
  mu : Int
  l : List Int
deriving DecidableEq, Repr

structure Low where
  mu : Int
  l : List Int
deriving DecidableEq, Repr

structure BaseT where
  core : Base
  cutsF : List Cut
  cutsG : List Cut
  lowF : List Low
  lowG : List Low
deriving Repr

abbrev Cons := List (List Int × Int)

def combC (cs : Cons) (l : List Int) : List Int :=
  (List.zipWith (fun x c => vscale x c.1) l cs).foldl vadd [0, 0, 0]

def sumLB (cs : Cons) (l : List Int) : Int :=
  (List.zipWith (fun x c => x * c.2) l cs).foldl (· + ·) 0

def stepOK (cs : Cons) (t : List Int) (b mu : Int) (l : List Int) : Bool :=
  (t.length == 3) && decide (0 < mu) && (l.length == cs.length) && l.all (fun x => decide (0 ≤ x))
    && (combC cs l == vscale mu t) && decide (mu * (b - 1) < sumLB cs l)

def cutsGo (cs : Cons) : List Cut → Bool
  | [] => true
  | c :: rest => stepOK cs c.t c.b c.mu c.l && cutsGo (cs ++ [(c.t, c.b)]) rest

def Base.cons0 (b : Base) (n : Int) : Cons := b.rays.map fun v => (v, -n)

def Base.consAll (b : Base) (n : Int) (cuts : List Cut) : Cons := b.cons0 n ++ cuts.map fun c => (c.t, c.b)

def Base.faceTOK (b : Base) (cutsF cutsG : List Cut) (f : Face) (lf lg : Low) : Bool :=
  let k : Int := (f.S.length : Int)
  b.inPoly 4 f.mF && (b.mult f.S 4 f.mF == f.multF) && b.inPoly 6 f.mG && (b.mult f.S 6 f.mG == f.multG)
    && stepOK (b.consAll 4 cutsF) (b.vsum f.S) (f.multF - 4 * k) lf.mu lf.l
    && stepOK (b.consAll 6 cutsG) (b.vsum f.S) (f.multG - 6 * k) lg.mu lg.l

def BaseT.ok (x : BaseT) : Bool :=
  let b := x.core
  b.fanOK && b.facesComplete
    && cutsGo (b.cons0 4) x.cutsF && cutsGo (b.cons0 6) x.cutsG
    && (x.lowF.length == b.faces.length) && (x.lowG.length == b.faces.length)
    && (b.faces.zip (x.lowF.zip x.lowG)).all (fun p => b.faceTOK x.cutsF x.cutsG p.1 p.2.1 p.2.2)
    && b.residComplete && b.resid.all b.residOK
    && (b.admitted == b.minimal)

end VacuaFilter
