/-
Vacua filter, Layer F -- DEFINITIONS for the intersection numbers of the 7- and 8-ray fans (VF-J6; frozen with the statements).

`InterS` is the sparse data of a table of triple intersection numbers D_i D_j D_k of a smooth complete toric threefold: c1^3, a flag,
`A i j` = D_i D_i D_j and `D i` = D_i D_i D_i. `InterS.k` reads the other entries off the cones of the fan (1 on a cone, 0 on any other
triple of distinct divisors; the cones are sorted triples); `InterS.toInter` is the full table, to which the frozen check `interOK` of
`ToricInterDefs.lean` applies unchanged. `Base.interRayOK` collects what is checked for one fan.
-/
import VacuaFilter.ToricRayDefs
import VacuaFilter.ToricInterDefs
import VacuaFilter.ToricFluxDefs

namespace VacuaFilter

structure InterS where
  c1cube : Int
  smooth : Bool
  A : List (List Int)
  D : List Int
deriving Repr

def InterS.k (s : InterS) (b : Base) (i j l : Nat) : Int :=
  if i = j then (if j = l then s.D.getD i 0 else (s.A.getD i []).getD l 0)
  else if i = l then (s.A.getD i []).getD j 0
  else if j = l then (s.A.getD j []).getD i 0
  else if b.cones.contains [min i (min j l), i + j + l - min i (min j l) - max i (max j l), max i (max j l)] then 1 else 0

def InterS.toInter (s : InterS) (b : Base) : Inter :=
  ⟨(List.range b.rays.length).map fun i => (List.range b.rays.length).map fun j => (List.range b.rays.length).map fun l => s.k b i j l,
    s.c1cube, s.smooth⟩

/-- For one fan and its sparse data: the frozen `interOK` on the full table; the flag equals `noForcedCusp`; when flagged, the D3 charge
12 + 15 c1^3 is positive; c2 - c1^2 is even against every toric divisor. -/
def Base.interRayOK (b : Base) (s : InterS) : Bool :=
  interOK b (s.toInter b) && (s.smooth == b.noForcedCusp) && (!s.smooth || decide (0 < tadpoleSVW s.c1cube))
    && (s.toInter b).c2c1Even b.rays.length

end VacuaFilter
