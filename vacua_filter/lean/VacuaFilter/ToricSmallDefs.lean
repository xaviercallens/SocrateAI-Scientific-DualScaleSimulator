/-
Vacua filter, Layer F -- DEFINITIONS for the survey of the generated fans (VF-J4d; frozen with the
statements).

`weakFano` is the Fano test with "≤ 0" replaced by "≤ 1": for every cone, the integer vector equal
to 1 on its rays is at most 1 on every ray. It is the combinatorial form of "the anticanonical
class is nef"; that reading is standard toric geometry, not proved here.
-/
import VacuaFilter.ToricFanoData

namespace VacuaFilter

def Base.weakFano (b : Base) : Bool :=
  b.cones.all fun c =>
    let u := b.facetNormal c
    allRange b.rays.length (fun i => decide (dot u (b.ray i) ≤ 1))

/-- Number of toric divisors of the admitted bases of a list whose generic fibre has the given type. -/
def countType (bs : List Base) (k : Kod) : Nat :=
  (((bs.filter fun b => b.admitted).flatMap Base.labels).filter fun x => x == k).length

end VacuaFilter
