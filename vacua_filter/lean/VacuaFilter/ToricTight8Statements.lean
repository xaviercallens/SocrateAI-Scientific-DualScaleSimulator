/-
Vacua filter, Layer F -- FROZEN STATEMENTS on the 664 fans with 8 rays that the first oracle refused
(VF-J4e, completion).

Statements only; proofs are in `ToricTight8Proofs.lean`. This file and the generated
`ToricTight8Data.lean` are listed in `vacua_filter/FROZEN.json`; the definitions are those of
`ToricTightDefs.lean`.

Status 2026-11-30: written by the session's author. **Not yet reviewed by the owner.**

What a proof certifies (tier A): for each of the 664 listed fans, the fan checks; the multiplicity of
generic f and g on every stratum, with a witness monomial and a lower-bound proof by cuts (each cut and
each stratum step valid against the constraints before it); the examination of leading coefficients; the
verdict; and the counts stated.
What it does NOT certify:
  * that these are all the 8-ray fans the generator reaches that the first oracle refused: that list is
    the Python survey's, and the survey is not a classification of toric threefolds;
  * the rules (non-minimal orders, Kodaira table) and the integer-point argument for a cut, as before;
  * the fans that the first oracle certified (3 563 with 8 rays, 341 with 7): their verdicts remain
    Python's.
-/
import VacuaFilter.ToricTight8Data

namespace VacuaFilter
namespace Stmt

/-- 664 fans, all with 8 rays. -/
def tight8_count : Prop := toricTight8.length = 664 ∧ (toricTight8.filter fun x => x.core.rays.length == 8).length = 664

/-- Every listed fan, with all its cut certificates, passes the check. -/
def tight8_ok : Prop := ∀ x ∈ toricTight8, x.ok = true

/-- 344 admitted, 320 rejected. -/
def tight8_admitted_count : Prop := (toricTight8.filter fun x => x.core.admitted).length = 344

/-- Among the admitted: 312 carry a forced singular fibre; by type over a divisor, 81 of type III, 194 of
type IV, 69 of type I₀*, 55 of type II, 14 of type IV*, and none of the others. -/
def tight8_types : Prop :=
  ((toricTight8.filter fun x => x.core.admitted && (x.core.labels.any fun k => k != .I0)).length = 312)
    ∧ countType (toricTight8.map BaseT.core) .III = 81 ∧ countType (toricTight8.map BaseT.core) .IV = 194
    ∧ countType (toricTight8.map BaseT.core) .I0s = 69 ∧ countType (toricTight8.map BaseT.core) .II = 55
    ∧ countType (toricTight8.map BaseT.core) .IVs = 14 ∧ countType (toricTight8.map BaseT.core) .IIIs = 0
    ∧ countType (toricTight8.map BaseT.core) .IIs = 0

end Stmt
end VacuaFilter
