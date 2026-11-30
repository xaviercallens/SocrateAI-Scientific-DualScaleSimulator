/-
Vacua filter, Layer F -- FROZEN STATEMENTS on the 18 fans with 7 rays that the first oracle refused
(VF-J4e).

Statements only; proofs are in `ToricTightProofs.lean`. This file, `ToricTightDefs.lean` and the
generated `ToricTightData.lean` are listed in `vacua_filter/FROZEN.json`.

Status 2026-11-30: written by the session's author. **Not yet reviewed by the owner.**

What a proof certifies (tier A): for each of the 18 listed fans, the fan checks; the multiplicity of
generic f and g on every stratum, with a witness monomial and a lower-bound proof by cuts (each cut and
each stratum step valid against the constraints before it); the examination of leading coefficients; the
verdict; and that every listed fan carries at least one cut. (That a one-step certificate does not exist
for these fans is the first oracle's refusal, recorded in the Python survey; it is not a Lean statement.)
What it does NOT certify:
  * that the 18 are all the 7-ray fans the generator reaches that the first oracle refused: that list is
    the Python survey's;
  * the 664 fans with 8 rays: their cut certificates are checked in Python only;
  * the rules (non-minimal orders, Kodaira table) and the integer-point argument for a cut, as before.
-/
import VacuaFilter.ToricTightData

namespace VacuaFilter
namespace Stmt

/-- 18 fans. -/
def tight_count : Prop := toricTight.length = 18 ∧ (toricTight.filter fun x => x.core.rays.length == 7).length = 18

/-- Every listed fan, with all its cut certificates, passes the check. -/
def tight_ok : Prop := ∀ x ∈ toricTight, x.ok = true

/-- Every fan has at least one cut: its proof is not the one-step proof of the first oracle. -/
def tight_has_cuts : Prop := ∀ x ∈ toricTight, 0 < x.cutsF.length + x.cutsG.length

/-- 14 admitted, 4 rejected. -/
def tight_admitted_count : Prop := (toricTight.filter fun x => x.core.admitted).length = 14

/-- Among the admitted: 12 carry a forced singular fibre; by type over a divisor, 3 of type III, 8 of
type IV, 2 of type I₀*, 1 of type II, and none of the others. -/
def tight_types : Prop :=
  ((toricTight.filter fun x => x.core.admitted && (x.core.labels.any fun k => k != .I0)).length = 12)
    ∧ countType (toricTight.map BaseT.core) .III = 3 ∧ countType (toricTight.map BaseT.core) .IV = 8
    ∧ countType (toricTight.map BaseT.core) .I0s = 2 ∧ countType (toricTight.map BaseT.core) .II = 1
    ∧ countType (toricTight.map BaseT.core) .IVs = 0 ∧ countType (toricTight.map BaseT.core) .IIIs = 0
    ∧ countType (toricTight.map BaseT.core) .IIs = 0

end Stmt
end VacuaFilter
