/-
Vacua filter, Layer F -- PROOFS, part 0 of 5, for the intersection numbers of the 7-ray fans (VF-J6).
One group of 84 fans per module, imported in a chain so that Lake builds them one after the other. `decide +kernel`; no `sorry`,
no added axiom, no `native_decide`.
-/
import VacuaFilter.ToricRay7InterStatements

namespace VacuaFilter

theorem ray7i_ok_g0 : ∀ p ∈ toricRay7I_g0, p.1.interRayOK p.2 = true := by decide +kernel

end VacuaFilter
