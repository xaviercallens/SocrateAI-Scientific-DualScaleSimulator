/-
Vacua filter, Layer F -- PROOFS, part 29 of 43, for the intersection numbers of the 8-ray fans (VF-J6).
One group of 84 fans per module, imported in a chain so that Lake builds them one after the other. `decide +kernel`; no `sorry`,
no added axiom, no `native_decide`.
-/
import VacuaFilter.ToricRay8InterProofsG28

namespace VacuaFilter

theorem ray8i_ok_g29 : ∀ p ∈ toricRay8I_g29, p.1.interRayOK p.2 = true := by decide +kernel

end VacuaFilter
