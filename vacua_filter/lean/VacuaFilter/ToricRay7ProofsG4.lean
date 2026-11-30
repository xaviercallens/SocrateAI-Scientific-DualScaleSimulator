/-
Vacua filter, Layer F -- PROOFS, part 4 of 5, for the 7-ray fans certified by the first oracle (VF-J4f).
One group of 84 fans per module, imported in a chain so that Lake builds them one after the other. `decide +kernel`; no `sorry`,
no added axiom, no `native_decide`.
-/
import VacuaFilter.ToricRay7ProofsG3

namespace VacuaFilter

theorem ray7_ok_g4 : ∀ b ∈ toricRay7_g4, b.rayOK = true := by decide +kernel

end VacuaFilter
