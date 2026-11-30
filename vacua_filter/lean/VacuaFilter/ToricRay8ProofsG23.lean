/-
Vacua filter, Layer F -- PROOFS, part 23 of 43, for the 8-ray fans certified by the first oracle (VF-J4f).
One group of 84 fans per module, imported in a chain so that Lake builds them one after the other. `decide +kernel`; no `sorry`,
no added axiom, no `native_decide`.
-/
import VacuaFilter.ToricRay8ProofsG22

namespace VacuaFilter

theorem ray8_ok_g23 : ∀ b ∈ toricRay8_g23, b.rayOK = true := by decide +kernel

end VacuaFilter
