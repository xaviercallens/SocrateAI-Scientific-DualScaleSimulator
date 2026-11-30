/-
Vacua filter, Layer F -- PROOFS, part 1 of 8, for the fans with 8 rays certified by cuts (VF-J4e, completion).

Each part checks one group of 84 fans in the kernel (`decide +kernel`); the parts import one another only so that Lake builds them
one after the other and the kernel's memory is released between them. No `sorry`, no added axiom, no `native_decide`.
-/
import VacuaFilter.ToricTight8ProofsG0

namespace VacuaFilter

theorem tight8_ok_g1 : ∀ x ∈ toricTight8_g1, x.ok = true := by decide +kernel

end VacuaFilter
