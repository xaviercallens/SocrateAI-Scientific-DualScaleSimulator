/-
Vacua filter, Layer F -- PROOFS, part 19 for horizontal flux on the 8-ray fans (VF-J8). One group of 84 fans per module;
it imports only the definitions and the data, so the modules build in parallel and a change to the statements does not rebuild them.
`decide +kernel`; no `sorry`, no added axiom, no `native_decide`.
-/
import VacuaFilter.ToricHFluxDefs
import VacuaFilter.ToricRay8InterData

namespace VacuaFilter

theorem hflux8_g19 : (∀ p ∈ toricRay8I_g19, p.2.smooth = true → (p.2.toInter p.1).hfluxOK p.1.rays.length = true)
    ∧ hfluxZerosI toricRay8I_g19 = 12 := by decide +kernel

end VacuaFilter
