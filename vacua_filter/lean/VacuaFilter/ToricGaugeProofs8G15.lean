/-
Vacua filter, Layer F -- PROOFS, part 15 for the gauge algebras on `toricRay8` (VF-J7). One group per module; it imports only the definitions
and the data, so the modules build in parallel and a change to the statements does not rebuild them. `decide +kernel`; no `sorry`,
no added axiom, no `native_decide`.
-/
import VacuaFilter.ToricGaugeData

namespace VacuaFilter

theorem gauge8_g15 :
    (∀ p ∈ toricRay8G_g15, p.1.admitted = true → p.1.gaugeOK p.2 = true)
    ∧ (∀ p ∈ toricRay8G_g15, p.1.admitted = true → p.1.noForcedCusp = true → p.2 = [])
    ∧ algCounts toricRay8G_g15 = [19, 12, 3, 0, 1, 1, 0, 0, 0] := by decide +kernel

end VacuaFilter
