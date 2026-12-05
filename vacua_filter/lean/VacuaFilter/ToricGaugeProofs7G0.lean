/-
Vacua filter, Layer F -- PROOFS, part 0 for the gauge algebras on `toricRay7` (VF-J7). One group per module; it imports only the definitions
and the data, so the modules build in parallel and a change to the statements does not rebuild them. `decide +kernel`; no `sorry`,
no added axiom, no `native_decide`.
-/
import VacuaFilter.ToricGaugeData

namespace VacuaFilter

theorem gauge7_g0 :
    (∀ p ∈ toricRay7G_g0, p.1.admitted = true → p.1.gaugeOK p.2 = true)
    ∧ (∀ p ∈ toricRay7G_g0, p.1.admitted = true → p.1.noForcedCusp = true → p.2 = [])
    ∧ algCounts toricRay7G_g0 = [19, 3, 19, 0, 2, 4, 0, 0, 0] := by decide +kernel

end VacuaFilter
