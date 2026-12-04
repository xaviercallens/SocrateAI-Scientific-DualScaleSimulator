/-
Vacua filter, Layer F -- PROOFS, part 5 for the gauge algebras on `toricTight8` (VF-J7). One group per module; it imports only the definitions
and the data, so the modules build in parallel and a change to the statements does not rebuild them. `decide +kernel`; no `sorry`,
no added axiom, no `native_decide`.
-/
import VacuaFilter.ToricGaugeData

namespace VacuaFilter

theorem gaugeT8_g5 :
    (∀ p ∈ toricTight8G_g5, p.1.admitted = true → p.1.gaugeOK p.2 = true)
    ∧ (∀ p ∈ toricTight8G_g5, p.1.admitted = true → p.1.noForcedCusp = true → p.2 = [])
    ∧ algCounts toricTight8G_g5 = [33, 0, 15, 0, 0, 1, 0, 0, 0] := by decide +kernel

end VacuaFilter
