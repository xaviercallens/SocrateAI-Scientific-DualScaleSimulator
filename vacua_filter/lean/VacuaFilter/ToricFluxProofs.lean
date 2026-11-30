/-
Vacua filter, Layer F -- PROOFS of the frozen flux statements (VF-J5).
Arithmetic by `omega`, finite checks by kernel evaluation (`decide +kernel`). No `sorry`, no added axiom, no `native_decide`.
-/
import VacuaFilter.ToricFluxStatements

namespace VacuaFilter

theorem flux_c2_squared : Stmt.flux_c2_squared := by
  unfold Stmt.flux_c2_squared eulerSVW; intro c; omega

theorem flux_tadpole_integral : Stmt.flux_tadpole_integral := by
  unfold Stmt.flux_tadpole_integral eulerSVW tadpoleSVW; intro c; omega

theorem flux_minimal_flux : Stmt.flux_minimal_flux := by
  unfold Stmt.flux_minimal_flux tadpoleSVW; intro c; omega

theorem flux_p3 : Stmt.flux_p3 := by
  unfold Stmt.flux_p3; decide

theorem flux_tadpole_positive : Stmt.flux_tadpole_positive := by
  unfold Stmt.flux_tadpole_positive; decide +kernel

theorem flux_c2_even : Stmt.flux_c2_even := by
  unfold Stmt.flux_c2_even; decide +kernel

end VacuaFilter
