/-
Vacua filter, Layer F -- PROOFS of the frozen statements on family VF-E4 (VF-J4).

Every proof is a kernel evaluation of a decidable proposition (`decide +kernel`). No `sorry`, no
added axiom, no `native_decide`.
-/
import VacuaFilter.ToricStatements

namespace VacuaFilter

theorem kodaira_table : Stmt.kodaira_table := by
  unfold Stmt.kodaira_table; decide +kernel

theorem toric_count : Stmt.toric_count := by
  unfold Stmt.toric_count; decide +kernel

theorem toric_fans : Stmt.toric_fans := by
  unfold Stmt.toric_fans; decide +kernel

theorem toric_orders : Stmt.toric_orders := by
  unfold Stmt.toric_orders; decide +kernel

theorem toric_residuals : Stmt.toric_residuals := by
  unfold Stmt.toric_residuals; decide +kernel

theorem toric_verdicts : Stmt.toric_verdicts := by
  unfold Stmt.toric_verdicts; decide +kernel

theorem kodaira_minimal : Stmt.kodaira_minimal := by
  unfold Stmt.kodaira_minimal; decide +kernel

theorem toric_admitted_count : Stmt.toric_admitted_count := by
  unfold Stmt.toric_admitted_count; decide +kernel

theorem toric_labels : Stmt.toric_labels := by
  unfold Stmt.toric_labels; decide +kernel

end VacuaFilter
