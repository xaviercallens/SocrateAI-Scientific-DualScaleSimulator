/-
Vacua filter, Layer F -- PROOFS of the frozen statements on the K3 × K3 flux rows (VF-J3).

Every proof is a kernel evaluation of a decidable proposition (`decide +kernel`). No `sorry`, no
added axiom, no `native_decide`.
-/
import VacuaFilter.K3K3Statements

namespace VacuaFilter

theorem flux_tadpole : Stmt.flux_tadpole := by
  unfold Stmt.flux_tadpole; decide +kernel

theorem flux_rows_count : Stmt.flux_rows_count := by
  unfold Stmt.flux_rows_count; decide +kernel

theorem flux_rows_certified : Stmt.flux_rows_certified := by
  unfold Stmt.flux_rows_certified; decide +kernel

theorem flux_rows_canonical : Stmt.flux_rows_canonical := by
  unfold Stmt.flux_rows_canonical; decide +kernel

theorem flux_rows_distinct : Stmt.flux_rows_distinct := by
  unfold Stmt.flux_rows_distinct; decide +kernel

theorem flux_24_count : Stmt.flux_24_count := by
  unfold Stmt.flux_24_count; decide +kernel

theorem flux_values_absent : Stmt.flux_values_absent := by
  unfold Stmt.flux_values_absent; decide +kernel

end VacuaFilter
