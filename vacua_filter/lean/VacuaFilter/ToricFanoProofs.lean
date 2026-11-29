/-
Vacua filter, Layer F -- PROOFS of the frozen statements on the Fano threefolds (VF-J4c).

Every proof is a kernel evaluation of a decidable proposition (`decide +kernel`). No `sorry`, no
added axiom, no `native_decide`.
-/
import VacuaFilter.ToricFanoStatements

namespace VacuaFilter

theorem fano_count : Stmt.fano_count := by
  unfold Stmt.fano_count; decide +kernel

theorem fano_fans : Stmt.fano_fans := by
  unfold Stmt.fano_fans; decide +kernel

theorem fano_orders : Stmt.fano_orders := by
  unfold Stmt.fano_orders; decide +kernel

theorem fano_smooth : Stmt.fano_smooth := by
  unfold Stmt.fano_smooth; decide +kernel

theorem reflexive_certified : Stmt.reflexive_certified := by
  unfold Stmt.reflexive_certified; decide +kernel

theorem fano_intersections : Stmt.fano_intersections := by
  unfold Stmt.fano_intersections; decide +kernel

theorem fano_published : Stmt.fano_published := by
  unfold Stmt.fano_published Stmt.publishedFano; decide +kernel

theorem fano_distinct : Stmt.fano_distinct := by
  unfold Stmt.fano_distinct; decide +kernel

theorem fano_first_family : Stmt.fano_first_family := by
  unfold Stmt.fano_first_family; decide +kernel

end VacuaFilter
