/-
Vacua filter, Layer F -- PROOFS of the frozen statements on the fans with at most 6 rays (VF-J4d).

Every proof is a kernel evaluation of a decidable proposition (`decide +kernel`). No `sorry`, no
added axiom, no `native_decide`.
-/
import VacuaFilter.ToricSmallStatements

namespace VacuaFilter

theorem small_count : Stmt.small_count := by
  unfold Stmt.small_count; decide +kernel

theorem small_by_rays : Stmt.small_by_rays := by
  unfold Stmt.small_by_rays; decide +kernel

theorem small_fans : Stmt.small_fans := by
  unfold Stmt.small_fans; decide +kernel

theorem small_orders : Stmt.small_orders := by
  unfold Stmt.small_orders; decide +kernel

theorem small_residuals : Stmt.small_residuals := by
  unfold Stmt.small_residuals; decide +kernel

theorem small_verdicts : Stmt.small_verdicts := by
  unfold Stmt.small_verdicts; decide +kernel

theorem small_admitted_count : Stmt.small_admitted_count := by
  unfold Stmt.small_admitted_count; decide +kernel

theorem small_intersections : Stmt.small_intersections := by
  unfold Stmt.small_intersections; decide +kernel

theorem small_fano_counts : Stmt.small_fano_counts := by
  unfold Stmt.small_fano_counts; decide +kernel

theorem small_types : Stmt.small_types := by
  unfold Stmt.small_types; decide +kernel

theorem smooth_iff_weak_fano : Stmt.smooth_iff_weak_fano := by
  unfold Stmt.smooth_iff_weak_fano; decide +kernel

end VacuaFilter
