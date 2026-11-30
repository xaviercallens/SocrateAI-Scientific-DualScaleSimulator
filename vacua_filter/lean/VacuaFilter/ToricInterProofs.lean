/-
Vacua filter, Layer F -- PROOFS of the frozen statements on the intersection numbers (VF-J4b).

Every proof is a kernel evaluation of a decidable proposition (`decide +kernel`). No `sorry`, no
added axiom, no `native_decide`.
-/
import VacuaFilter.ToricInterStatements

namespace VacuaFilter

theorem toric_intersections : Stmt.toric_intersections := by
  unfold Stmt.toric_intersections; decide +kernel

theorem toric_smooth_flags : Stmt.toric_smooth_flags := by
  unfold Stmt.toric_smooth_flags; decide +kernel

theorem toric_smooth_count : Stmt.toric_smooth_count := by
  unfold Stmt.toric_smooth_count; decide +kernel

theorem toric_smooth_admitted : Stmt.toric_smooth_admitted := by
  unfold Stmt.toric_smooth_admitted; decide +kernel

theorem cy4_tadpole : Stmt.cy4_tadpole := by
  unfold Stmt.cy4_tadpole; decide +kernel

theorem cy4_euler_published : Stmt.cy4_euler_published := by
  unfold Stmt.cy4_euler_published; decide +kernel

theorem cy4_euler_P3 : Stmt.cy4_euler_P3 := by
  unfold Stmt.cy4_euler_P3; decide +kernel

end VacuaFilter
