/-
Vacua filter, Layer F -- PROOFS of the frozen statements on the 7-ray fans certified by the first oracle (VF-J4f).
`ray7_ok` is assembled from the 5 group theorems; the counts are kernel evaluations (`decide +kernel`).
-/
import VacuaFilter.ToricRay7ProofsG4

namespace VacuaFilter

theorem ray7_count : Stmt.ray7_count := by
  unfold Stmt.ray7_count; decide +kernel

theorem ray7_ok : Stmt.ray7_ok := by
  unfold Stmt.ray7_ok toricRay7
  simp only [List.forall_mem_append]
  exact ⟨⟨⟨⟨ray7_ok_g0, ray7_ok_g1⟩, ray7_ok_g2⟩, ray7_ok_g3⟩, ray7_ok_g4⟩

theorem ray7_admitted_count : Stmt.ray7_admitted_count := by
  unfold Stmt.ray7_admitted_count; decide +kernel

theorem ray7_types : Stmt.ray7_types := by
  unfold Stmt.ray7_types; decide +kernel

end VacuaFilter
