/-
Vacua filter, Layer F -- PROOFS of the frozen statements on the 8-ray fans certified by the first oracle (VF-J4f).
`ray8_ok` is assembled from the 43 group theorems; the counts are kernel evaluations (`decide +kernel`).
-/
import VacuaFilter.ToricRay8ProofsG42

namespace VacuaFilter

theorem ray8_count : Stmt.ray8_count := by
  unfold Stmt.ray8_count; decide +kernel

theorem ray8_ok : Stmt.ray8_ok := by
  unfold Stmt.ray8_ok toricRay8
  simp only [List.forall_mem_append]
  exact ⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨ray8_ok_g0, ray8_ok_g1⟩, ray8_ok_g2⟩, ray8_ok_g3⟩, ray8_ok_g4⟩, ray8_ok_g5⟩, ray8_ok_g6⟩, ray8_ok_g7⟩, ray8_ok_g8⟩, ray8_ok_g9⟩, ray8_ok_g10⟩, ray8_ok_g11⟩, ray8_ok_g12⟩, ray8_ok_g13⟩, ray8_ok_g14⟩, ray8_ok_g15⟩, ray8_ok_g16⟩, ray8_ok_g17⟩, ray8_ok_g18⟩, ray8_ok_g19⟩, ray8_ok_g20⟩, ray8_ok_g21⟩, ray8_ok_g22⟩, ray8_ok_g23⟩, ray8_ok_g24⟩, ray8_ok_g25⟩, ray8_ok_g26⟩, ray8_ok_g27⟩, ray8_ok_g28⟩, ray8_ok_g29⟩, ray8_ok_g30⟩, ray8_ok_g31⟩, ray8_ok_g32⟩, ray8_ok_g33⟩, ray8_ok_g34⟩, ray8_ok_g35⟩, ray8_ok_g36⟩, ray8_ok_g37⟩, ray8_ok_g38⟩, ray8_ok_g39⟩, ray8_ok_g40⟩, ray8_ok_g41⟩, ray8_ok_g42⟩

theorem ray8_admitted_count : Stmt.ray8_admitted_count := by
  unfold Stmt.ray8_admitted_count; decide +kernel

theorem ray8_types : Stmt.ray8_types := by
  unfold Stmt.ray8_types; decide +kernel

end VacuaFilter
