/-
Vacua filter, Layer F -- PROOFS of the frozen statements on the 664 cut-certified fans with 8 rays
(VF-J4e, completion).

`tight8_ok` is assembled from the eight group theorems of `ToricTight8ProofsG0..G7` (84 fans each); the three counts are kernel
evaluations of decidable propositions (`decide +kernel`). No `sorry`, no added axiom, no `native_decide`.
-/
import VacuaFilter.ToricTight8ProofsG7

namespace VacuaFilter

theorem tight8_count : Stmt.tight8_count := by
  unfold Stmt.tight8_count; decide +kernel

theorem tight8_ok : Stmt.tight8_ok := by
  unfold Stmt.tight8_ok toricTight8
  simp only [List.forall_mem_append]
  exact ⟨⟨⟨⟨⟨⟨⟨tight8_ok_g0, tight8_ok_g1⟩, tight8_ok_g2⟩, tight8_ok_g3⟩, tight8_ok_g4⟩, tight8_ok_g5⟩, tight8_ok_g6⟩,
    tight8_ok_g7⟩

theorem tight8_admitted_count : Stmt.tight8_admitted_count := by
  unfold Stmt.tight8_admitted_count; decide +kernel

theorem tight8_types : Stmt.tight8_types := by
  unfold Stmt.tight8_types; decide +kernel

end VacuaFilter
