/-
Vacua filter, Layer F -- PROOFS of the frozen statements on the cut-certified fans (VF-J4e).

Every proof is a kernel evaluation of a decidable proposition (`decide +kernel`). No `sorry`, no
added axiom, no `native_decide`.
-/
import VacuaFilter.ToricTightStatements

namespace VacuaFilter

theorem tight_count : Stmt.tight_count := by
  unfold Stmt.tight_count; decide +kernel

theorem tight_ok : Stmt.tight_ok := by
  unfold Stmt.tight_ok; decide +kernel

theorem tight_has_cuts : Stmt.tight_has_cuts := by
  unfold Stmt.tight_has_cuts; decide +kernel

theorem tight_admitted_count : Stmt.tight_admitted_count := by
  unfold Stmt.tight_admitted_count; decide +kernel

theorem tight_types : Stmt.tight_types := by
  unfold Stmt.tight_types; decide +kernel

end VacuaFilter
