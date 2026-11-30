/-
Vacua filter, Layer F -- PROOFS of the frozen statements.

Every proof is a kernel evaluation of a decidable proposition (`decide +kernel`). No `sorry`, no
added axiom, no `native_decide`.
-/
import VacuaFilter.Statements

namespace VacuaFilter

theorem nikulin_count : Stmt.nikulin_count := by
  unfold Stmt.nikulin_count; decide +kernel

theorem nikulin_delta : Stmt.nikulin_delta := by
  unfold Stmt.nikulin_delta; decide +kernel

theorem nikulin_matches_python : Stmt.nikulin_matches_python := by
  unfold Stmt.nikulin_matches_python; decide +kernel

theorem bv_hodge : Stmt.bv_hodge := by
  unfold Stmt.bv_hodge; decide +kernel

theorem bv_enriques : Stmt.bv_enriques := by
  unfold Stmt.bv_enriques; decide +kernel

theorem bv_euler : Stmt.bv_euler := by
  unfold Stmt.bv_euler; decide +kernel

theorem bv_positive : Stmt.bv_positive := by
  unfold Stmt.bv_positive; decide +kernel

theorem bv_mirror : Stmt.bv_mirror := by
  unfold Stmt.bv_mirror; decide +kernel

theorem bv_mirror_missing : Stmt.bv_mirror_missing := by
  unfold Stmt.bv_mirror_missing; decide +kernel

theorem k3_shape : Stmt.k3_shape := by
  unfold Stmt.k3_shape; decide +kernel

theorem k3_even : Stmt.k3_even := by
  unfold Stmt.k3_even; decide +kernel

theorem k3_unimodular : Stmt.k3_unimodular := by
  unfold Stmt.k3_unimodular; decide +kernel

theorem k3_signature : Stmt.k3_signature := by
  unfold Stmt.k3_signature; decide +kernel

end VacuaFilter
