/-
Vacua filter, Layer F -- PROOFS of the statements of the K3-SEL-F1 flux-row record.

K3-SEL-F1 record (owner decision 2026-12-07: certificates only, never scored). A record, never a gate; no ranking, no selection claim; Stream 2 ledger item 14 applies (the census's base-rate block is part of any citation). New statements, not reviewed by the owner.

Every proof is a kernel evaluation of a decidable proposition (`decide +kernel`, as in `K3K3Proofs.lean`). No `sorry`, no
added axiom, no `native_decide`. The expected lists were computed from `fluxRows` with `#eval` before they were written into
`K3SelRecordStatements.lean`; none was typed from memory.
-/
import VacuaFilter.K3SelRecordStatements

namespace VacuaFilter

theorem k3sel_x3_diagonal_fluxes : Stmt.k3sel_x3_diagonal_fluxes := by
  unfold Stmt.k3sel_x3_diagonal_fluxes; decide +kernel

theorem k3sel_x4_diagonal_fluxes : Stmt.k3sel_x4_diagonal_fluxes := by
  unfold Stmt.k3sel_x4_diagonal_fluxes; decide +kernel

theorem k3sel_min_flux : Stmt.k3sel_min_flux := by
  unfold Stmt.k3sel_min_flux; decide +kernel

theorem k3sel_rows_per_flux : Stmt.k3sel_rows_per_flux := by
  unfold Stmt.k3sel_rows_per_flux; decide +kernel

theorem k3sel_classes : Stmt.k3sel_classes := by
  unfold Stmt.k3sel_classes; decide +kernel

theorem k3sel_base_rate : Stmt.k3sel_base_rate := by
  unfold Stmt.k3sel_base_rate; decide +kernel

theorem k3sel_diagonal_fluxes_all_classes : Stmt.k3sel_diagonal_fluxes_all_classes := by
  unfold Stmt.k3sel_diagonal_fluxes_all_classes; decide +kernel

theorem k3sel_diagonal_first_is_disc : Stmt.k3sel_diagonal_first_is_disc := by
  unfold Stmt.k3sel_diagonal_first_is_disc; decide +kernel

theorem k3sel_rows_per_class : Stmt.k3sel_rows_per_class := by
  unfold Stmt.k3sel_rows_per_class; decide +kernel

theorem k3sel_control_agrees_with_frozen : Stmt.k3sel_control_agrees_with_frozen := by
  unfold Stmt.k3sel_control_agrees_with_frozen; decide +kernel

theorem k3sel_control_first_row : Stmt.k3sel_control_first_row := by
  unfold Stmt.k3sel_control_first_row; decide +kernel

theorem k3sel_control_x3_list_is_not_x4_list : Stmt.k3sel_control_x3_list_is_not_x4_list := by
  unfold Stmt.k3sel_control_x3_list_is_not_x4_list; decide +kernel

theorem k3sel_control_x3_list_is_not_3_9_12_24 : Stmt.k3sel_control_x3_list_is_not_3_9_12_24 := by
  unfold Stmt.k3sel_control_x3_list_is_not_3_9_12_24; decide +kernel

theorem k3sel_control_min_row_is_not_x4 : Stmt.k3sel_control_min_row_is_not_x4 := by
  unfold Stmt.k3sel_control_min_row_is_not_x4; decide +kernel

end VacuaFilter
