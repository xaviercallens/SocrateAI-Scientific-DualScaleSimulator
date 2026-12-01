/-
Vacua filter, Layer F -- PROOFS of the frozen statements on the intersection numbers of the 8-ray fans (VF-J6).
The per-fan check is assembled from the 43 group theorems; each statement follows from it. The counts are kernel evaluations.
-/
import VacuaFilter.ToricRay8InterProofsG42
import VacuaFilter.ToricRay8InterStatements

namespace VacuaFilter

theorem ray8i_ok_all : ∀ p ∈ toricRay8I, p.1.interRayOK p.2 = true := by
  unfold toricRay8I
  simp only [List.forall_mem_append]
  exact ⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨ray8i_ok_g0, ray8i_ok_g1⟩, ray8i_ok_g2⟩, ray8i_ok_g3⟩, ray8i_ok_g4⟩, ray8i_ok_g5⟩, ray8i_ok_g6⟩, ray8i_ok_g7⟩, ray8i_ok_g8⟩, ray8i_ok_g9⟩, ray8i_ok_g10⟩, ray8i_ok_g11⟩, ray8i_ok_g12⟩, ray8i_ok_g13⟩, ray8i_ok_g14⟩, ray8i_ok_g15⟩, ray8i_ok_g16⟩, ray8i_ok_g17⟩, ray8i_ok_g18⟩, ray8i_ok_g19⟩, ray8i_ok_g20⟩, ray8i_ok_g21⟩, ray8i_ok_g22⟩, ray8i_ok_g23⟩, ray8i_ok_g24⟩, ray8i_ok_g25⟩, ray8i_ok_g26⟩, ray8i_ok_g27⟩, ray8i_ok_g28⟩, ray8i_ok_g29⟩, ray8i_ok_g30⟩, ray8i_ok_g31⟩, ray8i_ok_g32⟩, ray8i_ok_g33⟩, ray8i_ok_g34⟩, ray8i_ok_g35⟩, ray8i_ok_g36⟩, ray8i_ok_g37⟩, ray8i_ok_g38⟩, ray8i_ok_g39⟩, ray8i_ok_g40⟩, ray8i_ok_g41⟩, ray8i_ok_g42⟩

theorem ray8i_count : Stmt.ray8i_count := by
  unfold Stmt.ray8i_count; decide +kernel

theorem ray8i_smooth_count : Stmt.ray8i_smooth_count := by
  unfold Stmt.ray8i_smooth_count; decide +kernel

theorem ray8i_inter_ok : Stmt.ray8i_inter_ok := by
  intro p hp
  have h := ray8i_ok_all p hp
  simp only [Base.interRayOK, Bool.and_eq_true] at h
  exact h.1.1.1

theorem ray8i_smooth_flags : Stmt.ray8i_smooth_flags := by
  intro p hp
  have h := ray8i_ok_all p hp
  simp only [Base.interRayOK, Bool.and_eq_true, beq_iff_eq] at h
  exact h.1.1.2

theorem ray8i_tadpole_positive : Stmt.ray8i_tadpole_positive := by
  intro p hp hs
  have h := ray8i_ok_all p hp
  simp only [Base.interRayOK, Bool.and_eq_true, Bool.or_eq_true, Bool.not_eq_true', decide_eq_true_eq] at h
  rcases h.1.2 with h2 | h2
  · rw [hs] at h2; exact absurd h2 (by decide)
  · exact h2

theorem ray8i_c2_even : Stmt.ray8i_c2_even := by
  intro p hp
  have h := ray8i_ok_all p hp
  simp only [Base.interRayOK, Bool.and_eq_true] at h
  exact h.2

theorem ray8i_smooth_admitted : Stmt.ray8i_smooth_admitted := by
  unfold Stmt.ray8i_smooth_admitted toricRay8I; decide +kernel

end VacuaFilter
