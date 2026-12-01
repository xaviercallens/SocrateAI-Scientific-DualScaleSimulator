/-
Vacua filter, Layer F -- PROOFS of the frozen statements on the intersection numbers of the 7-ray fans (VF-J6).
The per-fan check is assembled from the 5 group theorems; each statement follows from it. The counts are kernel evaluations.
-/
import VacuaFilter.ToricRay7InterProofsG4
import VacuaFilter.ToricRay7InterStatements

namespace VacuaFilter

theorem ray7i_ok_all : ∀ p ∈ toricRay7I, p.1.interRayOK p.2 = true := by
  unfold toricRay7I
  simp only [List.forall_mem_append]
  exact ⟨⟨⟨⟨ray7i_ok_g0, ray7i_ok_g1⟩, ray7i_ok_g2⟩, ray7i_ok_g3⟩, ray7i_ok_g4⟩

theorem ray7i_count : Stmt.ray7i_count := by
  unfold Stmt.ray7i_count; decide +kernel

theorem ray7i_smooth_count : Stmt.ray7i_smooth_count := by
  unfold Stmt.ray7i_smooth_count; decide +kernel

theorem ray7i_inter_ok : Stmt.ray7i_inter_ok := by
  intro p hp
  have h := ray7i_ok_all p hp
  simp only [Base.interRayOK, Bool.and_eq_true] at h
  exact h.1.1.1

theorem ray7i_smooth_flags : Stmt.ray7i_smooth_flags := by
  intro p hp
  have h := ray7i_ok_all p hp
  simp only [Base.interRayOK, Bool.and_eq_true, beq_iff_eq] at h
  exact h.1.1.2

theorem ray7i_tadpole_positive : Stmt.ray7i_tadpole_positive := by
  intro p hp hs
  have h := ray7i_ok_all p hp
  simp only [Base.interRayOK, Bool.and_eq_true, Bool.or_eq_true, Bool.not_eq_true', decide_eq_true_eq] at h
  rcases h.1.2 with h2 | h2
  · rw [hs] at h2; exact absurd h2 (by decide)
  · exact h2

theorem ray7i_c2_even : Stmt.ray7i_c2_even := by
  intro p hp
  have h := ray7i_ok_all p hp
  simp only [Base.interRayOK, Bool.and_eq_true] at h
  exact h.2

theorem ray7i_smooth_admitted : Stmt.ray7i_smooth_admitted := by
  unfold Stmt.ray7i_smooth_admitted toricRay7I; decide +kernel

end VacuaFilter
