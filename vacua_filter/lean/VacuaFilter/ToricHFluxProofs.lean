/-
Vacua filter, Layer F -- PROOFS of the frozen statements for horizontal flux (VF-J8). The 7- and 8-ray statements are assembled from
the group theorems (`ToricHFluxProofs7G*`, `ToricHFluxProofs8G*`); the rest is kernel evaluation (`decide +kernel`). No `sorry`, no
added axiom, no `native_decide`.
-/
import VacuaFilter.ToricHFluxStatements
import VacuaFilter.ToricHFluxProofs7G0
import VacuaFilter.ToricHFluxProofs7G1
import VacuaFilter.ToricHFluxProofs7G2
import VacuaFilter.ToricHFluxProofs7G3
import VacuaFilter.ToricHFluxProofs7G4
import VacuaFilter.ToricHFluxProofs8G0
import VacuaFilter.ToricHFluxProofs8G1
import VacuaFilter.ToricHFluxProofs8G2
import VacuaFilter.ToricHFluxProofs8G3
import VacuaFilter.ToricHFluxProofs8G4
import VacuaFilter.ToricHFluxProofs8G5
import VacuaFilter.ToricHFluxProofs8G6
import VacuaFilter.ToricHFluxProofs8G7
import VacuaFilter.ToricHFluxProofs8G8
import VacuaFilter.ToricHFluxProofs8G9
import VacuaFilter.ToricHFluxProofs8G10
import VacuaFilter.ToricHFluxProofs8G11
import VacuaFilter.ToricHFluxProofs8G12
import VacuaFilter.ToricHFluxProofs8G13
import VacuaFilter.ToricHFluxProofs8G14
import VacuaFilter.ToricHFluxProofs8G15
import VacuaFilter.ToricHFluxProofs8G16
import VacuaFilter.ToricHFluxProofs8G17
import VacuaFilter.ToricHFluxProofs8G18
import VacuaFilter.ToricHFluxProofs8G19
import VacuaFilter.ToricHFluxProofs8G20
import VacuaFilter.ToricHFluxProofs8G21
import VacuaFilter.ToricHFluxProofs8G22
import VacuaFilter.ToricHFluxProofs8G23
import VacuaFilter.ToricHFluxProofs8G24
import VacuaFilter.ToricHFluxProofs8G25
import VacuaFilter.ToricHFluxProofs8G26
import VacuaFilter.ToricHFluxProofs8G27
import VacuaFilter.ToricHFluxProofs8G28
import VacuaFilter.ToricHFluxProofs8G29
import VacuaFilter.ToricHFluxProofs8G30
import VacuaFilter.ToricHFluxProofs8G31
import VacuaFilter.ToricHFluxProofs8G32
import VacuaFilter.ToricHFluxProofs8G33
import VacuaFilter.ToricHFluxProofs8G34
import VacuaFilter.ToricHFluxProofs8G35
import VacuaFilter.ToricHFluxProofs8G36
import VacuaFilter.ToricHFluxProofs8G37
import VacuaFilter.ToricHFluxProofs8G38
import VacuaFilter.ToricHFluxProofs8G39
import VacuaFilter.ToricHFluxProofs8G40
import VacuaFilter.ToricHFluxProofs8G41
import VacuaFilter.ToricHFluxProofs8G42

namespace VacuaFilter

theorem hfluxZerosI_append (a b : List (Base × InterS)) : hfluxZerosI (a ++ b) = hfluxZerosI a + hfluxZerosI b := by
  simp only [hfluxZerosI, List.map_append, List.sum_append]

theorem hflux_budget_tables : Stmt.hflux_budget_tables := by
  unfold Stmt.hflux_budget_tables; decide +kernel

theorem hflux_budget_ray7 : Stmt.hflux_budget_ray7 := by
  unfold Stmt.hflux_budget_ray7 toricRay7I
  simp only [List.forall_mem_append]
  exact ⟨⟨⟨⟨hflux7_g0.1, hflux7_g1.1⟩, hflux7_g2.1⟩, hflux7_g3.1⟩, hflux7_g4.1⟩

theorem hflux_zeros_ray7 : hfluxZerosI toricRay7I = 17 := by
  unfold toricRay7I
  simp only [hfluxZerosI_append, hflux7_g0.2, hflux7_g1.2, hflux7_g2.2, hflux7_g3.2, hflux7_g4.2]

theorem hflux_budget_ray8 : Stmt.hflux_budget_ray8 := by
  unfold Stmt.hflux_budget_ray8 toricRay8I
  simp only [List.forall_mem_append]
  exact ⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨hflux8_g0.1, hflux8_g1.1⟩, hflux8_g2.1⟩, hflux8_g3.1⟩, hflux8_g4.1⟩, hflux8_g5.1⟩, hflux8_g6.1⟩, hflux8_g7.1⟩, hflux8_g8.1⟩, hflux8_g9.1⟩, hflux8_g10.1⟩, hflux8_g11.1⟩, hflux8_g12.1⟩, hflux8_g13.1⟩, hflux8_g14.1⟩, hflux8_g15.1⟩, hflux8_g16.1⟩, hflux8_g17.1⟩, hflux8_g18.1⟩, hflux8_g19.1⟩, hflux8_g20.1⟩, hflux8_g21.1⟩, hflux8_g22.1⟩, hflux8_g23.1⟩, hflux8_g24.1⟩, hflux8_g25.1⟩, hflux8_g26.1⟩, hflux8_g27.1⟩, hflux8_g28.1⟩, hflux8_g29.1⟩, hflux8_g30.1⟩, hflux8_g31.1⟩, hflux8_g32.1⟩, hflux8_g33.1⟩, hflux8_g34.1⟩, hflux8_g35.1⟩, hflux8_g36.1⟩, hflux8_g37.1⟩, hflux8_g38.1⟩, hflux8_g39.1⟩, hflux8_g40.1⟩, hflux8_g41.1⟩, hflux8_g42.1⟩

theorem hflux_zeros_ray8 : hfluxZerosI toricRay8I = 112 := by
  unfold toricRay8I
  simp only [hfluxZerosI_append, hflux8_g0.2, hflux8_g1.2, hflux8_g2.2, hflux8_g3.2, hflux8_g4.2, hflux8_g5.2, hflux8_g6.2, hflux8_g7.2, hflux8_g8.2, hflux8_g9.2, hflux8_g10.2, hflux8_g11.2, hflux8_g12.2, hflux8_g13.2, hflux8_g14.2, hflux8_g15.2, hflux8_g16.2, hflux8_g17.2, hflux8_g18.2, hflux8_g19.2, hflux8_g20.2, hflux8_g21.2, hflux8_g22.2, hflux8_g23.2, hflux8_g24.2, hflux8_g25.2, hflux8_g26.2, hflux8_g27.2, hflux8_g28.2, hflux8_g29.2, hflux8_g30.2, hflux8_g31.2, hflux8_g32.2, hflux8_g33.2, hflux8_g34.2, hflux8_g35.2, hflux8_g36.2, hflux8_g37.2, hflux8_g38.2, hflux8_g39.2, hflux8_g40.2, hflux8_g41.2, hflux8_g42.2]

theorem hflux_zero_counts : Stmt.hflux_zero_counts := by
  unfold Stmt.hflux_zero_counts
  refine ⟨by decide +kernel, by decide +kernel, by decide +kernel, hflux_zeros_ray7, hflux_zeros_ray8⟩

theorem hflux_p3 : Stmt.hflux_p3 := by
  unfold Stmt.hflux_p3; decide +kernel

end VacuaFilter
