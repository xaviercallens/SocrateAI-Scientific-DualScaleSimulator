/-
Vacua filter, Layer F -- PROOFS of the frozen statements for the gauge algebras (VF-J7). The 7-ray, 8-ray and 8-ray-by-cuts statements
are assembled from the group theorems (`ToricGaugeProofs{7,8,T8}G*`); the rest is kernel evaluation (`decide +kernel`). No `sorry`,
no added axiom, no `native_decide`.
-/
import VacuaFilter.ToricGaugeStatements
import VacuaFilter.ToricGaugeProofs7G0
import VacuaFilter.ToricGaugeProofs7G1
import VacuaFilter.ToricGaugeProofs7G2
import VacuaFilter.ToricGaugeProofs7G3
import VacuaFilter.ToricGaugeProofs7G4
import VacuaFilter.ToricGaugeProofs8G0
import VacuaFilter.ToricGaugeProofs8G1
import VacuaFilter.ToricGaugeProofs8G2
import VacuaFilter.ToricGaugeProofs8G3
import VacuaFilter.ToricGaugeProofs8G4
import VacuaFilter.ToricGaugeProofs8G5
import VacuaFilter.ToricGaugeProofs8G6
import VacuaFilter.ToricGaugeProofs8G7
import VacuaFilter.ToricGaugeProofs8G8
import VacuaFilter.ToricGaugeProofs8G9
import VacuaFilter.ToricGaugeProofs8G10
import VacuaFilter.ToricGaugeProofs8G11
import VacuaFilter.ToricGaugeProofs8G12
import VacuaFilter.ToricGaugeProofs8G13
import VacuaFilter.ToricGaugeProofs8G14
import VacuaFilter.ToricGaugeProofs8G15
import VacuaFilter.ToricGaugeProofs8G16
import VacuaFilter.ToricGaugeProofs8G17
import VacuaFilter.ToricGaugeProofs8G18
import VacuaFilter.ToricGaugeProofs8G19
import VacuaFilter.ToricGaugeProofs8G20
import VacuaFilter.ToricGaugeProofs8G21
import VacuaFilter.ToricGaugeProofs8G22
import VacuaFilter.ToricGaugeProofs8G23
import VacuaFilter.ToricGaugeProofs8G24
import VacuaFilter.ToricGaugeProofs8G25
import VacuaFilter.ToricGaugeProofs8G26
import VacuaFilter.ToricGaugeProofs8G27
import VacuaFilter.ToricGaugeProofs8G28
import VacuaFilter.ToricGaugeProofs8G29
import VacuaFilter.ToricGaugeProofs8G30
import VacuaFilter.ToricGaugeProofs8G31
import VacuaFilter.ToricGaugeProofs8G32
import VacuaFilter.ToricGaugeProofs8G33
import VacuaFilter.ToricGaugeProofs8G34
import VacuaFilter.ToricGaugeProofs8G35
import VacuaFilter.ToricGaugeProofs8G36
import VacuaFilter.ToricGaugeProofs8G37
import VacuaFilter.ToricGaugeProofs8G38
import VacuaFilter.ToricGaugeProofs8G39
import VacuaFilter.ToricGaugeProofs8G40
import VacuaFilter.ToricGaugeProofs8G41
import VacuaFilter.ToricGaugeProofs8G42
import VacuaFilter.ToricGaugeProofsT8G0
import VacuaFilter.ToricGaugeProofsT8G1
import VacuaFilter.ToricGaugeProofsT8G2
import VacuaFilter.ToricGaugeProofsT8G3
import VacuaFilter.ToricGaugeProofsT8G4
import VacuaFilter.ToricGaugeProofsT8G5
import VacuaFilter.ToricGaugeProofsT8G6
import VacuaFilter.ToricGaugeProofsT8G7

namespace VacuaFilter

theorem algCount_append (a : Alg) (l m : List (Base × List GDiv)) : algCount a (l ++ m) = algCount a l + algCount a m := by
  simp only [algCount, List.map_append, List.sum_append]

theorem algCounts_append (l m : List (Base × List GDiv)) :
    algCounts (l ++ m) = List.zipWith (· + ·) (algCounts l) (algCounts m) := by
  simp only [algCounts, allAlgs, List.map, List.zipWith, algCount_append]

theorem admCount_append (l m : List (Base × List GDiv)) : admCount (l ++ m) = admCount l + admCount m := by
  simp only [admCount, List.filter_append, List.length_append]

theorem gauge_ok_7 : ∀ p ∈ toricRay7G, p.1.admitted = true → p.1.gaugeOK p.2 = true := by
  unfold toricRay7G
  simp only [List.forall_mem_append]
  exact ⟨⟨⟨⟨gauge7_g0.1, gauge7_g1.1⟩, gauge7_g2.1⟩, gauge7_g3.1⟩, gauge7_g4.1⟩

theorem gauge_smooth_7 : ∀ p ∈ toricRay7G, p.1.admitted = true → p.1.noForcedCusp = true → p.2 = [] := by
  unfold toricRay7G
  simp only [List.forall_mem_append]
  exact ⟨⟨⟨⟨gauge7_g0.2.1, gauge7_g1.2.1⟩, gauge7_g2.2.1⟩, gauge7_g3.2.1⟩, gauge7_g4.2.1⟩

theorem gauge_counts_7 : algCounts toricRay7G = [50, 4, 20, 0, 2, 4, 0, 0, 0] := by
  unfold toricRay7G
  simp only [algCounts_append, gauge7_g0.2.2, gauge7_g1.2.2, gauge7_g2.2.2, gauge7_g3.2.2, gauge7_g4.2.2] <;> decide

theorem gauge_ok_8 : ∀ p ∈ toricRay8G, p.1.admitted = true → p.1.gaugeOK p.2 = true := by
  unfold toricRay8G
  simp only [List.forall_mem_append]
  exact ⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨gauge8_g0.1, gauge8_g1.1⟩, gauge8_g2.1⟩, gauge8_g3.1⟩, gauge8_g4.1⟩, gauge8_g5.1⟩, gauge8_g6.1⟩, gauge8_g7.1⟩, gauge8_g8.1⟩, gauge8_g9.1⟩, gauge8_g10.1⟩, gauge8_g11.1⟩, gauge8_g12.1⟩, gauge8_g13.1⟩, gauge8_g14.1⟩, gauge8_g15.1⟩, gauge8_g16.1⟩, gauge8_g17.1⟩, gauge8_g18.1⟩, gauge8_g19.1⟩, gauge8_g20.1⟩, gauge8_g21.1⟩, gauge8_g22.1⟩, gauge8_g23.1⟩, gauge8_g24.1⟩, gauge8_g25.1⟩, gauge8_g26.1⟩, gauge8_g27.1⟩, gauge8_g28.1⟩, gauge8_g29.1⟩, gauge8_g30.1⟩, gauge8_g31.1⟩, gauge8_g32.1⟩, gauge8_g33.1⟩, gauge8_g34.1⟩, gauge8_g35.1⟩, gauge8_g36.1⟩, gauge8_g37.1⟩, gauge8_g38.1⟩, gauge8_g39.1⟩, gauge8_g40.1⟩, gauge8_g41.1⟩, gauge8_g42.1⟩

theorem gauge_smooth_8 : ∀ p ∈ toricRay8G, p.1.admitted = true → p.1.noForcedCusp = true → p.2 = [] := by
  unfold toricRay8G
  simp only [List.forall_mem_append]
  exact ⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨gauge8_g0.2.1, gauge8_g1.2.1⟩, gauge8_g2.2.1⟩, gauge8_g3.2.1⟩, gauge8_g4.2.1⟩, gauge8_g5.2.1⟩, gauge8_g6.2.1⟩, gauge8_g7.2.1⟩, gauge8_g8.2.1⟩, gauge8_g9.2.1⟩, gauge8_g10.2.1⟩, gauge8_g11.2.1⟩, gauge8_g12.2.1⟩, gauge8_g13.2.1⟩, gauge8_g14.2.1⟩, gauge8_g15.2.1⟩, gauge8_g16.2.1⟩, gauge8_g17.2.1⟩, gauge8_g18.2.1⟩, gauge8_g19.2.1⟩, gauge8_g20.2.1⟩, gauge8_g21.2.1⟩, gauge8_g22.2.1⟩, gauge8_g23.2.1⟩, gauge8_g24.2.1⟩, gauge8_g25.2.1⟩, gauge8_g26.2.1⟩, gauge8_g27.2.1⟩, gauge8_g28.2.1⟩, gauge8_g29.2.1⟩, gauge8_g30.2.1⟩, gauge8_g31.2.1⟩, gauge8_g32.2.1⟩, gauge8_g33.2.1⟩, gauge8_g34.2.1⟩, gauge8_g35.2.1⟩, gauge8_g36.2.1⟩, gauge8_g37.2.1⟩, gauge8_g38.2.1⟩, gauge8_g39.2.1⟩, gauge8_g40.2.1⟩, gauge8_g41.2.1⟩, gauge8_g42.2.1⟩

theorem gauge_counts_8 : algCounts toricRay8G = [507, 46, 251, 0, 44, 84, 2, 0, 0] := by
  unfold toricRay8G
  simp only [algCounts_append, gauge8_g0.2.2, gauge8_g1.2.2, gauge8_g2.2.2, gauge8_g3.2.2, gauge8_g4.2.2, gauge8_g5.2.2, gauge8_g6.2.2, gauge8_g7.2.2, gauge8_g8.2.2, gauge8_g9.2.2, gauge8_g10.2.2, gauge8_g11.2.2, gauge8_g12.2.2, gauge8_g13.2.2, gauge8_g14.2.2, gauge8_g15.2.2, gauge8_g16.2.2, gauge8_g17.2.2, gauge8_g18.2.2, gauge8_g19.2.2, gauge8_g20.2.2, gauge8_g21.2.2, gauge8_g22.2.2, gauge8_g23.2.2, gauge8_g24.2.2, gauge8_g25.2.2, gauge8_g26.2.2, gauge8_g27.2.2, gauge8_g28.2.2, gauge8_g29.2.2, gauge8_g30.2.2, gauge8_g31.2.2, gauge8_g32.2.2, gauge8_g33.2.2, gauge8_g34.2.2, gauge8_g35.2.2, gauge8_g36.2.2, gauge8_g37.2.2, gauge8_g38.2.2, gauge8_g39.2.2, gauge8_g40.2.2, gauge8_g41.2.2, gauge8_g42.2.2] <;> decide

theorem gauge_ok_T8 : ∀ p ∈ toricTight8G, p.1.admitted = true → p.1.gaugeOK p.2 = true := by
  unfold toricTight8G
  simp only [List.forall_mem_append]
  exact ⟨⟨⟨⟨⟨⟨⟨gaugeT8_g0.1, gaugeT8_g1.1⟩, gaugeT8_g2.1⟩, gaugeT8_g3.1⟩, gaugeT8_g4.1⟩, gaugeT8_g5.1⟩, gaugeT8_g6.1⟩, gaugeT8_g7.1⟩

theorem gauge_smooth_T8 : ∀ p ∈ toricTight8G, p.1.admitted = true → p.1.noForcedCusp = true → p.2 = [] := by
  unfold toricTight8G
  simp only [List.forall_mem_append]
  exact ⟨⟨⟨⟨⟨⟨⟨gaugeT8_g0.2.1, gaugeT8_g1.2.1⟩, gaugeT8_g2.2.1⟩, gaugeT8_g3.2.1⟩, gaugeT8_g4.2.1⟩, gaugeT8_g5.2.1⟩, gaugeT8_g6.2.1⟩, gaugeT8_g7.2.1⟩

theorem gauge_counts_T8 : algCounts toricTight8G = [256, 19, 69, 0, 0, 14, 0, 0, 0] := by
  unfold toricTight8G
  simp only [algCounts_append, gaugeT8_g0.2.2, gaugeT8_g1.2.2, gaugeT8_g2.2.2, gaugeT8_g3.2.2, gaugeT8_g4.2.2, gaugeT8_g5.2.2, gaugeT8_g6.2.2, gaugeT8_g7.2.2] <;> decide

theorem gauge_counts_small : algCounts toricSmallG = [5, 0, 1, 0, 0, 0, 0, 0, 0] := by decide +kernel

theorem gauge_counts_tight : algCounts toricTightG = [11, 0, 2, 0, 0, 0, 0, 0, 0] := by decide +kernel

theorem gauge_lists : Stmt.gauge_lists := by
  unfold Stmt.gauge_lists; decide +kernel

theorem gauge_ok_tables : Stmt.gauge_ok_tables := by
  unfold Stmt.gauge_ok_tables; decide +kernel

theorem gauge_ok_ray7 : Stmt.gauge_ok_ray7 := gauge_ok_7

theorem gauge_ok_ray8 : Stmt.gauge_ok_ray8 := gauge_ok_8

theorem gauge_ok_tight8 : Stmt.gauge_ok_tight8 := gauge_ok_T8

theorem gauge_admitted : Stmt.gauge_admitted := by
  unfold Stmt.gauge_admitted; decide +kernel

theorem gauge_counts : Stmt.gauge_counts := by
  unfold Stmt.gauge_counts
  refine ⟨gauge_counts_small, gauge_counts_7, gauge_counts_tight, gauge_counts_8, gauge_counts_T8, ?_⟩
  simp only [algCounts_append, gauge_counts_small, gauge_counts_7, gauge_counts_tight, gauge_counts_8, gauge_counts_T8] <;> decide

theorem gauge_smooth_none : Stmt.gauge_smooth_none := by
  unfold Stmt.gauge_smooth_none
  refine ⟨?_, gauge_smooth_8, gauge_smooth_T8⟩
  simp only [List.forall_mem_append]
  exact ⟨⟨by decide +kernel, gauge_smooth_7⟩, by decide +kernel⟩

theorem gauge_bundles : Stmt.gauge_bundles := by
  unfold Stmt.gauge_bundles; decide +kernel

end VacuaFilter
