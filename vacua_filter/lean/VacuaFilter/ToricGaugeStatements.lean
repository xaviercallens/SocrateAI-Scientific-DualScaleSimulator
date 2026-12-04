/-
Vacua filter, Layer F -- FROZEN STATEMENTS for the gauge algebras forced on the toric divisors (VF-J7).

Status 2026-12-04: written by the session's author. **New statements, not reviewed by the owner** (VF-D12 and VF-D15 cover earlier ones).

What a proof certifies (tier A): for every admitted fan of the lists (the first family, the fans with at most 6 rays, the 7- and 8-ray
fans certified by the first oracle, and those certified by cuts), the algebra recorded on each toric divisor is the one `gaugeRule`
gives from the certified orders and from valid certificates of the leading coefficients, with no divisor omitted; the counts by algebra;
no algebra on a fan with the smooth flag; the algebras of the P^1-bundles over P^2.
What it does NOT certify: the type-to-algebra table and its monodromy conditions (tier L, pinned); the generic-coefficient reading and
the tests on the adjacent curves ([D]); matter, abelian factors, or anything about the resolved fourfold.
-/
import VacuaFilter.ToricGaugeData

namespace VacuaFilter
namespace Stmt

/-- The lists carry the certified bases, in their order. -/
def gauge_lists : Prop :=
  (toricBasesG.map fun p => p.1.name) = toricBases.map (fun b => b.name)
    ∧ (toricSmallG.map fun p => p.1.name) = toricSmall.map (fun b => b.name)
    ∧ (toricTightG.map fun p => p.1.name) = toricTight.map (fun x => x.core.name)
    ∧ (toricRay7G.map fun p => p.1.name) = toricRay7.map (fun b => b.name)
    ∧ (toricRay8G.map fun p => p.1.name) = toricRay8.map (fun b => b.name)
    ∧ (toricTight8G.map fun p => p.1.name) = toricTight8.map (fun x => x.core.name)

/-- On every admitted fan of the first family, the small fans and the 7-ray fans certified by cuts, the recorded algebras are the rule's. -/
def gauge_ok_tables : Prop :=
  (∀ p ∈ toricBasesG, p.1.admitted = true → p.1.gaugeOK p.2 = true)
    ∧ (∀ p ∈ toricSmallG, p.1.admitted = true → p.1.gaugeOK p.2 = true)
    ∧ (∀ p ∈ toricTightG, p.1.admitted = true → p.1.gaugeOK p.2 = true)

/-- The same on the 7-ray fans certified by the first oracle. -/
def gauge_ok_ray7 : Prop := ∀ p ∈ toricRay7G, p.1.admitted = true → p.1.gaugeOK p.2 = true

/-- The same on the 8-ray fans certified by the first oracle. -/
def gauge_ok_ray8 : Prop := ∀ p ∈ toricRay8G, p.1.admitted = true → p.1.gaugeOK p.2 = true

/-- The same on the 8-ray fans certified by cuts. -/
def gauge_ok_tight8 : Prop := ∀ p ∈ toricTight8G, p.1.admitted = true → p.1.gaugeOK p.2 = true

/-- Admitted fans: 25 in the first family; 2879 generated ones (at most 6 rays, 7, 7 by cuts, 8, 8 by cuts). -/
def gauge_admitted : Prop :=
  admCount toricBasesG = 25
    ∧ admCount (toricSmallG ++ toricRay7G ++ toricTightG ++ toricRay8G ++ toricTight8G) = 2879

/-- Divisors by algebra (su2, su3, g2, so7, so8, f4, e6, e7, e8) on the admitted generated fans, per list and in all. -/
def gauge_counts : Prop :=
  algCounts toricSmallG = [5, 0, 1, 0, 0, 0, 0, 0, 0]
    ∧ algCounts toricRay7G = [50, 4, 20, 0, 2, 4, 0, 0, 0]
    ∧ algCounts toricTightG = [11, 0, 2, 0, 0, 0, 0, 0, 0]
    ∧ algCounts toricRay8G = [507, 46, 251, 0, 44, 84, 2, 0, 0]
    ∧ algCounts toricTight8G = [256, 19, 69, 0, 0, 14, 0, 0, 0]
    ∧ algCounts (toricSmallG ++ toricRay7G ++ toricTightG ++ toricRay8G ++ toricTight8G) = [829, 69, 343, 0, 46, 102, 2, 0, 0]

/-- No algebra on an admitted fan with the smooth flag. -/
def gauge_smooth_none : Prop :=
  (∀ p ∈ toricSmallG ++ toricRay7G ++ toricTightG, p.1.admitted = true → p.1.noForcedCusp = true → p.2 = [])
    ∧ (∀ p ∈ toricRay8G, p.1.admitted = true → p.1.noForcedCusp = true → p.2 = [])
    ∧ (∀ p ∈ toricTight8G, p.1.admitted = true → p.1.noForcedCusp = true → p.2 = [])

/-- P(O + O(n)) over P^2, n = 0..20: admitted or not, and the algebras (Morrison-Taylor 1412.6112v4 section 5.1 prints su2 (4), g2 (5),
so8 (6), f4 (7, 8), e6 (9), e7 (10-12), e8 (18), none for 0-3). -/
def gauge_bundles : Prop :=
  ((toricBasesG.filter fun p => ["P1_bundle_over_P2_n0", "P1_bundle_over_P2_n1", "P1_bundle_over_P2_n2", "P1_bundle_over_P2_n3", "P1_bundle_over_P2_n4", "P1_bundle_over_P2_n5", "P1_bundle_over_P2_n6", "P1_bundle_over_P2_n7", "P1_bundle_over_P2_n8", "P1_bundle_over_P2_n9", "P1_bundle_over_P2_n10", "P1_bundle_over_P2_n11", "P1_bundle_over_P2_n12", "P1_bundle_over_P2_n13", "P1_bundle_over_P2_n14", "P1_bundle_over_P2_n15", "P1_bundle_over_P2_n16", "P1_bundle_over_P2_n17", "P1_bundle_over_P2_n18", "P1_bundle_over_P2_n19", "P1_bundle_over_P2_n20"].contains p.1.name).map fun p => (p.1.name, p.1.admitted, p.2.map GDiv.alg))
    = [("P1_bundle_over_P2_n0", true, []), ("P1_bundle_over_P2_n1", true, []), ("P1_bundle_over_P2_n2", true, []), ("P1_bundle_over_P2_n3", true, []), ("P1_bundle_over_P2_n4", true, [.su2]), ("P1_bundle_over_P2_n5", true, [.g2]), ("P1_bundle_over_P2_n6", true, [.so8]), ("P1_bundle_over_P2_n7", true, [.f4]), ("P1_bundle_over_P2_n8", true, [.f4]), ("P1_bundle_over_P2_n9", true, [.e6]), ("P1_bundle_over_P2_n10", true, [.e7]), ("P1_bundle_over_P2_n11", true, [.e7]), ("P1_bundle_over_P2_n12", true, [.e7]), ("P1_bundle_over_P2_n13", false, []), ("P1_bundle_over_P2_n14", false, []), ("P1_bundle_over_P2_n15", false, []), ("P1_bundle_over_P2_n16", false, []), ("P1_bundle_over_P2_n17", false, []), ("P1_bundle_over_P2_n18", true, [.e8]), ("P1_bundle_over_P2_n19", false, []), ("P1_bundle_over_P2_n20", false, [])]

end Stmt
end VacuaFilter
