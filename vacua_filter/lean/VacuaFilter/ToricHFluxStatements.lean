/-
Vacua filter, Layer F -- FROZEN STATEMENTS for horizontal flux on the smooth-flagged bases (VF-J8).

Status 2026-12-04: written by the session's author. **New statements, not reviewed by the owner** (VF-D12 and VF-D15 cover earlier ones).

What a proof certifies (tier A): on every smooth-flagged base with a table in the package, for every toric divisor D_i,
0 <= T_i <= chi/24 with T_i = int c1 D_i (6 c1 - D_i); the number of divisors with T_i = 0 on each list; T_i = 92 on P^3.
What it does NOT certify: that a horizontal flux exists (it needs a special complex structure, BCV p.13 -- not decidable from the base),
that BCV's tuned model is smooth, that the flux is primitive, the formulas (tier L), or anything for [rho] other than a toric divisor.
-/
import VacuaFilter.ToricHFluxDefs
import VacuaFilter.ToricRay8InterData

namespace VacuaFilter
namespace Stmt

/-- On the bases of the first family, the Fano list and the small fans: every flagged base fits one unit of BCV flux on every toric divisor. -/
def hflux_budget_tables : Prop :=
  (∀ p ∈ toricBases.zip toricInter, p.2.smooth = true → p.2.hfluxOK p.1.rays.length = true)
    ∧ (∀ p ∈ toricFano.zip toricFanoInter, p.2.smooth = true → p.2.hfluxOK p.1.rays.length = true)
    ∧ (∀ p ∈ toricSmall.zip toricSmallInter, p.2.smooth = true → p.2.hfluxOK p.1.rays.length = true)

/-- The same on the 7-ray fans. -/
def hflux_budget_ray7 : Prop := ∀ p ∈ toricRay7I, p.2.smooth = true → (p.2.toInter p.1).hfluxOK p.1.rays.length = true

/-- The same on the 8-ray fans. -/
def hflux_budget_ray8 : Prop := ∀ p ∈ toricRay8I, p.2.smooth = true → (p.2.toInter p.1).hfluxOK p.1.rays.length = true

/-- Divisors with T_i = 0 on the flagged bases, per list: 1, 0, 5, 17, 112. -/
def hflux_zero_counts : Prop :=
  ((toricBases.zip toricInter).map fun p => if p.2.smooth then p.2.hfluxZeros p.1.rays.length else 0).sum = 1
    ∧ ((toricFano.zip toricFanoInter).map fun p => if p.2.smooth then p.2.hfluxZeros p.1.rays.length else 0).sum = 0
    ∧ ((toricSmall.zip toricSmallInter).map fun p => if p.2.smooth then p.2.hfluxZeros p.1.rays.length else 0).sum = 5
    ∧ hfluxZerosI toricRay7I = 17
    ∧ hfluxZerosI toricRay8I = 112

/-- On P^3 each toric divisor gives T = 4 . 1 . 23 = 92; with chi/24 = 972, at most 3 units. -/
def hflux_p3 : Prop :=
  (toricInter.head?.map fun t => (List.range 4).map (t.hfluxT 4)) = some [92, 92, 92, 92] ∧ 3 * 3 * 92 ≤ tadpoleSVW 64 ∧ tadpoleSVW 64 < 4 * 4 * 92

end Stmt
end VacuaFilter
