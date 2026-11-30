/-
Vacua filter, Layer F -- FROZEN STATEMENTS for the flux layer on smooth Weierstrass elliptic fourfolds (VF-J5).

Status 2026-11-30: written by the session's author. **These statements are new: the owner's review of 2026-11-30 (VF-D12) covers the
statements frozen before them, not these.**

What a proof certifies (tier A): arithmetic identities between the pinned formulas (Sethi--Vafa--Witten: chi = 12 (24 + 30 c1^3);
int c2^2 = 480 + chi/3; Collinucci--Savelli: minimal flux, int c2^2 / 8 = chi/24 + 60), true for every integer c1^3; positivity of the D3
charge chi/24 = 12 + 15 c1^3 on every smooth-flagged base with an intersection table in this package; the D3 charge 972 and chi = 23328
over P^3; and the evenness of c2 - c1^2 against every toric divisor on every base with an intersection table in this package
(the finite form of Collinucci--Savelli's proposition).
What it does NOT certify: the pinned formulas themselves (tier L), that c2(Y)/2 is integral on the whole of H^4 (the literature proves it,
for smooth Weierstrass models with a section), anything about horizontal fluxes, resolved models or gauge algebras, or the vanishing of a
vertical flux as a class (positivity of int G^2 on self-dual fluxes is not read here).
-/
import VacuaFilter.ToricFluxDefs

namespace VacuaFilter
namespace Stmt

/-- int c2(Y)^2 = 576 + 120 c1^3 equals 480 + chi/3 for every value of c1^3 (chi from the Sethi--Vafa--Witten formula). -/
def flux_c2_squared : Prop := ∀ c : Int, 576 + 120 * c = 480 + eulerSVW c / 3

/-- chi/24 = 12 + 15 c1^3 is an integer for every c1^3: chi = 24 times it. -/
def flux_tadpole_integral : Prop := ∀ c : Int, eulerSVW c = 24 * tadpoleSVW c

/-- The minimal flux of Collinucci--Savelli: int c2^2 / 8 = chi/24 + 60. -/
def flux_minimal_flux : Prop := ∀ c : Int, (576 + 120 * c) / 8 = tadpoleSVW c + 60

/-- Over P^3 (c1^3 = 64): 972 D3-branes when G4 = 0, chi = 23328. -/
def flux_p3 : Prop := tadpoleSVW 64 = 972 ∧ eulerSVW 64 = 23328

/-- The D3 charge is positive on every smooth-flagged base with a table in the package. -/
def flux_tadpole_positive : Prop :=
  ∀ t ∈ toricInter ++ toricFanoInter ++ toricSmallInter, t.smooth = true → 0 < tadpoleSVW t.c1cube

/-- c2 - c1^2 is even against every toric divisor, on every base with a table in the package. -/
def flux_c2_even : Prop :=
  (∀ p ∈ toricBases.zip toricInter, p.2.c2c1Even p.1.rays.length = true)
    ∧ (∀ p ∈ toricFano.zip toricFanoInter, p.2.c2c1Even p.1.rays.length = true)
    ∧ (∀ p ∈ toricSmall.zip toricSmallInter, p.2.c2c1Even p.1.rays.length = true)

end Stmt
end VacuaFilter
