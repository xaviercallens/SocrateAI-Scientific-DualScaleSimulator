/-
Vacua filter, Layer F -- FROZEN STATEMENTS on every fan with at most 6 rays found by the blow-up
generator (VF-J4d).

Statements only; proofs are in `ToricSmallProofs.lean`. This file, `ToricSmallDefs.lean` and the
generated `ToricSmallData.lean` are listed in `vacua_filter/FROZEN.json`.

Status 2026-11-30: written by the session's author. **Not yet reviewed by the owner.**

What a proof certifies (tier A): for each of the 53 listed fans, the fan checks, a certificate for
every stratum, the examination of leading coefficients, the verdict, the intersection numbers; the
counts stated; and that on these fans, and on the two earlier lists, the flag "no forced orders
(≥1, ≥2)" holds exactly when the weak Fano test passes.
What it does NOT certify:
  * that these 53 are all the smooth complete toric threefolds with at most 6 rays: they are what
    the generator's seeds and blow-ups reach, up to its isomorphism test (Python);
  * that "no forced orders" and "weak Fano" coincide in general: it is observed on the fans listed;
  * the rules, the formula and the geometric readings, as in the earlier files.
-/
import VacuaFilter.ToricSmallData

namespace VacuaFilter
namespace Stmt

/-- 53 fans, each with its table. -/
def small_count : Prop := toricSmall.length = 53 ∧ toricSmallInter.length = 53

/-- By number of rays: 1 with four, 8 with five, 44 with six. -/
def small_by_rays : Prop :=
  (toricSmall.filter fun b => b.rays.length == 4).length = 1
    ∧ (toricSmall.filter fun b => b.rays.length == 5).length = 8
    ∧ (toricSmall.filter fun b => b.rays.length == 6).length = 44

/-- Every listed fan passes the three combinatorial checks. -/
def small_fans : Prop := ∀ b ∈ toricSmall, b.fanOK = true

/-- Every stratum of every listed base has a valid certificate. -/
def small_orders : Prop :=
  ∀ b ∈ toricSmall, b.facesComplete = true ∧ ∀ f ∈ b.faces, b.faceOK f = true

/-- The leading coefficients are examined wherever they have to be. -/
def small_residuals : Prop :=
  ∀ b ∈ toricSmall, b.residComplete = true ∧ ∀ r ∈ b.resid, b.residOK r = true

/-- The verdict recorded for each base is the one its certified numbers give. -/
def small_verdicts : Prop := ∀ b ∈ toricSmall, b.admitted = b.minimal

/-- 50 admitted, 3 rejected. -/
def small_admitted_count : Prop := (toricSmall.filter fun b => b.admitted).length = 50

/-- Each table of intersection numbers satisfies the defining relations (with c₁·c₂ = 24), and the
flag is the stated condition. -/
def small_intersections : Prop :=
  ∀ p ∈ toricSmall.zip toricSmallInter, interOK p.1 p.2 = true ∧ p.2.smooth = p.1.noForcedCusp

/-- 12 pass the Fano test and 34 the weak one. -/
def small_fano_counts : Prop :=
  (toricSmall.filter Base.fano).length = 12 ∧ (toricSmall.filter Base.weakFano).length = 34

/-- Among the admitted bases: 6 carry a forced singular fibre; by type over a divisor, 2 of type III,
3 of type IV, 1 of type I₀*, and none of the others. -/
def small_types : Prop :=
  ((toricSmall.filter fun b => b.admitted && (b.labels.any fun x => x != .I0)).length = 6)
    ∧ countType toricSmall .III = 2 ∧ countType toricSmall .IV = 3 ∧ countType toricSmall .I0s = 1
    ∧ countType toricSmall .II = 0 ∧ countType toricSmall .IVs = 0 ∧ countType toricSmall .IIIs = 0
    ∧ countType toricSmall .IIs = 0

/-- On all three lists, "no forced orders (≥1, ≥2)" holds exactly when the weak Fano test passes. -/
def smooth_iff_weak_fano : Prop :=
  (∀ b ∈ toricSmall, b.noForcedCusp = b.weakFano)
    ∧ (∀ b ∈ toricBases, b.noForcedCusp = b.weakFano)
    ∧ (∀ b ∈ toricFano, b.noForcedCusp = b.weakFano)

end Stmt
end VacuaFilter
