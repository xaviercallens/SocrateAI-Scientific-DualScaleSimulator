/-
Vacua filter, Layer F -- FROZEN STATEMENTS for family VF-E4 (VF-J4).

Statements only, as propositions; proofs are in `ToricProofs.lean`. This file, `ToricDefs.lean` and
the generated `ToricData.lean` are listed in `vacua_filter/FROZEN.json`.

Status 2026-11-29: written by the session's author. **Not yet reviewed by the owner.**

What a proof certifies (tier A): for each of the 37 listed bases, the combinatorial facts of
`fanOK`; for every ray, wall and cone, the exact multiplicities of generic f and g (a witness
monomial and a matching lower bound); the examination of the leading coefficient where the orders
are (≥4, 5) or (3, ≥6); and that the verdict recorded for the base is the one these numbers give.
What it does NOT certify:
  * that the three fan facts make the fan complete (an argument outside Lean);
  * the rules themselves -- which orders are non-minimal, the Kodaira table -- which are literature;
  * anything about fluxes, the Euler number or the tadpole: none is treated here;
  * that the 37 bases are all the bases of any class: they are one small generated family.
A formal-layer exercise. Nothing here is scored against data.
-/
import VacuaFilter.ToricData

namespace VacuaFilter
namespace Stmt

/-- The orders-to-type table at its characteristic points. -/
def kodaira_table : Prop :=
  kodaira 0 0 = .I0 ∧ kodaira 1 1 = .II ∧ kodaira 1 2 = .III ∧ kodaira 2 2 = .IV ∧ kodaira 2 3 = .I0s
    ∧ kodaira 3 4 = .IVs ∧ kodaira 3 5 = .IIIs ∧ kodaira 4 5 = .IIs ∧ kodaira 4 6 = .nonMinimal

/-- 37 bases are listed. -/
def toric_count : Prop := toricBases.length = 37

/-- Every listed fan passes the three combinatorial checks. -/
def toric_fans : Prop := ∀ b ∈ toricBases, b.fanOK = true

/-- For every listed base, every stratum has a certificate, and every certificate is valid. -/
def toric_orders : Prop :=
  ∀ b ∈ toricBases, b.facesComplete = true ∧ ∀ f ∈ b.faces, b.faceOK f = true

/-- The leading coefficients are examined wherever they have to be, and each examination is valid. -/
def toric_residuals : Prop :=
  ∀ b ∈ toricBases, b.residComplete = true ∧ ∀ r ∈ b.resid, b.residOK r = true

/-- The verdict recorded for each base is the one its certified numbers give. -/
def toric_verdicts : Prop := ∀ b ∈ toricBases, b.admitted = b.minimal

/-- An admitted base has no non-minimal stratum and no vanishing leading coefficient. -/
def kodaira_minimal : Prop :=
  ∀ b ∈ toricBases, b.admitted = true →
    (∀ f ∈ b.faces, f.nonMinimal = false) ∧ (∀ r ∈ b.resid, r.unique = true)

/-- 25 of the 37 bases are admitted. -/
def toric_admitted_count : Prop := (toricBases.filter fun b => b.admitted).length = 25

/-- The Kodaira types over the toric divisors of every base are the ones listed in the data. -/
def toric_labels : Prop := toricBases.map Base.labels = toricLabels

end Stmt
end VacuaFilter
