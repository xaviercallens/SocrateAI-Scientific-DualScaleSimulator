/-
Vacua filter, Layer F -- FROZEN STATEMENTS on the intersection numbers of the 3563 generated fans with 8 rays that the first oracle
certified (VF-J6). Statements only; proofs are in `ToricRay8InterProofs.lean`. This file, the generated `ToricRay8InterData.lean` and
the definitions `ToricRayInterDefs.lean` are listed in `vacua_filter/FROZEN.json`.

Status 2026-11-30: written by the session's author. **These statements are new: the owner's review of 2026-11-30 (VF-D12) covers the
statements frozen before them, not these.**

What a proof certifies (tier A): for each of the 3563 listed fans, the table built from the data satisfies the frozen defining relations
`interOK` (symmetry, the cones, walls, the linear relations of the rays, c1^3 as stated, c1 c2 = 24); the flag equals the condition
`noForcedCusp`; the D3 charge 12 + 15 c1^3 is positive on the flagged fans (343 of them); c2 - c1^2 is even against every toric divisor.
What it does NOT certify: that the Weierstrass model over a flagged base is smooth (a necessary condition only); the pinned formulas
(tier L); the entries on three distinct indices, which are read off the cones by definition; anything about fluxes beyond the finite
parity form of Collinucci--Savelli's proposition.
-/
import VacuaFilter.ToricRay8InterData

namespace VacuaFilter
namespace Stmt

/-- 3563 fans with data, in the order of `toricRay8`. -/
def ray8i_count : Prop := toricRay8I.length = 3563 ∧ (toricRay8I.map fun p => p.1.name) = toricRay8.map fun b => b.name

/-- Every table built from the data satisfies the frozen check `interOK`. -/
def ray8i_inter_ok : Prop := ∀ p ∈ toricRay8I, interOK p.1 (p.2.toInter p.1) = true

/-- The flag `smooth` is the condition `noForcedCusp` of the certified multiplicities. -/
def ray8i_smooth_flags : Prop := ∀ p ∈ toricRay8I, p.2.smooth = p.1.noForcedCusp

/-- 343 of the 3563 fans are flagged. -/
def ray8i_smooth_count : Prop := (toricRay8I.filter fun p => p.2.smooth).length = 343

/-- On the flagged fans the D3 charge 12 + 15 c1^3 is positive. -/
def ray8i_tadpole_positive : Prop := ∀ p ∈ toricRay8I, p.2.smooth = true → 0 < tadpoleSVW p.2.c1cube

/-- c2 - c1^2 is even against every toric divisor (the finite form of Collinucci--Savelli's proposition). -/
def ray8i_c2_even : Prop := ∀ p ∈ toricRay8I, (p.2.toInter p.1).c2c1Even p.1.rays.length = true

/-- A flagged fan is an admitted one. -/
def ray8i_smooth_admitted : Prop :=
  ∀ p ∈ toricRay8I, p.2.smooth = true → p.1.admitted = true

end Stmt
end VacuaFilter
