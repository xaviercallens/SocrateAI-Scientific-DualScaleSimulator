/-
Vacua filter, Layer F -- FROZEN STATEMENTS on the 3563 generated fans with 8 rays that the first oracle certified (VF-J4f).

Statements only; proofs are in `ToricRay8Proofs.lean`. This file and the generated `ToricRay8Data.lean` are listed in
`vacua_filter/FROZEN.json`; the definition `Base.rayOK` is in `ToricRayDefs.lean`.

Status 2026-11-30: written by the session's author. **These statements are new: the owner's review of 2026-11-30 (VF-D12) covers the
statements frozen before them, not these.**

What a proof certifies (tier A): for each of the listed fans, the fan checks; the multiplicity of generic f and g on every stratum, with
a witness monomial and a lower-bound combination; the examination of leading coefficients; the verdict; and the counts stated.
What it does NOT certify: that the list is all the 8-ray fans the generator reaches (the Python survey's list, and the generator is not
a classification); the rules (non-minimal orders, Kodaira table); intersection numbers or smoothness flags for these fans.
-/
import VacuaFilter.ToricRay8Data
import VacuaFilter.ToricSmallDefs

namespace VacuaFilter
namespace Stmt

/-- 3563 fans, all with 8 rays. -/
def ray8_count : Prop := toricRay8.length = 3563 ∧ (toricRay8.filter fun b => b.rays.length == 8).length = 3563

/-- Every listed fan passes the whole check: fan, every stratum, leading coefficients, verdict. -/
def ray8_ok : Prop := ∀ b ∈ toricRay8, b.rayOK = true

/-- 2198 admitted, 1365 rejected. -/
def ray8_admitted_count : Prop := (toricRay8.filter fun b => b.admitted).length = 2198

/-- Among the admitted: 917 carry a forced singular fibre; counts of toric divisors by type. -/
def ray8_types : Prop :=
  ((toricRay8.filter fun b => b.admitted && (b.labels.any fun k => k != .I0)).length = 917)
    ∧ countType toricRay8 .III = 160 ∧ countType toricRay8 .IV = 393 ∧ countType toricRay8 .I0s = 295
    ∧ countType toricRay8 .II = 5 ∧ countType toricRay8 .IVs = 86 ∧ countType toricRay8 .IIIs = 0
    ∧ countType toricRay8 .IIs = 0

end Stmt
end VacuaFilter
