/-
Vacua filter, Layer F -- FROZEN STATEMENTS on the 341 generated fans with 7 rays that the first oracle certified (VF-J4f).

Statements only; proofs are in `ToricRay7Proofs.lean`. This file and the generated `ToricRay7Data.lean` are listed in
`vacua_filter/FROZEN.json`; the definition `Base.rayOK` is in `ToricRayDefs.lean`.

Status 2026-11-30: written by the session's author. **These statements are new: the owner's review of 2026-11-30 (VF-D12) covers the
statements frozen before them, not these.**

What a proof certifies (tier A): for each of the listed fans, the fan checks; the multiplicity of generic f and g on every stratum, with
a witness monomial and a lower-bound combination; the examination of leading coefficients; the verdict; and the counts stated.
What it does NOT certify: that the list is all the 7-ray fans the generator reaches (the Python survey's list, and the generator is not
a classification); the rules (non-minimal orders, Kodaira table); intersection numbers or smoothness flags for these fans.
-/
import VacuaFilter.ToricRay7Data
import VacuaFilter.ToricSmallDefs

namespace VacuaFilter
namespace Stmt

/-- 341 fans, all with 7 rays. -/
def ray7_count : Prop := toricRay7.length = 341 ∧ (toricRay7.filter fun b => b.rays.length == 7).length = 341

/-- Every listed fan passes the whole check: fan, every stratum, leading coefficients, verdict. -/
def ray7_ok : Prop := ∀ b ∈ toricRay7, b.rayOK = true

/-- 273 admitted, 68 rejected. -/
def ray7_admitted_count : Prop := (toricRay7.filter fun b => b.admitted).length = 273

/-- Among the admitted: 80 carry a forced singular fibre; counts of toric divisors by type. -/
def ray7_types : Prop :=
  ((toricRay7.filter fun b => b.admitted && (b.labels.any fun k => k != .I0)).length = 80)
    ∧ countType toricRay7 .III = 14 ∧ countType toricRay7 .IV = 40 ∧ countType toricRay7 .I0s = 22
    ∧ countType toricRay7 .II = 0 ∧ countType toricRay7 .IVs = 4 ∧ countType toricRay7 .IIIs = 0
    ∧ countType toricRay7 .IIs = 0

end Stmt
end VacuaFilter
