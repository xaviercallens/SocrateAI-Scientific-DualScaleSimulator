/-
Vacua filter, Layer F -- FROZEN STATEMENTS for the K3 × K3 flux rows (VF-J3).

Statements only, as propositions; proofs are in `K3K3Proofs.lean`. This file, `K3K3Defs.lean` and
the generated `K3K3Data.lean` are listed in `vacua_filter/FROZEN.json`.

Status 2026-11-29: written by the session's author. **Not yet reviewed by the owner.**

What a proof certifies (tier A): each of the 56 listed rows carries a witness matrix satisfying the
arithmetic conditions of `FluxRow.ok`; the rows are distinct and canonically written; the counts
stated. What it does NOT certify:
  * **completeness** -- that there is no other row. That rests on an exhaustive search in Python
    inside a box whose sufficiency is a separate argument (tier B, `tools/k3k3_census.py`);
  * that a witness matrix is a supersymmetric flux on K3 × K3 (literature, tier L).
These rows are a bench for this layer. They are not a gate and are never scored. Every reduced class
with D ≤ 24 occurs in some row, so the list selects no surface.
-/
import VacuaFilter.K3K3Data

namespace VacuaFilter
namespace Stmt

/-- χ(K3 × K3)/24 = 24·24/24 = 24: the tadpole budget. -/
def flux_tadpole : Prop := (24 * 24 : Nat) / 24 = 24

/-- 56 rows are listed. -/
def flux_rows_count : Prop := fluxRows.length = 56

/-- Every listed row carries a valid certificate. -/
def flux_rows_certified : Prop := ∀ r ∈ fluxRows, r.ok = true

/-- Every listed pair is in canonical form. -/
def flux_rows_canonical : Prop := ∀ r ∈ fluxRows, r.canonical = true

/-- No (flux, pair) is listed twice. -/
def flux_rows_distinct : Prop := (fluxRows.map FluxRow.key).eraseDups.length = 56

/-- 13 rows saturate the tadpole. -/
def flux_24_count : Prop := (fluxRows.filter fun r => r.flux == 24).length = 13

/-- Among 1, …, 24 the flux values with no listed row are exactly 1, 2, 5, 10, 13, 17. -/
def flux_values_absent : Prop :=
  (List.range 25).filter (fun n => decide (0 < n) && !(fluxRows.any fun r => r.flux == n))
    = [1, 2, 5, 10, 13, 17]

end Stmt
end VacuaFilter
