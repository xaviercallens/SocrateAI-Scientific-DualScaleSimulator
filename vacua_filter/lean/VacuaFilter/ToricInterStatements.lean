/-
Vacua filter, Layer F -- FROZEN STATEMENTS on the intersection numbers of the toric bases and the
Euler number formula (VF-J4b).

Statements only; proofs are in `ToricInterProofs.lean`. This file, `ToricInterDefs.lean` and the
generated `ToricInterData.lean` are listed in `vacua_filter/FROZEN.json`.

Status 2026-11-29: written by the session's author. **Not yet reviewed by the owner.**

What a proof certifies (tier A): for each of the 37 bases, a table of triple intersection numbers
satisfying the defining relations, its c₁³, and c₁·c₂ = 24; the flag `smooth` equals
`noForcedCusp`; the arithmetic of the Euler formula on the flagged bases; the four numbers for P³.
What it does NOT certify:
  * that the generic Weierstrass model over a flagged base is smooth (a necessary condition only);
  * the Euler formula itself (literature), nor that the fourfold has the Hodge numbers quoted for
    P³ (literature: Klemm–Lian–Roan–Yau) -- only that those numbers satisfy χ = 6(8 + h¹¹ + h³¹ − h²¹);
  * anything about fluxes: `cy4_tadpole` is the budget χ/24 with no flux, not a quantisation condition.
-/
import VacuaFilter.ToricInterData

namespace VacuaFilter
namespace Stmt

/-- One table per base, each satisfying the defining relations, with c₁·c₂ = 24. -/
def toric_intersections : Prop :=
  toricInter.length = toricBases.length ∧ ∀ p ∈ toricBases.zip toricInter, interOK p.1 p.2 = true

/-- The flag `smooth` is the condition `noForcedCusp` of the certified multiplicities. -/
def toric_smooth_flags : Prop :=
  ∀ p ∈ toricBases.zip toricInter, p.2.smooth = p.1.noForcedCusp

/-- 9 of the 37 bases are flagged. -/
def toric_smooth_count : Prop := (toricInter.filter fun t => t.smooth).length = 9

/-- A flagged base is an admitted one. -/
def toric_smooth_admitted : Prop :=
  ∀ p ∈ toricBases.zip toricInter, p.2.smooth = true → p.1.admitted = true

/-- On the flagged bases: χ is 24 times χ/24, and χ/24 is a positive integer. -/
def cy4_tadpole : Prop :=
  ∀ t ∈ toricInter, t.smooth = true →
    eulerSVW t.c1cube = 24 * tadpoleSVW t.c1cube ∧ 0 < tadpoleSVW t.c1cube

/-- Values printed in Klemm–Lian–Roan–Yau, arXiv:hep-th/9701023, Tab. 6.1 (Weierstrass fibre), for
six of the flagged bases: (position in the list, c₁³, χ, h¹¹, h³¹), with h²¹ = 0. Positions:
0 = P³, 1 = (P¹)³, 2, 3, 4 = the P¹-bundles over P² with n = 0, 1, 2, 24 = F₁ × P¹. -/
def publishedKLRY : List (Nat × Int × Int × Int × Int) :=
  [(0, 64, 23328, 2, 3878), (1, 48, 17568, 4, 2916), (2, 54, 19728, 3, 3277),
   (3, 56, 20448, 3, 3397), (4, 62, 22608, 3, 3757), (24, 48, 17568, 4, 2916)]

/-- For each of them: the base is flagged, its certified c₁³ is the printed one, the formula gives
the printed χ, and the printed Hodge numbers satisfy χ = 6(8 + h¹¹ + h³¹ − h²¹). -/
def cy4_euler_published : Prop :=
  ∀ r ∈ publishedKLRY,
    (toricInter[r.1]?.map fun t => (t.c1cube, t.smooth)) = some (r.2.1, true)
      ∧ eulerSVW r.2.1 = r.2.2.1
      ∧ r.2.2.1 = 6 * (8 + r.2.2.2.1 + r.2.2.2.2 - 0)

/-- The fibration over P³: c₁³ = 64, χ = 23328 = 6(8 + 2 + 3878 − 0), χ/24 = 972. -/
def cy4_euler_P3 : Prop :=
  toricInter.head?.map (fun t => t.c1cube) = some 64
    ∧ eulerSVW 64 = 23328 ∧ (23328 : Int) = 6 * (8 + 2 + 3878 - 0) ∧ tadpoleSVW 64 = 972

end Stmt
end VacuaFilter
