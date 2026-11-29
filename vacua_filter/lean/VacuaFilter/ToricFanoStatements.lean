/-
Vacua filter, Layer F -- FROZEN STATEMENTS on the Fano threefolds found by the blow-up generator
(VF-J4c).

Statements only; proofs are in `ToricFanoProofs.lean`. This file, `ToricFanoDefs.lean` and the
generated `ToricFanoData.lean` are listed in `vacua_filter/FROZEN.json`.

Status 2026-11-29: written by the session's author. **Not yet reviewed by the owner.**

What a proof certifies (tier A): 18 fans are listed; each passes the fan checks, has a certificate
for every stratum, has orders (0, 0) everywhere it matters, passes the Fano test (hence the
reflexivity certificate), and has a table of intersection numbers satisfying the defining relations;
their (Picard number, c₁³, Euler number by the formula) are, in order, the 18 triples printed in
Klemm–Lian–Roan–Yau, Tab. 6.1; and the 18 are pairwise non-isomorphic (separated by invariants).
What it does NOT certify:
  * that there are no other smooth toric Fano threefolds: that is the classification theorem
    (literature); Lean sees only the list it is given;
  * that the generator's closure under blow-ups is complete, or its isomorphism test (Python);
  * the Fano test as ampleness, the Euler formula, and its smoothness hypothesis (see the earlier files).
-/
import VacuaFilter.ToricFanoData

namespace VacuaFilter
namespace Stmt

/-- (Picard number, c₁³, χ of the Weierstrass fourfold) of the 18 smooth toric Fano threefolds, as
printed in Klemm–Lian–Roan–Yau, arXiv:hep-th/9701023, Tab. 6.1, in increasing order. -/
def publishedFano : List (Int × Int × Int) :=
  [(1, 64, 23328), (2, 54, 19728), (2, 54, 19728), (2, 56, 20448), (2, 62, 22608),
   (3, 44, 16128), (3, 46, 16848), (3, 48, 17568), (3, 48, 17568), (3, 50, 18288), (3, 50, 18288),
   (3, 52, 19008), (4, 40, 14688), (4, 42, 15408), (4, 44, 16128), (4, 46, 16848),
   (5, 36, 13248), (5, 36, 13248)]

/-- 18 fans, each with its table. -/
def fano_count : Prop := toricFano.length = 18 ∧ toricFanoInter.length = 18

/-- Every listed fan passes the three combinatorial checks. -/
def fano_fans : Prop := ∀ b ∈ toricFano, b.fanOK = true

/-- Every stratum of every listed base has a valid certificate. -/
def fano_orders : Prop :=
  ∀ b ∈ toricFano, b.facesComplete = true ∧ ∀ f ∈ b.faces, b.faceOK f = true

/-- No leading coefficient needs examining, the base is admitted, and no orders (≥1, ≥2) are forced. -/
def fano_smooth : Prop :=
  ∀ b ∈ toricFano, b.residComplete = true ∧ b.resid.length = 0 ∧ b.admitted = true ∧ b.minimal = true
    ∧ b.noForcedCusp = true

/-- Every listed fan passes the Fano test: its ray polytope is reflexive, with the cones as facets. -/
def reflexive_certified : Prop := ∀ b ∈ toricFano, b.fano = true

/-- Each table of intersection numbers satisfies the defining relations (with c₁·c₂ = 24). -/
def fano_intersections : Prop :=
  ∀ p ∈ toricFano.zip toricFanoInter, interOK p.1 p.2 = true ∧ p.2.smooth = true

/-- In order, (Picard number, c₁³, Euler number by the formula) are the 18 printed triples. -/
def fano_published : Prop :=
  (toricFano.zip toricFanoInter).map
      (fun p => ((p.1.rays.length : Int) - 3, p.2.c1cube, eulerSVW p.2.c1cube)) = publishedFano

/-- The 18 are pairwise non-isomorphic: numbering-independent invariants separate them. -/
def fano_distinct : Prop :=
  ((toricFano.zip toricFanoInter).map fun p => invariants p.1 p.2).eraseDups.length = 18

/-- The test can fail: of the 37 bases of the first family, only 7 pass it. -/
def fano_first_family : Prop := (toricBases.filter Base.fano).length = 7

end Stmt
end VacuaFilter
