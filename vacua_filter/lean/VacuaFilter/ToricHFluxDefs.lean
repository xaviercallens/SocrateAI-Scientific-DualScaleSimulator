/-
Vacua filter, Layer F -- DEFINITIONS for horizontal flux (VF-J8; frozen with the statements).

For a table of triple intersection numbers of a smooth complete toric threefold with n rays, `Inter.hfluxT t n i` is
T_i = 6 int c1^2 D_i - int c1 D_i^2 = int c1 D_i (6 c1 - D_i): the tadpole (1/2) int G^2 of one unit of the flux of Braun-Collinucci-
Valandro (arXiv:1107.5337v3, (4.27)) with [rho] = D_i, at the locus a6 = rho tau (LITERATURE_PINS.md section 8). `Inter.hfluxOK`: every
T_i is at least 0 and at most chi/24 = 12 + 15 c1^3, the budget of any supersymmetric flux without anti-D3-branes (Gukov-Vafa-Witten
(2.6)-(2.7)). That BCV's tuned model is smooth and that the flux is primitive are not checked (tier L and a derivation).
`hfluxZerosI l`: the number of (flagged fan, toric divisor) with T_i = 0 on a list of fans with sparse data (VF-J6).
-/
import VacuaFilter.ToricRayInterDefs

namespace VacuaFilter

def Inter.hfluxT (t : Inter) (n i : Nat) : Int :=
  6 * sumRange n (fun j => sumRange n fun k => t.k i j k) - sumRange n (fun k => t.k i i k)

def Inter.hfluxOK (t : Inter) (n : Nat) : Bool :=
  allRange n fun i => decide (0 ≤ t.hfluxT n i) && decide (t.hfluxT n i ≤ tadpoleSVW t.c1cube)

def Inter.hfluxZeros (t : Inter) (n : Nat) : Nat :=
  ((List.range n).filter fun i => t.hfluxT n i == 0).length

def hfluxZerosI (l : List (Base × InterS)) : Nat :=
  (l.map fun p => if p.2.smooth then (p.2.toInter p.1).hfluxZeros p.1.rays.length else 0).sum

end VacuaFilter
