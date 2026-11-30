/-
Vacua filter, Layer F -- DEFINITION for the flux layer (VF-J5; frozen with the statements).

`Inter.c2c1Even` is the finite form of Collinucci--Savelli's proposition (arXiv:1011.6388, LITERATURE_PINS.md section 6) on a table of
intersection numbers of a smooth complete toric threefold: for every toric divisor D_i, the number
  int c2 D_i - int c1^2 D_i = sum_{j<k} kappa(i,j,k) - sum_{j,k} kappa(i,j,k)
is even (c2 = sum_{j<k} D_j D_k and c1 = sum_j D_j for a toric variety). That this makes c2(Y)/2 integral on the vertical classes of a
smooth Weierstrass fourfold is the literature (tier L), not proved here.
-/
import VacuaFilter.ToricInterData
import VacuaFilter.ToricFanoData
import VacuaFilter.ToricSmallData

namespace VacuaFilter

def Inter.c2c1Even (t : Inter) (n : Nat) : Bool :=
  allRange n fun i =>
    (sumRange n (fun j => sumRange n (fun k => if j < k then t.k i j k else 0))
      - sumRange n (fun j => sumRange n (fun k => t.k i j k))) % 2 == 0

end VacuaFilter
