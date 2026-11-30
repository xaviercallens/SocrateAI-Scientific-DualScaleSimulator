/-
Vacua filter, Layer F -- DEFINITION for the fans certified by the first oracle at 7 and 8 rays (VF-J4f; frozen with the statements).

`Base.rayOK` collects the checks of `ToricStatements.lean` for one base: the fan; a certificate for every stratum, each valid; the
leading coefficients examined where they have to be, each valid; and the recorded verdict equal to the one the certified numbers give.
-/
import VacuaFilter.ToricDefs

namespace VacuaFilter

def Base.rayOK (b : Base) : Bool :=
  b.fanOK && b.facesComplete && b.faces.all b.faceOK && b.residComplete && b.resid.all b.residOK && (b.admitted == b.minimal)

end VacuaFilter
