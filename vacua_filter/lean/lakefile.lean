import Lake
open Lake DSL

-- Vacua filter, Layer F. A separate Lake package: the repository's root lakefile.lean, proofs/
-- and CI do not see it. No dependency yet; VF-J1 decides how Mathlib is brought in.
package vacua_filter

@[default_target]
lean_lib VacuaFilter
