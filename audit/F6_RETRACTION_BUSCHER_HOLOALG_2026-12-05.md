# F6 retraction — `proofs/BuscherRules.lean` and `proofs/LeanscratchDB/HoloAlg.lean` (2026-12-05)

**Owner's decision (2026-12-05):** « Sortir du build + note F6 ». Both libraries are removed from `lakefile.lean`. The files
stay in the repository for the record, with a dated header. Nothing is deleted.

## What was found
The cross-repository axiom inventory (LeanMaster `docs/AXIOM_INVENTORY_2026-12-05.md`, PR #11, §3.4–3.5) found that **8 axioms
of these two files each derive `False`**:

| file | axioms | mechanism |
|---|---|---|
| `BuscherRules.lean` | `inv_inv`, `buscher_cross_inv`, `buscher_gmunu_inv`, `buscher_Bmunu_inv`, `Phi_inv` | quantified over every type with a division; `Nat` and `Int` division refute them |
| `HoloAlg.lean` | `pi_sq`, `int_tr_F_wedge_F`, `int_omega_wedge_omega_bar` | declared under `variable {R : Type} [...]`; an axiom keeps only the variables its type mentions, so `pi_sq : {R : Type} → R`, refuted at `R := Empty` |

`inv_inv` and `Phi_inv` were already flagged as inconsistent in `audit/physics_claims_ledger.md`; the other six are new. Three
were re-derived independently by the coordinator, with `lean` v4.34.0-rc2 alone, on verbatim copies of the statements:
(*Dated addition, 2026-12-05, later the same day: the other five — `buscher_gmunu_inv`, `buscher_Bmunu_inv`, `Phi_inv`,
`int_tr_F_wedge_F`, `int_omega_wedge_omega_bar` — were also re-derived by the coordinator, so all eight are independently
confirmed; the Lean text is in `papers/T-dulaity alone/ERRATUM_DRAFT_2026-12-05.md` §B.*)

```lean
axiom inv_inv {F : Type} [Div F] [OfNat F 1] (x : F) : 1 / (1 / x) = x
theorem bad1 : False := by have h := @inv_inv Nat _ _ 2; exact absurd h (by decide)
axiom buscher_cross_inv {F : Type} [Div F] [Neg F] [OfNat F 1] (x y : F) : -(-x / y) / (1 / y) = x
theorem bad2 : False := by have h := @buscher_cross_inv Int _ _ _ 1 0; exact absurd h (by decide)
variable {R : Type}
axiom pi_sq : R
theorem bad3 : False := (pi_sq : Empty).elim
-- #print axioms: bad1 [inv_inv], bad2 [buscher_cross_inv], bad3 [pi_sq]; exit 0
```

The other 19 HoloAlg axioms were not tested. `gravitino_anomaly_cancellation` is proved by `exact atiyah_singer_k3`, an axiom that
restates it.

## What this retracts
- Every theorem of these two files that depends on one of these axioms is **vacuous**. Before this note, the files were default
  build targets and their theorems were counted in "83 theorems" (ROADMAP, cover letters).
- `leanflow/bridge/lean_ipc.py::verify_tadpole_budget` reported `lean_verified = True` whenever `HoloAlg.lean` existed, with the
  certificate `SocrateAI.StringTheory.AtiyahSingerK3.tadpole_bound_certified`. No Lean check was ever run there. It now reports
  `lean_verified = False`, `certificate = None`, `lean_status = "retracted_2026-12-05_holoalg_inconsistent_axioms"`, and
  `tests/test_phase2_leanflow.py` asserts this. The budget inequality itself is Python arithmetic and is unaffected.
- The published `papers/T-dulaity alone/T_duality_Alone.tex` prints `atiyah_singer_k3` and `gravitino_anomaly_cancellation`
  (ll. 632–649). An erratum is drafted in `papers/T-dulaity alone/ERRATUM_DRAFT_2026-12-05.md`. It is **not** published; any
  Zenodo or journal action needs the owner's explicit confirmation.

## What stays
- `lean_foundation/DualScaleFoundation/TDuality.lean` (`factorized_tduality_involution`) is the kernel-checked replacement for the
  Buscher involution, and is unaffected.
- The `vacua_filter` Lean layer declares no axiom and is unaffected.
