# Erratum (DRAFT, not published) — "T-duality alone" (T_duality_Alone.tex)

**Status: draft for the owner. Nothing is sent, uploaded or deposited. Any journal or Zenodo action needs the owner's explicit
confirmation.**

1. **Appendix listing (ll. 632–649), `HoloAlg.Phase4_IndexTheorem`.** The listing shows `axiom atiyah_singer_k3` and a theorem
   `gravitino_anomaly_cancellation` proved by `exact atiyah_singer_k3`. The theorem is the axiom restated; it is not a
   derivation. Moreover, in the source file the constants `pi_sq`, `int_tr_F_wedge_F` and `int_omega_wedge_omega_bar` are
   axioms whose Lean types reduce to `{R : Type} → R` (the field instances are dropped), so the file's axioms are inconsistent:
   `False` is derivable. The listing therefore certifies nothing, and the gravitino anomaly cancellation must be read as an
   assumption taken from the literature (Atiyah–Singer on K3), not as a kernel-checked result.
2. **Lean counts.** Statements that "83 theorems" were checked locally (including the SciPost cover letter) counted the theorems
   of `proofs/BuscherRules.lean` and `proofs/LeanscratchDB/HoloAlg.lean`. Both files were removed from the build on 2026-12-05
   (`audit/F6_RETRACTION_BUSCHER_HOLOALG_2026-12-05.md`). The Buscher involution has a kernel-checked replacement,
   `factorized_tduality_involution` in `lean_foundation/DualScaleFoundation/TDuality.lean`.
3. **Unaffected:** the numerical simulations and any statement that does not rely on these two Lean files. The owner should
   decide whether a fuller re-audit of the paper's Lean claims is wanted before the erratum is sent.

Numbers to fill in from the committed sources before sending: the exact theorem count after the removal (from the next CI
`lean_axiom_report` artifact), and the line numbers of the published PDF version.
