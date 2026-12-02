# VF-J6 — intersection numbers of the 7- and 8-ray fans in Lean (2026-11-30 to 2026-12-01, overnight)

Status: formal layer only. Done on the owner's "continue the loop during the night" (then "continue"), read as: nothing on the translation or judge side moves,
because VF-J0's freeze is pending and the loop register is a draft (`README.md` §5: one step is not taken before the previous exit is met). **No data is
evaluated, nothing is scored, nothing here is a prediction.** The statements of this step are **new**: the owner's review of 2026-11-30 (VF-D12) covers the
statements frozen before them, not these.

## 1. What this step closes

`VF_J5_REPORT.md` §5 listed a gap: the 3 904 fans with 7 and 8 rays that the first oracle certifies (VF-J4f) had no table of intersection numbers in Lean, so the
flux statements in Lean covered only the bases that had one, and the Python results covered the rest. Here every one of those fans has a table, a smoothness
flag, and the parity check of Collinucci–Savelli's proposition, all checked in the kernel.

## 2. What is in Lean (`ToricRayInterDefs`, `ToricRay{7,8}Inter{Data,Statements,ProofsG*,Proofs}.lean`)

**Sparse data.** In the table κ(i,j,k) = D_i·D_j·D_k of a smooth complete toric threefold, the entries with three distinct indices are fixed by the cones (1 on a
cone, 0 otherwise); only κ(i,i,j) and κ(i,i,i) carry information. The data holds, for each fan, c₁³, the flag, and those entries (the n×n matrix A and the vector D).
`InterS.k` reads the other entries off the sorted cones — **a definition, not a check** — and `InterS.toInter` builds the full table, to which the **frozen
`interOK` of `ToricInterDefs.lean` applies unchanged**: symmetry, cones, walls, the linear relations of the rays, c₁³ as stated, c₁·c₂ = 24. The linear
relations are what constrain A and D given the cones.

**Statements** (per ray number, 7 and 8; each over all fans, in the order of the data of VF-J4f):

| statement | 7 rays | 8 rays |
|---|---|---|
| fans with data, names equal to those of `toricRay{n}` | 341 | 3 563 |
| every built table satisfies `interOK` | all | all |
| the flag equals `noForcedCusp` (no stratum with forced orders ≥ (1, 2)) | all | all |
| flagged fans | 85 | 343 |
| a flagged fan is an admitted one | all | all |
| D3 charge 12 + 15 c₁³ positive on the flagged fans | all | all |
| c₂ − c₁² even against every toric divisor | all | all |

The flagged counts are those of the Python flux survey (`VF_J5_REPORT.md` §2: 85 and 343): the 682 fans that needed cut proofs contribute none, and the 34 flagged fans
with at most 6 rays are in the earlier 53-fan table. So **every one of the 462 smooth-flagged fans now has its flux check in Lean**; the check for the 34 is the earlier one
(`flux_tadpole_positive`, `flux_c2_even`), the other 428 are new.

**Layout** (as in VF-J4f): blocks of 12 fans, groups of 84, one proof module per group chained by imports, an assembling module; 5 + 43 groups. One group takes about
2 minutes and up to 13 GB; the whole eight-ray chain takes about 1.6 hours to build.

## 3. Gates, as measured on 2026-12-01 (`python3 vacua_filter/tools/lean_gate.py`)

All exit codes read from the run: the thirteen generator checks 0 (the new inter generator regenerates all 55 files byte for byte, and its self-test passes); `lake build` 0
(155 jobs); no `sorry` 0; axiom audit 0, **199 theorems audited, 0 failing** (the earlier 135 and 64 new ones: 48 group theorems and 16 assembled statements); lock 0.

**Negative controls** (`--negative-control --reuse-cache`, the `sorry` control red as designed: G1 0, G2 1, G3 1; with one failing theorem, the control itself: 149 audited in the seven-ray-only run, 200 in the final one):
eight mutations, each makes `lake build` exit 1 — a false fan count (342 and 3 564), a false flagged count (86 and 344), a tampered κ entry in the seven- and in the eight-ray data, the flag check inverted, the builder reading the wrong entry. The build exit shows that the build fails, not which line failed. The flagged count 344 was run on 2026-12-01 after the others (it rebuilds the whole eight-ray chain, about 1.6 hours).

## 4. What this step does not do

- It does not show that the Weierstrass model over a flagged base is smooth (the flag is a necessary condition), nor anything about horizontal fluxes, resolved models, gauge algebras or torsion
  (`VF_J5_REPORT.md` §5 stands).
- The entries on three distinct indices are read off the cones by definition; what is checked is that the whole table satisfies the frozen relations.
- It does not say the list of fans is all the fans (the generator is not a classification).
- Producer = verifier: the generators, certificates and statements were written and run by the same session; the kernel and the gates check them, no second party re-derived them.
- Not reviewed by the owner (VF-D14 records only the instruction).

## 5. Reproduce

    python3 vacua_filter/generators/toric_rays_inter.py --selftest
    python3 vacua_filter/generators/toric_rays_inter.py --check-lean --workers 4      # about 12 minutes
    python3 vacua_filter/tools/lean_gate.py                                            # about 1.5 hours with a cold cache

**Review (added 2026-12-02):** the owner reviewed these statements on 2026-12-02 (VF-D15 in `README.md`); the sentences above that say they are not covered by VF-D12 remain true of VF-D12.

*Generated-by: Claude (Sonnet 5.5), 2026-12-01 | Verified-by: the gates and controls above, exit codes read from the runs | Reviewed-by: N*
