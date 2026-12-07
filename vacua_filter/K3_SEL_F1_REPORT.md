# K3-SEL-F1 — a flux-row record over the certified K3 × K3 list (2026-12-07)

Status: formal layer; family VF-E3. K3-SEL-F1 record (owner decision 2026-12-07: certificates only, never scored). **A record, never a
gate; no ranking, no selection claim; Stream 2 ledger item 14 applies (the census's base-rate block is part of any citation).** No data
is evaluated, nothing is scored, nothing here is a prediction. These statements are **new and not reviewed** by the owner.

## 1. What was added

`lean/VacuaFilter/K3SelRecordStatements.lean` and `lean/VacuaFilter/K3SelRecordProofs.lean`: 14 theorems about the list `fluxRows`
of VF-J3 (56 rows, certified by `flux_rows_certified`). The frozen files of VF-J3 are imported, not edited. Two import lines were added
to `lean/VacuaFilter.lean`, and three mutation controls to `tools/lean_gate.py`; neither file is under the lock.

The statements read the forms as triples of integers. That (1,1,1) or (1,0,1) is the transcendental form of a given K3 surface is not
in Lean and is not claimed here.

## 2. The lists (computed from the Lean data with `#eval`, then stated and kernel-checked)

| statement | content |
|---|---|
| `k3sel_x3_diagonal_fluxes` (a) | rows with both forms (1,1,1): flux values **[3, 9, 12, 21]** |
| `k3sel_x4_diagonal_fluxes` (b) | rows with both forms (1,0,1): flux values **[4, 8, 16, 20]** |
| `k3sel_min_flux` (c) | no row has a flux value below 3; exactly one row has 3, and it is (1,1,1) with (1,1,1) |
| `k3sel_rows_per_flux` (c) | rows per flux value n = 0, …, 24: [0, 0, 0, 1, 1, 0, 1, 1, 3, 2, 0, 1, 6, 0, 2, 3, 8, 0, 3, 1, 4, 3, 1, 2, 13] |
| `k3sel_classes` | the reduced forms with D ≤ 24 in the box 0 ≤ a ≤ 3, −4 ≤ b ≤ 4, 0 ≤ c ≤ 8 are 19: (1,0,c) and (1,1,c) for c = 1…6, (2,−1,3), (2,0,2), (2,0,3), (2,1,2), (2,1,3), (2,2,2), (2,2,3) |
| `k3sel_base_rate` | **all 19 are a factor of some row**, up to the simultaneous conjugation under which a listed pair is canonical; as listed, 18 are, and the one that is not is (2,1,3), whose conjugate (2,−1,3) is listed |
| `k3sel_diagonal_fluxes_all_classes` | the flux values of the rows q × q, for each of the 19 (table below) |
| `k3sel_diagonal_first_is_disc` | **for each of the 19, the smallest flux value of a row q × q is the discriminant of q** |
| `k3sel_rows_per_class` | the number of rows in which each class is a factor (table below) |

| q | D | flux values of q × q | rows with q as a factor |
|---|---|---|---|
| (1,1,1) | 3 | 3, 9, 12, 21 | 15 |
| (1,0,1) | 4 | 4, 8, 16, 20 | 12 |
| (1,1,2) | 7 | 7, 14 | 4 |
| (1,0,2) | 8 | 8, 16, 24 | 5 |
| (1,1,3) | 11 | 11 | 2 |
| (1,0,3) | 12 | 12 | 4 |
| (2,2,2) | 12 | 12 | 7 |
| (1,1,4) | 15 | 15 | 1 |
| (2,1,2) | 15 | 15 | 1 |
| (1,0,4) | 16 | 16 | 2 |
| (2,0,2) | 16 | 16 | 4 |
| (1,1,5) | 19 | 19 | 1 |
| (1,0,5) | 20 | 20 | 1 |
| (2,2,3) | 20 | 20 | 1 |
| (1,1,6) | 23 | 23 | 1 |
| (2,−1,3) | 23 | 23 | 1 |
| (2,1,3) | 23 | 23 (through its conjugate) | 1 (through its conjugate) |
| (1,0,6) | 24 | 24 | 1 |
| (2,0,3) | 24 | 24 | 1 |

**How to read (a), (b) and (c).** Every class has a row with itself, and the smallest flux value of that row is the class's own
discriminant. So "the smallest flux value in the list is 3, on (1,1,1) × (1,1,1)" says that 3 is the smallest discriminant; it is not
a second fact about (1,1,1). The last column is recorded so that the record is not one-sided: (1,1,1) and (1,0,1) are factors of more
rows than any other class (15 and 12 of 56). No statement here explains or uses those counts.

**Controls in Lean.** Positive: `k3sel_control_agrees_with_frozen` (the rows-per-flux list adds up to 56, has 13 at 24, and its zeros
among 1…24 are 1, 2, 5, 10, 13, 17 — the frozen `flux_rows_count`, `flux_24_count`, `flux_values_absent`); `k3sel_control_first_row`.
Negative, each a wrong list proved false (`¬`): `k3sel_control_x3_list_is_not_x4_list`, `k3sel_control_x3_list_is_not_3_9_12_24`,
`k3sel_control_min_row_is_not_x4`.

**Cross-check outside Lean** (Python, on Stream 2's certificate `data/certificates/KK1_K3xK3_FLUX_CENSUS.json` at K3 `b320b3d`, sha256
`14b6716c…74aa`): lists (a) and (b), the minimum and its row, `rows_per_flux`, and the per-class counts agree; its `base_rate` block
reads 19 classes, 19 occurring, none missing. This is a comparison of two enumerations by one agent, not a proof.

## 3. Gates (2026-12-07; every exit code read directly, none through a pipe)

| gate | exit | result |
|---|---|---|
| `tools/lean_gate.py` (G0–G4) | 0 | all 21 codes 0; G1 `lake build VacuaFilter` 268 jobs; G2 clean; G3 **348 theorems audited, 0 failing** (334 before this step, 14 added); G4 `FROZEN: OK` |
| axiom audit of `K3SelRecordProofs.lean` alone | 0 | 14 audited, 0 failing; 13 report no axiom, `k3sel_control_agrees_with_frozen` reports `propext` |
| `tools/check_frozen.py` | 0 | 71 files, all OK |
| `tools/lean_gate.py --negative-control --reuse-cache --only …` | 0 | a `sorry` added to `Proofs.lean`: G1 0, G2 1, G3 1 (349 audited, 1 failing); four mutations fail to build (exit 1): `false_k3sel_x3_flux_list`, `false_k3sel_min_row_is_x4`, `k3sel_refuted_list_made_true`, and the earlier `tampered_flux_of_first_row` |
| LeanMaster `tools/check_axiom_exclusions.py --repo Simulator` (the CI rule, run locally at LeanMaster `7975824`) | 0 | 27 axiom declarations, 27 excluded, 0 violations |

Each of the three new mutations was also elaborated alone, and the single error is at the intended theorem. Proofs are `decide +kernel`,
as in `K3K3Proofs.lean`; no `sorry`, no `axiom`, no `native_decide`.

**Limits of these gates.** The Lean build reused a cache copied from another worktree of this repository: 3 of the 266 modules were
compiled in this session (the two new ones and the root), the others were replayed by Lake on matching source hashes. No pytest of
the repository covers this package; none was run. Producer = verifier: the statements, the proofs and the gate run are by the same
agent; nobody else has checked them.

## 4. The lock

`FROZEN.json` and `tools/check_frozen.py` are **unchanged**; the two new Lean files are **not under the lock**. VF-J7 and VF-J8 put
their new statement files under the lock by adding them to `FILES` in `tools/check_frozen.py` and running `--write`. That script is
itself a locked file, and it calls `--write` "a HUMAN act: it is the freeze". This step was told not to edit a locked file, so it did
not. To freeze the record: add the two paths to `FILES`, run `python3 vacua_filter/tools/check_frozen.py --write`, and check that the
diff of `FROZEN.json` is two added lines plus the script's own hash.

## 5. What this module does not prove

- **No selection and no ranking.** Nothing here says that (1,1,1), (1,0,1) or any other form is preferred. The list is symmetric in what
  it lists; the base-rate statements are part of the record and of any citation of it.
- That the 56 rows are all the rows: completeness stays tier B (`tools/k3k3_census.py`), as in VF-J3.
- That a witness matrix is a supersymmetric flux on K3 × K3, and that a flux value is a tadpole contribution: tier L, as in VF-J3.
- That the box contains every reduced form with D ≤ 24. The argument (reduced gives 3a² ≤ D, so a ≤ 2; |b| ≤ a; c ≤ 7) is in a comment
  and is not checked by the kernel.
- That (1,1,1) or (1,0,1) is the transcendental lattice of a particular surface, and anything about the surfaces of Stream 2's
  candidates, about K3 × T², about a level, or about an observable.
- Anything for the general flux: the rows are the G₁-type rows of VF-J3 only.
- The charter (`README.md` §3) says that no VF output enters a certificate, a ledger or a manuscript of Stream 1, 2 or 3. Whether this
  record may be cited in a dossier of another stream is the owner's decision; this report does not take it.

Not updated by this step: `README.md` still says 334 gated theorems.

## 6. Reproduce

    python3 vacua_filter/tools/lean_gate.py
    python3 vacua_filter/tools/lean_gate.py --negative-control --reuse-cache \
        --only false_k3sel_x3_flux_list,false_k3sel_min_row_is_x4,k3sel_refuted_list_made_true,tampered_flux_of_first_row
    python3 vacua_filter/tools/check_frozen.py

*Generated-by: Claude (Fable 5.2), subagent, 2026-12-07 | Verified-by: the Lean kernel through `tools/lean_gate.py` (all gates exit 0,
348 theorems audited, 0 failing), the controls of §2 and §3, and the Python comparison with Stream 2's certificate; producer = verifier,
not externally checked | Reviewed-by: owner N*
