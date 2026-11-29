# VF-J3 — the K3 × K3 flux rows as Lean certificates (2026-11-29)

Family VF-E3 as a bench for Layer F. **Not a gate, never scored** (charter VF-D7; Stream 2 ledger
item 14). To be quoted with any use of the list: **every reduced class with D ≤ 24 occurs in some
row (19 of 19), so the list selects no surface.** Evidence: `journal/J1_J2_lean_gate.json`,
`data/k3k3_flux_rows.json`.

## 1. What was done

**An independent re-enumeration** (`tools/k3k3_census.py`, tier B). Own code, nothing imported from
Stream 2: every pair of reduced forms with c ≤ 10 whose discriminant product is a square, every
non-zero integer matrix with entries in [−3, 3], the type condition as two integer equations
derived in the script, G²/2 ≤ 24. Result: **56 rows**, 13 at flux 24, no row at flux 1, 2, 5, 10,
13, 17. It equals the Stream 2 certificate (Zenodo 10.5281/zenodo.24651646) **row by row, including
the number of integer matrices per row**. Controls: a wider box adds no row where that is cheap to
check (forms with c ≤ 4, entries up to 4); without the type condition the list is different (286
rows against 41 on the same forms).

**Seven Lean theorems** (`lean/VacuaFilter/K3K3{Defs,Data,Statements,Proofs}.lean`, core Lean only):

| theorem | statement |
|---|---|
| `flux_tadpole` | 24·24/24 = 24 |
| `flux_rows_count` | 56 rows are listed |
| `flux_rows_certified` | each row's witness matrix satisfies the certificate: both forms reduced and positive definite, D₁D₂ = s², N ≠ 0, G² = 2·flux, 0 < flux ≤ 24, both type equations |
| `flux_rows_canonical` | each pair is ordered and minimal under simultaneous conjugation |
| `flux_rows_distinct` | no (flux, pair) is listed twice |
| `flux_24_count` | 13 rows saturate the tadpole |
| `flux_values_absent` | among 1, …, 24 the values with no listed row are exactly 1, 2, 5, 10, 13, 17 |

## 2. Gates, exit codes read from the tools

Both data files regenerate identically: 0 and 0. `lake build`: 0 (11 jobs). No `sorry`: 0. Axiom
audit: 0 — **20 theorems audited, 0 failing** (the 13 of VF-J1/J2 and these 7). Lock: 0.

Negative controls, each seen red on a temporary copy: a `sorry` (build 0, grep 1, audit 1);
"56" → "57"; "13" → "14"; the flux of the first row changed from 3 to 4 — each fails to build;
and the three controls of VF-J1/J2 again.

## 3. What this does not certify

- **Completeness.** Lean certifies the 56 listed rows one by one. That there is no 57th rests on
  the exhaustive search in Python and on the argument that the search box suffices; neither is in
  Lean. (`flux_values_absent` is a statement about the listed rows, not about all fluxes.)
- **That a witness is a flux.** The certificate is arithmetic. That it describes a supersymmetric
  flux on K3 × K3 is the cited literature.
- **Anything about a surface or a vacuum.** With the base rate above, the list distinguishes nothing.
- **Review.** Statements not yet reviewed by the owner; producer = verifier; no second party.

## 4. Where the milestones stand

VF-J1 (Layer F half), VF-J2 and VF-J3 are done at file level, their statements awaiting the
owner's review. VF-J4 (family VF-E4: elliptic fourfolds over toric bases) is not started: it needs
a generator and data that do not exist yet, and by the result of `VF_J0_REPORT.md` a real-data
campaign on it cannot return a positive result on the present data.

## 5. Reproduce

    python3 vacua_filter/tools/k3k3_census.py --stream2-cert <path to KK1_K3xK3_FLUX_CENSUS.json>
    python3 vacua_filter/tools/lean_gate.py
    python3 vacua_filter/tools/lean_gate.py --negative-control

---
Generated-by: Claude (Fable 5.2) | Verified-by: the gates above; the comparison with the Stream 2
certificate | Reviewed-by: N (producer = verifier; statements not yet reviewed by the owner)
