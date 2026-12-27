# Vacua filter (VF) — charter

**Status: VF-J0 was run on 2026-11-29, on the owner's "Go". The register was frozen on 2026-12-02 (VF-D15): `REGISTER.md`, version 0.** Results
and the stop point: `VF_J0_REPORT.md`. The owner chose option (b) there; its screen was run the
same day and is **not met** (`VF_J0B_REPORT.md`). The exclusion run (a) was then registered and
run on the owner's "freeze and run": `campaigns/H1_exclusion_v1/RESULT.md`. The Lean layer (c) has
334 gated theorems — the K3 lattice, Nikulin's 75 triples with their Hodge numbers, the 56
K3 × K3 flux rows, 37 toric threefold bases with their vanishing orders, intersection numbers
and (where the formula applies) Euler numbers, the 18 smooth toric Fano threefolds found by the
blow-up generator, matching the published table, every generated fan with at most 6 rays, and
all 4 639 generated toric fans (up to 8 rays), the 682 whose lower bounds need cutting-plane proofs among them, the first flux layer for smooth Weierstrass fourfolds, the intersection numbers of all the 7- and 8-ray fans (VF-J6), and the horizontal-flux budget with the tadpole of Braun–Collinucci–Valandro's flux on every toric divisor of the flagged bases (VF-J8; new, not reviewed), and the gauge algebra forced on every toric divisor of every admitted fan, with Morrison–Taylor's printed list reproduced (VF-J7; new, not reviewed) —
with the statements
reviewed by the owner on 2026-11-30 (VF-D12): `VF_J1_J2_REPORT.md`, `VF_J3_REPORT.md`, `VF_J4_REPORT.md`, `VF_J5_REPORT.md` (flux), `VF_J6_REPORT.md`. The statements added after VF-D12 (VF-J4f, VF-J5, VF-J6) were reviewed by the owner on 2026-12-02 (VF-D15). The general loop register
(`REGISTER.md`, version 0) is in force for runs that start after its freeze; on the present data it can produce exclusion records,
not a positive result (its §0). Gauge algebras forced on the generated bases and the horizontal-flux budget: `VF_J7_REPORT.md`, `VF_J8_REPORT.md` (both in Lean since 2026-12-04; new statements, not reviewed). No real data vector has been evaluated for any
candidate outside campaign H1-exclusion-v1. Branch `vf/charter-2026-11-29`, pushed on the owner's confirmation (VF-D9). Registrations in force: campaign H1-exclusion-v1 (its own) and the general register, version 0.
*(Dated note 2026-12-07: K3-SEL-F1 adds 14 theorems, a flux-row record over the 56 K3 × K3 rows, so the gate now audits 348
theorems: `K3_SEL_F1_REPORT.md`. The statements are new, not reviewed by the owner, and not under the lock. It is a record:
never a gate, never scored, and no selection claim — owner decision of 2026-12-07, "certificates only, never scored".)*

Tiers as in `ROADMAP.md`: **A** kernel-verified · **B** exact/numeric with negative control ·
**L** literature · **C** conjecture · **X** exploratory. Every output of this programme is **X**
until its loop-level null calibration has passed. After that it is at most the weakest tier of its
inputs, which is C, because the translation layer is C.

## 1. What it is

A loop of four layers, from the owner's specification "LeanFlow — Spécification du filtre de vacua
certifiés" (dated Sep 29, 2026; pin in §6).

| layer | job | who may change it |
|---|---|---|
| generator (`strategy.py`) | proposes compactification candidates from four families | the agent — the only file it edits |
| **F**, formal | checks each candidate's discrete certificate in Lean 4 | frozen statements; the agent supplies proofs and certificates only |
| **T**, translation | turns certified discrete data into cosmological parameters under labelled hypotheses | frozen per campaign |
| **C**, cosmology | scores the result against DESI DR2 BAO + Pantheon+ + compressed CMB | frozen per campaign |

The loop eliminates and orders. It does not show that any vacuum is physical.

## 2. Decisions

Taken by the owner on 2026-11-29, in the sentence "Separate program and the simulator repo.":

| id | decision |
|---|---|
| VF-D1 | The vacua filter is a **separate programme with its own register**. |
| VF-D2 | Its home is **this repository**. |
| VF-D8 | "Go" (same day): VF-J0 starts. Read as covering the run, not a push. |
| VF-D9 | At the stop point of VF-J0 (report §3.4): "I prefer b and go on a or c depending on the results and push." — option (b) first: continue toward a positive result only if Layer T predicts a sparse set; then (a) or (c) according to what (b) shows. The push is confirmed. |

Open. Each line has a working default, which one sentence from the owner overrules:

| id | question | working default |
|---|---|---|
| VF-D3 | the judge | the existing hand-written χ² (`x4_core.py`, §6), frozen; no port to Cobaya first |
| VF-D4 | where the Lean lives, who reviews the frozen statements | a separate Lake package under `vacua_filter/lean/`, so that the root `lakefile.lean`, `proofs/` and CI are untouched; statements reviewed by the owner |
| VF-D5 | number of null campaigns, budgets | decided after the timing measurement of VF-J0, under the rule of `REGISTER.md` §6 |
| VF-D6 | milestones | VF-J0 … VF-J4 as reconstructed in §5: the specification's milestone figure did not survive the paste |
| VF-D7 | is family VF-E3 scored by Layer C | **no**: certificates only (see §3, last line) |

| VF-D10 | After the screen of option (b): **"freeze and run"**, accepting three stated points (Layer T as drafted; gate VF-D INCONCLUSIVE for a rolling modulus; the result is an exclusion record). Campaign H1-exclusion-v1 is registered in `campaigns/H1_exclusion_v1/REGISTRATION.md`; addendum A11 of `audit/PRE_REGISTRATION.md` points to it. |
| VF-D11 | On the fourth family: **"go for 1"** — build its generator as a formal-layer exercise only, with no real-data campaign (`VF_J4_REPORT.md`). Two earlier "continue" replies let the Lean milestones proceed; neither is recorded as a review of the frozen statements (superseded by VF-D12). |
| VF-D12 | **Review of the frozen Lean statements, by the owner, 2026-11-30.** The owner's sentence, as typed: "publie et continue je considere l enonce comme revue de mon cote". Read as: the frozen statements of the Lean layer, as they stand under the lock (`FROZEN.json`; main at `2bcfd5d`), are reviewed by the owner and accepted. The statements files carry a header "Status 2026-11-29 ... Not yet reviewed by the owner": that is their status at writing; they are left unedited because they are under the lock, and this line supersedes it. **What the review does not change:** the proofs remain checked by the Lean kernel and by this session's gates only (producer = verifier for the Python generators and certificates; no second party re-derived them); the rules and literature inputs the statements rest on stay tier L; every output of the programme stays tier X until its loop-level calibration has passed and tier C afterwards; the general loop register is still a draft. |
| VF-D13 | On the next steps, 2026-11-30, as typed: "va y flux et certification". Executed as: every generated fan in Lean (VF-J4f, `VF_J4_REPORT.md` §10) and the flux layer for smooth Weierstrass fourfolds (VF-J5, `VF_J5_REPORT.md`): quantization is integral, a vertical flux that satisfies the Lorentz conditions adds nothing to the tadpole, and the D3 charge is 12 + 15 c₁³. **The statements of these two steps are new and not covered by VF-D12.** Fluxes at special complex structure, resolved models with gauge algebra and torsion are not treated. |
| VF-D14 | On the night of 2026-11-30/12-01, as typed: "continue the loop during the night" (then "continue"). Read as: formal layer only, because VF-J0's freeze is pending and the loop register is a draft (§5: one step is not taken before the previous exit is met). Executed as: the intersection numbers, smoothness flags and flux parity check of the 341 + 3 563 seven- and eight-ray fans in Lean (VF-J6, `VF_J6_REPORT.md`). Nothing scored, nothing registered, no real data, no release. **The statements of this step are new and not covered by VF-D12.** |
| VF-D15 | On 2026-12-02, as typed: "freeze vf-J0 to let the lopp go beyond. I have reviewed the statement and i am ok. do both horinzontla fluxes et models with guage algebras. release v3 now". Executed as: (1) **release `simuleanflow-v3`** on main `4b99fad`; (2) **review of the statements added after VF-D12** (VF-J4f, VF-J5, VF-J6, as they stand under the lock at `4b99fad`), recorded here; the frozen Lean headers that say "not covered" are left unchanged, as for VF-D12, and this row supersedes them; (3) **the freeze of VF-J0**: `REGISTER_DRAFT.md` renamed `REGISTER.md` with every `TBD` filled, each fill tagged by its source ([VF-D10], [H1], or [VF-D15] where the session chose a value that cannot help a candidate pass), added to the lock, and addendum A12 appended to `audit/PRE_REGISTRATION.md`. The freeze registers no campaign and runs nothing on real data; (4) horizontal fluxes and models with gauge algebras, as separate milestones: **VF-J7** (`VF_J7_REPORT.md`) — the gauge algebra forced on every toric divisor of the 2 879 admitted fans, from pinned monodromy rules, matching Morrison–Taylor's printed list, in Lean since 2026-12-04 except the per-fan and several-factor tallies (the rule applied to certified orders and checked certificates on all 2 879 admitted fans, counts by algebra, the P¹-bundle list; five mutation controls fail as designed); resolved models (Euler number, quantization) not computed; **VF-J8** (`VF_J8_REPORT.md`) — existence of horizontal flux is not decidable from the base (pinned); the budget 0 ≤ ½∫G∧G ≤ χ/24 and the tadpole of BCV's flux for every toric divisor of the 462 flagged bases computed, with controls; in Lean since 2026-12-04 (kernel-checked budget on every flagged base and toric divisor, zero counts per list, P³; four mutation controls fail as designed); new results, not reviewed. |

## 3. What "separate" means

- `audit/PRE_REGISTRATION.md` is not amended. P1–P3 and addenda A1–A10 keep their text and their
  verdicts. One bookkeeping addendum, A11, appended at the freeze of the first campaign, points to
  this programme's register; it registers no prediction of that file.
- The candidates are generic families (§4). None is the level-7 or the level-12 family of
  `audit/K3_SELECTION.md`. No VF output is evidence for or against a level: decision D2 of
  `ROADMAP.md` (no level chosen) stands.
- The standing rules of `ROADMAP.md` apply unchanged, in particular "No zero-parameter claim, no
  K3-selection claim, no physical-observable claim".
- No VF output enters a certificate, a ledger or a manuscript of Stream 1, 2 or 3.
- Outputs are worded as FIT or exclusion. A campaign with nothing above its threshold is reported
  as an exclusion map.
- Stream 2's ledger item 14 (on its pull request #102 at the time of writing) records its K3×K3
  flux census as "never a gate, never scored". VF-E3 therefore serves as a bench for Layer F and
  for the plumbing only; no score is reported for it (VF-D7).

## 4. Names

The specification's letters are already in use in this repository, so everything here carries the
prefix `VF-`.

| specification | here | already means, in this repository |
|---|---|---|
| families E1–E4 | VF-E1 … VF-E4 | `audit/reverse_zero/E1-desi-dr2`, `E3-M0` (experiments) |
| gates F, D, P, R | VF-F, VF-D, VF-P, VF-R | F5b (Stream 1); decisions D1–D3; predictions P1–P3; tests R1–R4 |
| milestones J1–J4 | VF-J0 … VF-J4 | (milestones M1–M5 of `ROADMAP.md` are a different list) |
| "LeanFlow" | "vacua filter" | the `leanflow/` package and `specs/LEANFLOW_ARCHITECTURE.md` (items L1–L7), which this is not |
| reference "P1" | "X4 CPL-vs-Λ" | P1 is a registered prediction; its DR2 numbers are informational (A1, A6) |

| family | discrete data | size | role |
|---|---|---|---|
| VF-E1 | Enriques Calabi–Yau, Nikulin triple (10, 10, 0) | 1 | integration test |
| VF-E2 | Borcea–Voisin threefolds, Nikulin triples | 75 | exhaustive formal standard |
| VF-E3 | K3×K3 with flux | 56 enumerated rows for the G₁-type flux (§6); the general flux is not enumerated | certificate bench, not scored |
| VF-E4 | elliptic fourfolds over toric bases, with flux | very large | the only family that could carry a candidate |

## 5. Milestones (reconstructed)

| id | content | exit |
|---|---|---|
| VF-J0 | prerequisites and freeze (`VF_J0_WORK_PACKAGE.md`) — **run; frozen on 2026-12-02 (VF-D15, `REGISTER.md`)** (`VF_J0_REPORT.md`) | register frozen; every control fails on purpose once |
| VF-J1 | VF-E1 through F → T → C, one candidate — **Layer F half done** (`VF_J1_J2_REPORT.md`); T → C not run | every gate writes a journaled verdict |
| VF-J2 | VF-E2: Lean reproduces the 75 Hodge and Euler numbers from a pinned table — **done at file level, statements reviewed by the owner (VF-D12)** | 75 of 75, plus a mirror-symmetry negative control |
| VF-J3 | VF-E3: the 56 rows as Lean certificates — **done at file level** (`VF_J3_REPORT.md`), statements reviewed by the owner (VF-D12) | certificates for all rows; no score |
| VF-J4 | VF-E4: generator, null calibration, injection–recovery, then real data — **generator and formal certificates done for a first family of 37 bases** (`VF_J4_REPORT.md`), by the owner's choice as a formal-layer exercise only; no campaign | thresholds registered before the first real-data run |

One step is not taken before the previous exit is met.

## 6. Pins

| what | where | sha256 |
|---|---|---|
| specification as received (238 lines; two embedded figures missing) | held outside this repository: it is public, and adding the text is the owner's call | `484c0eb5bd3d24644bb41a3e2e80dd11311ad54b2ebcf91fbc4c2671a8ee6601` |
| judge | `audit/reverse_zero_r2/X4-bao-cmb-sn/x4_core.py` at `772212f` | `5cf99ce6d366395696d92b12aafa332dbbbb6b6bad7e853954cfae7c4699d50f` |
| judge's sound-horizon table | `audit/reverse_zero_r2/X4-bao-cmb-sn/data/camb_rd_table.npz` at `772212f` | `25fde55c8e9c6c79c51500ad83bb820a49d2412afe56ed584804d7527ac11111` |
| judge's recorded results | `audit/reverse_zero_r2/X4-bao-cmb-sn/x4_results.json` at `772212f` | `87e2c31543b73b03bd30fa803e327c4863833e8289e7464808832b55b7c415e8` |
| existing register (as it stood before addendum A11 was appended) | `audit/PRE_REGISTRATION.md` at `772212f` | `ce8fc0d5ec6634a74863b05b229c88b28bb091d759445c703ed4e42c61a06497` |
| DESI DR2 BAO, mean | `data/real2/dark_energy/desi_dr2/desi_gaussian_bao_ALL_GCcomb_mean.txt` | `9ac154ab583ce759c0f7eef3c978c7c70a6ead2d18774caceadf1a350a640585` |
| DESI DR2 BAO, covariance | `…/desi_gaussian_bao_ALL_GCcomb_cov.txt` | `252a143274c8a07c78694c119617d36594f6d7965d00319ca611c6ffb886e509` |
| Pantheon+SH0ES data vector | `data/real/dark_energy/pantheon_plus_sh0es.dat` | `1cb0fc379ef066afdc2ffd1857681cc478024570d8a3eba284fb645775198cf8` |
| Pantheon+SH0ES STAT+SYS covariance (33 MB, git-ignored by design) | not in git; re-fetched in VF-J0 with the command of `data/real2/FETCH_COMMANDS.md` §2 | `abf806d966485e64afdb359c87bffc0ecc00d05eff0a31ced66f247385df0fdc` (equal to the value recorded in `data/real2/MANIFEST.json`) |
| K3×K3 flux enumeration | Stream 2, Zenodo `10.5281/zenodo.24651646` | see the record |

The nine file hashes were computed on this branch's checkout on 2026-11-29; `tools/inputs.py`
re-checks the five inputs of the judge.

## 7. What this charter does not do

- It registers nothing.
- It adopts no judge, no Lean layout and no calibration size: VF-D3 to VF-D7 are defaults. VF-J0
  was built on those defaults; overruling one means redoing the part that depends on it.
- It makes no claim about dark energy, about any compactification, or about any K3 surface.
- It does not add the specification's text to this public repository.

---
Generated-by: Claude (Fable 5.2) | Verified-by: owner sentence quoted from the session; `ROADMAP.md`,
`audit/PRE_REGISTRATION.md`, `x4_core.py`, `X4_RESULT.md` and `data/real2/MANIFEST.json` read at
`772212f` on 2026-11-29; hashes by `sha256sum` | Reviewed-by: N (charter text); the Lean statements: owner, VF-D12
