# VF-J0 — prerequisites and freeze (work package)

> **Status, 2026-11-29: RUN on the owner's "Go"; exit NOT met — the freeze (J0.11) is pending.**
> Results, deviations from the text below, and the open stop point: `VF_J0_REPORT.md`.
> The text below is the work package as it was written before the run, unchanged.

This is the precise object of a "go". It starts only on the owner's word. Charter: `README.md`.
Draft register: `REGISTER_DRAFT.md`. Tags: **[S]** read at the source on 2026-11-29; **[M]** not
re-read, to be checked when the task runs.

## Ground rules

- **No real data vector is evaluated for any candidate.** The real covariances, redshifts and the
  recorded ΛCDM best fit are used, because mocks are drawn from them.
- Task J0.2b is the one exception and is **off** unless the owner turns it on: it evaluates the
  real data vector for ΛCDM and CPL only, to check that the copied judge returns the values already
  recorded in `x4_results.json`. It is a re-run of test X4, registered elsewhere; it scores nothing new.
- No push, no Zenodo action, no edit to `proofs/`, to the root `lakefile.lean`, to CI or to
  `audit/PRE_REGISTRATION.md` without the owner's word (`ROADMAP.md`, standing rules).
- The producer of a result never verifies it; every check ships a control that fails on purpose.
- One process at a time on the shared machine; no agent fleet; no MPI. Heavy steps run under an
  address-space limit, as X4 did (`prlimit --as`, `X4_RESULT.md` [S]).
- The judge needs numpy, scipy and pandas only: CAMB is imported solely inside the sensitivity
  variant `camb_exact`, and the sound-horizon table is already tracked [S].

## Tasks

| id | task | exit (checkable) | control that must fail |
|---|---|---|---|
| J0.1 | **Inputs.** Re-fetch the Pantheon+ covariance with the recorded command (`data/real2/FETCH_COMMANDS.md` §2); write `vacua_filter/data/MANIFEST.json` with the five input hashes | every hash equals the pin of `README.md` §6 | a copy altered by one byte is rejected |
| J0.2 | **Judge v0.** Copy `x4_core.py` unchanged into `vacua_filter/judge/`; add a thin `score(w0, wa)` that profiles (Ω_m, h, ω_b) with registered seeds | copied file's hash equals the pin; R, ℓ_A, z* at the recorded point reproduce `x4_camb_check.json` without any data vector being loaded | the paper's prose coefficient 0.0738 in place of the code value 0.0783 moves z* out of tolerance |
| J0.2b | *(off by default)* regression on the real data vector, ΛCDM and CPL only | 1404.280 and 1397.281 reproduced within the tolerance of `X4_RESULT.md` §3 | the 1590 cut does not reproduce the 1580 values |
| J0.3 | **Timing.** Wall time and peak memory of one likelihood evaluation and of one profiled `score` | numbers journaled; N_null, q and budgets proposed from them (charter VF-D5) | — |
| J0.4 | **Mock generator.** Joint draws (13 BAO, 1580 SN, 3 CMB numbers) from the real covariances around the recorded ΛCDM best fit; seeds registered | χ² of the mocks at the truth is compatible with χ²(1596) (Kolmogorov–Smirnov over at least 500 mocks, p > 0.01); profiled fits are unbiased | mocks drawn with a rescaled covariance fail the same test |
| J0.5 | **ΔBIC module** with the parameter-count rule of the register, §3 | returns +7.752 for CPL from the recorded χ² values | a useless fitted parameter must lower S by ln n; an imported constant must be counted |
| J0.6 | **Ceiling check** (register §4). On the mocks, the distribution of the CPL improvement over ΛCDM, against χ² with 2 degrees of freedom | quantiles with bootstrap intervals; a written answer to "can a dense family exceed its own threshold on the present data?" | — |
| J0.7 | **Identifiability harness** (gate VF-I): permute geometry labels, compare score distributions | passes on a toy Layer T map that depends on a label | fails on a map that ignores the geometry |
| J0.8 | **Write scope.** Hashes of the frozen files checked by a hook; agent write access limited to `strategy.py` and `certificates/` | a dry iteration passes | an edit to a frozen file stops the dry iteration |
| J0.9 | **Layer F skeleton.** A separate Lake package under `vacua_filter/lean/`, with an empty frozen `Statements.lean` and a statement lock. No theorem: the first one belongs to VF-J1 | the package builds; the root build is unchanged | a changed statement is detected by the lock |
| J0.10 | **Literature pins.** Nikulin (the 75 triples), Voisin and Borcea (Hodge numbers); the Eöt-Wash limit; the nucleosynthesis bound on the modulus mass; CAST and horizontal-branch limits [M] | each source fetched, read, hashed and quoted with its page | — |
| J0.11 | **Freeze.** Fill every `TBD`; rename the draft to `REGISTER.md`; commit. Then, on the owner's word only: append A11 to `audit/PRE_REGISTRATION.md`, push | the commit hash is the registration | — |

## Order and stop points

J0.1 → J0.2 → J0.3 → J0.4 → J0.5 → **J0.6**. J0.6 is a stop point: if a dense family cannot exceed
its own threshold on the present data, the owner decides between (a) continuing toward an exclusion
map, (b) continuing only if Layer T restricts (w0, wa) to a sparse set, (c) waiting for a larger
data release. J0.7 to J0.10 do not depend on that answer and may run in parallel with it. J0.11 is last.

## Known constraints

- The Pantheon+ covariance is 33 MB and git-ignored by design; it is fetched, never committed [S].
- A second Lake package needs Mathlib. A second copy of its build is several GB on a disk that
  fills up; J0.9 first tries a path dependency on the root package's Mathlib [M].
- The machine is shared and has no swap [M]; nothing in J0 needs more than one process.

## What VF-J0 does not do

It scores no candidate, proves no theorem, runs no agent loop, and loads no real data vector for
any candidate. Its only products are a frozen register and a set of checks that have each failed
once on purpose.

---
Generated-by: Claude (Fable 5.2) | Verified-by: [S] items read at `772212f` on 2026-11-29 |
Reviewed-by: N
