# Vacua filter — register (DRAFT, NOT IN FORCE)

**The commit hash of this file registers nothing.** It becomes a registration only when it is
renamed `REGISTER.md` at the exit of VF-J0, with every `TBD` below filled, and only for runs that
start after that commit. Until then no real data vector is loaded for any candidate.

Charter and names: `README.md`. Tiers as in `ROADMAP.md`. Evidence tags used below: **[S]** read at
the source on 2026-11-29 (file quoted); **[D]** derived here by arithmetic from [S] values, no run;
**[M]** from memory or from the specification, to be pinned before the freeze.

## 0. What this covers, and what it does not

| covered | not covered |
|---|---|
| a ranking of candidates of family VF-E4 by one statistic on one frozen data combination | any statement that a compactification is physical |
| pass/fail records of the gates of §5 for every family | Kähler-moduli stabilisation, supersymmetry breaking, α′ corrections (hypotheses of Layer T) |
| a loop-level false-positive rate measured on nulls | P1, P2, P3 of `audit/PRE_REGISTRATION.md`, which this register does not amend |

## 1. Data (frozen combination)

| block | content | file (hashes in `README.md` §6) | status |
|---|---|---|---|
| BAO | DESI DR2 `ALL_GCcomb`, 13 points, 13×13 covariance [S] | `data/real2/dark_energy/desi_dr2/` | tracked |
| SN | Pantheon+SH0ES, full 1701×1701 STAT+SYS covariance [S] | data vector tracked; covariance re-fetched by `data/real2/FETCH_COMMANDS.md` §2 and checked against its recorded hash | covariance not on disk in a fresh checkout |
| CMB | three distance priors (R, ℓ_A, ω_b) of Chen, Huang & Wang, arXiv:1808.05724, with their inverse covariance [S] | constants in the judge | tracked |

- **SN cut.** Primary: 1580 supernovae, `zHD` in (0.01, 2.4] and `IS_CALIBRATOR == 0`. Disclosed
  variant: 1590, same range without the calibrator filter. One mask function for both [S].
- **Deviation from the specification, stated.** The specification names the priors (θ*, ω_b, ω_bc).
  The judge in hand uses (R, ℓ_A, ω_b). This draft registers what the judge does.
- **SH0ES-calibrated variant** (the specification's second execution): `TBD` — not in the judge.
- **Hold-out.** None in version 0. Thirteen BAO points are too few to split, and no second
  supernova compilation is in the repository. Stated as a limit, not worked around.
- **Sample size for the BIC.** n = 1580 + 13 + 3 = 1596, ln n = 7.3753 [D].

## 2. Judge (Layer C, version 0)

`Likelihood.chi2_full(Om, h, ombh2, w0, wa, cmb_mode="paper")` of `x4_core.py` at the pinned hash.
For each candidate: (w0, wa) come from Layer T and are held fixed; (Ω_m, h, ω_b) are profiled by a
seeded multi-start minimiser; the supernova offset is profiled analytically [S].

**Scope.** Late-time dark energy in the (w0, wa) form only. The judge's sound horizon comes from a
table built for a ΛCDM early universe with N_eff = 3.046 [S]. A candidate whose Layer T output
changes early-universe physics (ΔN_eff ≠ 0, early dark energy) is **refused with verdict
OUT-OF-SCOPE**, not approximated. Birefringence is out of scope: no polarization data is in hand.

## 3. Statistic

S = −ΔBIC against flat ΛCDM, on the same data and cut:

    ΔBIC = [χ²_min(candidate) − χ²_min(ΛCDM)] + (k_candidate − k_ΛCDM) · ln n

**Parameter count k.** k counts every parameter that is fitted to this data combination, **and**
every parameter fixed to a value that was itself obtained from cosmological data. Reason, from the
numbers already in the repository [S, D]: the model M0, which freezes Ω_Λ at an imported Planck
value, has Δχ² = +4.675 against fitted ΛCDM (2.16σ worse) and yet ΔBIC = 4.675 − 7.375 = −2.70,
because it is credited one parameter fewer. A count that rewards importing a fitted number is not
admissible here.

Reference values on the frozen combination, primary cut, from `X4_RESULT.md` §3 [S] and arithmetic
[D]. They are records of a test already run and registered elsewhere, not results of this programme:

| model | χ²_min | Δχ² vs ΛCDM | Δk | ΔBIC | S |
|---|---|---|---|---|---|
| ΛCDM (Ω_m, h, ω_b free) | 1404.280 | 0 | 0 | 0 | 0 |
| CPL (w0, wa also free) | 1397.281 | −6.999 | +2 | +7.752 | −7.752 |

## 4. A ceiling known before any run

For a candidate whose output is a fixed pair (w0, wa) and which adds no fitted parameter [D]:

    S = χ²_min(ΛCDM) − χ²_min(candidate) ≤ χ²_min(ΛCDM) − χ²_min(CPL) = 6.999

because the CPL fit minimises over all pairs. The bound holds as far as 1397.281 is the global CPL
minimum (19 of 20 starts reached it [S]). So on the present data no such candidate can score above
6.999, and each added fitted parameter costs a further 7.375.

Consequence for the threshold. If the candidate set is dense in the (w0, wa) plane, the best S of
a null campaign is the CPL improvement on that mock, close to a χ² variable with 2 degrees of
freedom (Wilks; an approximation, to be measured in VF-J0). Its quantiles are 4.61 (90 %), 5.99
(95 %), 9.21 (99 %) [D]. A 99 % threshold near 9.21 lies **above the ceiling**: on the present data
a dense family cannot produce a result above it, whatever the generator does. The most it can report
is the 2.17σ already recorded in addendum A6 of `audit/PRE_REGISTRATION.md`. The loop can do better
than that only if the geometry restricts the admissible (w0, wa) to a sparse set. Whether it does
is exactly what gate VF-I of §5 measures. This is to be confirmed on mocks in VF-J0 before any
agent budget is spent.

## 5. Gates (lexicographic; a failed gate ends the evaluation and is journaled with its reason)

| gate | content | decidable by | control that must fail |
|---|---|---|---|
| VF-F | every theorem of the candidate's family holds; axioms are `propext`, `Classical.choice`, `Quot.sound` only; `native_decide` certificates labelled apart | Lean kernel | a tampered certificate |
| VF-D | imported hard bounds respected | table lookup | a candidate placed beyond each bound |
| VF-P-a | necessary conditions that are decidable (family, flux rank) | Layer F | — |
| VF-P-b | "no massless modulus": **a hypothesis flag**, never a verdict | not decidable here | — |
| VF-I | identifiability: with geometry labels permuted among candidates, the score distribution changes | permutation test, registered seeds | a Layer T map that ignores the geometry must fail |
| VF-R | the candidate survives under at least two Layer T hypothesis sets | Layer T | a candidate built to pass under one set only |

- VF-P of the specification is split. In the K3×K3 sources read for Stream 2, flux alone fixes no
  Kähler modulus, and the fixing of the remaining moduli is argued generically, not computed. So
  the second half cannot be a gate. Families VF-E1 to VF-E3 fail VF-P-a by construction and run with
  a visible flag; VF-E3 is not scored at all (charter VF-D7).
- VF-I is added to the specification. Without it a ranking can be a property of Layer T alone.
- **Hard bounds for VF-D** — every value below is `TBD` until its source is fetched, read and
  hashed. In hand: `audit/PRE_REGISTRATION.md` A7 records, from LeanMaster Stream 6, 30 µm
  (Eöt-Wash, toroidal radius), 38.6 µm (Yukawa range) and 44 µm (neutron-star heating) [S]; the
  Eöt-Wash exclusion curve of arXiv:2002.11761 is in `data/real2/fifth_force/` as figures only, with
  no table [S]. Not in hand: the modulus-mass bound from nucleosynthesis (the specification says "of
  order 10 TeV", to be sourced), the CAST and horizontal-branch limits on the axion–photon coupling [M].
- **Layer T hypothesis sets H1, H2**: `TBD`. Frozen per campaign; a change opens a new campaign.

## 6. Calibration

- **Null.** Joint mock data vectors drawn from the real covariances around the ΛCDM best fit of
  `X4_RESULT.md` §3 (a recorded value; no new fit to real data). A full campaign, with the same
  budget and the same initial `strategy.py`, runs on each mock.
- **Threshold.** The q-quantile of the best S over null campaigns. **Rule:** the registered q must
  satisfy N_null · (1 − q) ≥ 10, so that at least ten nulls are expected above the threshold.
  That is q ≤ 0.90 with 100 nulls, 0.95 with 200, 0.99 with 1000 [D]. The specification's "99 %
  from at least 100" would rest on the single largest null. N_null and q: `TBD` after the timing
  measurement of VF-J0. The threshold is reported with a bootstrap interval.
- **Injection–recovery.** A fixed (w0, wa) is injected into mocks; the loop must return it above the
  threshold in at least 80 % of realisations. Otherwise the sensitivity is reported as insufficient.
  Injected point and amplitude: `TBD`.
- **Formal standard.** Lean reproduces the 75 Hodge pairs of VF-E2 from a pinned table before
  Layer F is pointed at VF-E3 or VF-E4.
- **Campaign budget** (iterations, candidates evaluated, compute per iteration): `TBD`. Fixed in
  advance because it enters the trials factor.

## 7. Write scope

The agent writes `strategy.py` and `certificates/` only. The frozen statements, Layer T and Layer C
are read-only to it. Their hashes are checked at every iteration by a hook, not by an instruction;
a changed hash stops the campaign. Control: an edit to a frozen file must stop a dry run.

## 8. Reporting

- Outputs are tier X before calibration, and FIT or exclusion after it. No tier is raised by an agent.
- Every Layer T quantity is printed with its tier and its hypothesis set.
- A candidate above the threshold triggers a human review before any report.
- Rejections and their reasons are journaled and counted in the budget.

## 9. Prepared text for `audit/PRE_REGISTRATION.md` (not appended; the owner's act, at the freeze)

> **A11. Vacua filter — no prediction is registered by this addendum.** A separate programme, the
> vacua filter, is registered in `vacua_filter/REGISTER.md` at commit `<hash>`. It amends nothing
> above: P1–P3 and A1–A10 keep their text and verdicts. Its outputs are FIT or exclusion records
> about generic compactification families; none is a statement about K3 × T², about a level, or
> about any parameter of this file.

## 10. Open items before the freeze

Every `TBD` above; the owner's rulings VF-D3 to VF-D7; the two figures of the specification.

---
Generated-by: Claude (Fable 5.2) | Verified-by: [S] items read at `772212f`; [D] items by
`math.log` and `scipy.stats.chi2` on 2026-11-29 | Reviewed-by: N
