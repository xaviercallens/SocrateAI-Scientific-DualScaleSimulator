# Vacua filter — register, version 0 (IN FORCE)

**Frozen at the exit of VF-J0 on 2026-12-02, on the owner's instruction "freeze vf-J0 to let the lopp go beyond"
(decision VF-D15 in `README.md`).** It applies only to runs that start after the commit that adds this file to the lock
(`FROZEN.json`); campaign H1-exclusion-v1 keeps its own registration. Every value that was `TBD` in the draft is filled
below, and each fill says where it comes from: **[VF-D10]** an earlier decision of the owner, **[H1]** the registration of
campaign H1-exclusion-v1, **[VF-D15]** filled by the session under the owner's freeze instruction, chosen so that it cannot
help a candidate pass. A change to anything here opens version 1; it does not edit version 0.

**What this register can and cannot produce on the present data (stated before any run).** The ceiling of S for a fixed
(w0, wa) is 6.999 (§4), below the registered threshold 10.38 (§6): **no candidate can pass on DESI DR2**, whatever the
generator does. Gate VF-R needs survival under two hypothesis sets, and H2, the only set in which geometry enters, fails gate
VF-I (§5). So version 0 enables exclusion records (as H1-exclusion-v1) and tests against a later data release; it does not
enable a positive result on the present data.

Charter and names: `README.md`. Tiers as in `ROADMAP.md`. Evidence tags used below: **[S]** read at
the source on 2026-11-29 (file quoted); **[D]** derived here by arithmetic from [S] values, no run;
**[M]** from memory or from the specification, not pinned. One [M] item survives the freeze (§4b, gate VF-D for a rolling
modulus); it changes no verdict, because that gate returns INCONCLUSIVE for every candidate of Layer T v0 [VF-D10].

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
- **SH0ES-calibrated variant** (the specification's second execution): **not in version 0** — the judge does not have it [VF-D15].
- **Hold-out.** None in version 0. Thirteen BAO points are too few to split, and no second
  supernova compilation is in the repository. Stated as a limit, not worked around.
- **Sample size for the BIC.** n = 1580 + 13 + 3 = 1596, ln n = 7.3753 [D]. (χ² at the truth has
  1595 degrees of freedom, because the judge profiles the supernova offset.)

## 2. Judge (Layer C, version 0)

`Likelihood.chi2_full(Om, h, ombh2, w0, wa, cmb_mode="paper")` of `x4_core.py` at the pinned hash,
loaded in place and unchanged through `judge/judge.py`. The wrapper blanks the real data vectors
when the judge is built; a real vector can be installed only by an explicit `allow_real=True`,
which no code of VF-J0 uses. For each candidate: (w0, wa) come from Layer T and are held fixed;
(Ω_m, h, ω_b) are profiled by a bounded Nelder–Mead fit with one restart, with the bounds and the
w0 + wa < 0 convention of `x4_bao_cmb_sn.py`; the supernova offset is profiled analytically [S].
Measured in VF-J0: one evaluation 4.8 ms on one thread; one profiled score about 370 evaluations.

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

Consequence for the threshold, **measured in VF-J0 on 1 000 null mocks** (`VF_J0_REPORT.md` §3;
tier B). If the candidate set is dense in the (w0, wa) plane, the best S of a null campaign is the
CPL improvement on that mock. Its quantiles are 4.46 (90 %; interval 4.10–5.03), 6.00 (95 %;
5.52–6.50) and 9.33 (99 %; 8.05–10.38), compatible with χ² with 2 degrees of freedom (p = 0.088).
The 99 % threshold lies **above the ceiling**: on the present data a dense family cannot produce a
result above it, whatever the generator does. The most it can report is the 2.17σ already recorded
in addendum A6 of `audit/PRE_REGISTRATION.md` (27 nulls of 1 000 reach 6.999).

The best case for a sparse family, also measured: a single candidate placed in advance exactly on
the real-data best fit has a 99 % null threshold of 6.04, and 6 nulls of 1 000 reach 6.999
(p = 0.007, about 2.5σ one-sided). With two independent candidates that chance is about 0.014. So
a positive result at 99 % is reachable only if Layer T restricts the admissible (w0, wa) to
essentially one value, lying on the best fit. Whether the geometry restricts anything is what gate
VF-I of §5 measures. Resolution of the judge: 0.055 in w0, 0.207 in wa, correlation −0.89.

## 4b. Layer T, version 0 (written on 2026-11-29 after the owner chose option (b); frozen as drafted [VF-D10], files under the lock)

- **Model.** One canonical modulus with V = V0 exp(−λφ), thawing from rest
  (`translate/quintessence.py`). Tier C as a description of any compactification.
- **Hypothesis sets** (`translate/hypothesis_sets.json`, `translate/layer_t.py`): H1 "single
  runaway", the slopes printed in the literature for runaway limits (seven values, from √(2/7) to
  √(26/3); `LITERATURE_PINS.md` §4), a property of the type of limit, not of the candidate; H2
  "assisted runaway", λ_eff = λ₁/√N with N read as a Hodge number of the candidate (this draft's
  own assumption).
- **Screen of 2026-11-29** (`VF_J0B_REPORT.md`): with these two sets, no single prediction lies on
  the best fit, and the set in which geometry enters fails gate VF-I. Option (b) of the VF-J0 stop
  point is not met.
- **Projection rule.** The (w0, wa) of a model is the pair the judge reports on noise-free data
  generated by the exact model at the reference nuisance point (the recorded ΛCDM fit of test X4).
  If the minimum χ² of that fit exceeds 0.1, the model is **REFUSED**, not approximated. Measured:
  residual ≤ 0.005 up to λ = √2, 0.033 at λ = √(8/3), 0.88 at λ = 2 (refused); no solution with
  the required density at λ = √6 (refused). `journal/J0b_quintessence.json`.
- **Exclusion statistic** (for option (a)). E = χ²_min(candidate) − χ²_min(CPL) on the same data.
  A candidate is reported "disfavoured at 99 %" if E > 10.38, the upper end of the interval of the
  99 % quantile measured on the nulls (§4). This treats the candidate as the hypothesis under test.
- **What was known when this was written — stated because it limits what any result can mean.**
  The DR2 best fit, (w0, wa) = (−0.858, −0.510), was on record before Layer T was drafted. A
  candidate found near it on DR2 is therefore **not a prediction**; only a later data release can
  test one. The slopes of H1 are taken from the literature, not from the data.
- **Gate VF-D for a rolling modulus is not settled.** A modulus light enough to roll today mediates
  a long-range force unless its coupling to matter is suppressed (the standard argument; its source
  is still to be pinned [M]); the register does not yet say how
  that coupling is fixed for a candidate. Until it does, gate VF-D returns INCONCLUSIVE for every
  candidate of this layer, and a Layer C number for it is a pipeline record, not a verdict.

## 5. Gates (lexicographic; a failed gate ends the evaluation and is journaled with its reason)

| gate | content | decidable by | control that must fail |
|---|---|---|---|
| VF-F | every theorem of the candidate's family holds; axioms are `propext`, `Classical.choice`, `Quot.sound` only; `native_decide` certificates labelled apart | Lean kernel | a tampered certificate |
| VF-D | imported hard bounds respected | table lookup | a candidate placed beyond each bound |
| VF-P-a | necessary conditions that are decidable (family, flux rank) | Layer F | — |
| VF-P-b | "no massless modulus": **a hypothesis flag**, never a verdict | not decidable here | — |
| VF-I | identifiability: over geometries × hypothesis draws, the share of the score's variance carried by the geometry is at least **0.5** [VF-D15; the draft's placeholder], with a permutation p-value ≤ 0.01 (`calib/identifiability.py`). Measured on H2 in VF-J0b: share 0.32, p = 0.999 — **fails** (`journal/J0b_layer_t_screen.json`) | permutation test within hypothesis draws, registered seeds | a Layer T map that ignores the geometry must fail |
| VF-R | the candidate survives under at least two Layer T hypothesis sets | Layer T | a candidate built to pass under one set only |

- VF-P of the specification is split. In the K3×K3 sources read for Stream 2, flux alone fixes no
  Kähler modulus, and the fixing of the remaining moduli is argued generically, not computed. So
  the second half cannot be a gate. Families VF-E1 to VF-E3 fail VF-P-a by construction and run with
  a visible flag; VF-E3 is not scored at all (charter VF-D7).
- VF-I is added to the specification. Without it a ranking can be a property of Layer T alone.
- **Hard bounds for VF-D** — sources fetched and hashed in VF-J0 (`LITERATURE_PINS.md`):
  Yukawa range < 38.6 µm and toroidal radius < 30 µm (arXiv:2002.11761; agrees with
  `audit/PRE_REGISTRATION.md` A7); axion–photon coupling g_aγ < 0.66 × 10⁻¹⁰ GeV⁻¹ at 95 % from
  CAST (arXiv:1705.02290, for m_a ≲ 0.02 eV) and from horizontal-branch stars (arXiv:1406.6053).
  The Eöt-Wash exclusion curve exists as figures only, so the gate uses the two printed numbers.
  **Modulus mass: not applied in version 0** [VF-D15]. The sources print "O(10) TeV", "about 30 TeV" and a
  50 TeV normalisation, depending on the decay coefficient c and on the reheating temperature, and no pinned source fixes
  c. The only modulus of Layer T v0 is the thawing field itself, whose mass is of order H₀ (m² = λ²V with V of the order of
  the dark-energy density) [D]: any TeV floor would reject every candidate for a reason that is a property of Layer T, not of
  the geometry. A Layer T that carries a spectrum of heavy moduli opens version 1 with a value and its (c, T_RH).
  **Neutron-star cooling: not applied in version 0** [VF-D15] — no table opened.
- **Layer T hypothesis sets H1, H2**: as in §4b, at the hashes of the lock [VF-D10]. Frozen per campaign; a change opens a new campaign.

## 6. Calibration

- **Null.** Joint mock data vectors drawn from the real covariances around the ΛCDM best fit of
  `X4_RESULT.md` §3 (a recorded value; no new fit to real data). A full campaign, with the same
  budget and the same initial `strategy.py`, runs on each mock.
- **Threshold.** The q-quantile of the best S over null campaigns. **Rule:** the registered q must
  satisfy N_null · (1 − q) ≥ 10, so that at least ten nulls are expected above the threshold.
  That is q ≤ 0.90 with 100 nulls, 0.95 with 200, 0.99 with 1000 [D]. The specification's "99 %
  from at least 100" would rest on the single largest null. The threshold is reported with a
  bootstrap interval.
- **Conservative threshold, measured in VF-J0 (N_null = 1000).** For any family whose outputs are
  pairs (w0, wa), the best S of a campaign is at most the CPL improvement on the same data (§4), on
  every dataset, whatever the generator does. The quantiles of the CPL improvement on nulls are
  therefore a valid loop threshold that needs no agent run on nulls and no trials-factor
  accounting: **4.46 (90 %), 6.00 (95 %), 9.33 (99 %)**, intervals in §4. It is conservative: a
  sparse family has a lower exact threshold, which costs one profiled score (about 2 s on one
  thread) per candidate per null. **q = 0.99** [H1], and the registered threshold is **10.38**, the upper end of the
  bootstrap interval of the 99 % quantile [H1], for S and for the exclusion statistic E alike.
- **Injection–recovery.** A fixed (w0, wa) is injected into mocks; the loop must return it above the
  threshold in at least 80 % of realisations. Otherwise the sensitivity is reported as insufficient.
  **Injected point: the recorded DR2 best fit (w0, wa) = (−0.858, −0.510), at its own amplitude** (no scaling), on the
  null-mock generator of VF-J0 [VF-D15]. **Expected outcome, written before any run** (tier X): the injected improvement is
  of the size of the real-data one (6.999), below 10.38, so recovery in 80 % of realisations is not expected and the
  registered result is then "sensitivity insufficient".
- **Formal standard.** Lean reproduces the 75 Hodge pairs of VF-E2 from a pinned table before
  Layer F is pointed at VF-E3 or VF-E4.
- **Campaign budget**: **one pass over a candidate list frozen in the campaign's own registration; no adaptive
  iteration** (no agent loop exists in version 0) [VF-D15]. Every candidate of the list counts as a trial; the conservative
  threshold of §6 needs no trials count.

## 7. Write scope

The agent writes `strategy.py` and `certificates/` only. The frozen statements, Layer T and Layer C
are read-only to it. Their hashes are checked at every iteration by a hook, not by an instruction;
a changed hash stops the campaign. Control: an edit to a frozen file must stop a dry run.

**Version 0, as enforced** [VF-D15; deviation stated]: every campaign runner calls `tools/check_frozen.guard()` before it
loads anything (as `campaigns/H1_exclusion_v1/run.py` does), so a changed hash stops the run in code, not by instruction. The
write-scope hook is **not installed** in the session's settings; `tools/hook_settings_snippet.json` installs it.

## 8. Reporting

- Outputs are tier X before calibration, and FIT or exclusion after it. No tier is raised by an agent.
- Every Layer T quantity is printed with its tier and its hypothesis set.
- A candidate above the threshold triggers a human review before any report.
- Rejections and their reasons are journaled and counted in the budget.

## 9. Text appended to `audit/PRE_REGISTRATION.md` at the freeze (A11 was used by campaign H1-exclusion-v1, so this is A12)

> **A12. Vacua filter, general register — no prediction is registered by this addendum.** A separate programme, the
> vacua filter, is registered in `vacua_filter/REGISTER.md` (version 0, frozen 2026-12-02). It amends nothing
> above: P1–P3 and A1–A10 keep their text and verdicts. Its outputs are FIT or exclusion records
> about generic compactification families; none is a statement about K3 × T², about a level, or
> about any parameter of this file.

## 10. Rulings adopted at the freeze

Rulings VF-D3 to VF-D7 of the charter (judge, Lean layout, calibration size, milestones, VF-E3 unscored) are adopted as
defaulted, by the freeze [VF-D15]. The owner reviewed the frozen Lean statements (VF-D12, and VF-D15 for those added after
it). The choice at the VF-J0 stop point is VF-D9/VF-D10: option (b) screened and not met, then exclusion records (a). Still
outside the register: the two figures of the specification, which did not survive the paste.

---
Generated-by: Claude (Fable 5.2), draft 2026-11-29; frozen by Claude (Opus 5.5) 2026-12-02 | Verified-by: [S] items read at
`772212f`; [D] items by `math.log` and `scipy.stats.chi2` on 2026-11-29 | Reviewed-by: Y for the freeze instruction (VF-D15); the fills marked [VF-D15] are the session's
