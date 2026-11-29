# Campaign H1-exclusion-v1 — registration

**Frozen by the commit that adds this file. That commit is pushed before any real data vector is
loaded; `run.py` refuses to start otherwise.** This is the register entry in force for this run.
The general loop register (`../../REGISTER_DRAFT.md`) stays a draft where it does not concern it.

Owner's word, 2026-11-29: **"freeze and run"**, given in answer to three stated points, which are
therefore part of this registration:

1. Layer T version 0 and its two hypothesis sets are used as drafted (`VF_J0B_REPORT.md` §2).
2. Gate VF-D is recorded as INCONCLUSIVE for a rolling modulus: its coupling to matter is unspecified.
3. The result is an **exclusion record**, not the test of a prediction: the DR2 best fit was known
   when Layer T was written.

## 1. What is run

Hypothesis set **H1** only: one modulus in V = V0 exp(−λφ), the slope λ being a value printed in
the literature for a runaway limit (`LITERATURE_PINS.md` §4). H2 is **not** run: it needs Hodge
numbers of the candidates, which are not certified in Lean.

Candidates: `candidates.json`, built before this freeze on noise-free model data
(`build_candidates.py`). Seven slopes. Each admitted slope carries the pair (w0, wa) given by the
registered projection rule; a refused slope is not evaluated.

## 2. Data and judge

DESI DR2 BAO `ALL_GCcomb` (13 points) + Pantheon+SH0ES with its full STAT+SYS covariance + three
CMB distance priors (R, ℓ_A, ω_b). Hashes: `../../README.md` §6, re-checked by `tools/inputs.py`.
Judge: `x4_core.py` at its pinned hash, unchanged, through `judge/judge.py`. Scope: late-time dark
energy in the (w0, wa) form, ΛCDM early universe.

**Primary cut: 1580 supernovae.** Disclosed variant: the 1590 cut, numbers reported, **no verdict**
(the thresholds below were measured on the 1580 configuration).

## 3. Procedure (`run.py`, in this order)

1. Guards: the frozen layer matches `FROZEN.json`; the five input hashes match; this file,
   `candidates.json` and `run.py` are the committed versions; the commit is on a remote branch.
2. Regression: χ² evaluated at the ΛCDM and CPL parameters recorded by test X4 must equal the
   recorded values (1404.2795 and 1397.2808 on the primary cut) within 10⁻⁴. **If not, the run
   stops and no candidate is evaluated.**
3. Reference fits on the same data: ΛCDM and CPL. χ²_min of each is the smaller of the value found
   and the value recorded.
4. Each admitted candidate: (Ω_m, h, ω_b) profiled at its fixed (w0, wa), from two starts (the
   recorded ΛCDM and CPL nuisance points); the supernova offset profiled by the judge.
5. Consistency rows, which are not candidates: the point (−1, 0) must return E equal to the CPL
   improvement and S = 0; the recorded CPL pair must return E below 10⁻³. If not, the run stops.

## 4. Statistics and decision rule

- **E = χ²_min(candidate) − χ²_min(CPL).** A candidate is reported **"disfavoured at 99 %"** if and
  only if **E > 10.38**; otherwise "not disfavoured at 99 %". 10.38 is the upper end of the interval
  of the 99 % quantile of the CPL improvement measured on 1 000 nulls (`VF_J0_REPORT.md` §3.1).
- **S = χ²_min(ΛCDM) − χ²_min(candidate)** is reported. No candidate can be reported as preferred:
  S cannot exceed the CPL improvement (6.999 on record), and the threshold for that is 9.33.
- **Convergence.** If the two starts of a candidate differ by more than 10⁻³, the row is
  NON-CONVERGED and receives no verdict. A nuisance parameter at a bound is flagged.
- **Calibration, and its limit.** The quantile was measured with ΛCDM as the truth. That it also
  holds when the candidate is the truth is assumed, not measured.

## 5. Gates

| gate | status in this run |
|---|---|
| VF-F | not applicable: no geometric datum enters H1 |
| VF-D | INCONCLUSIVE (point 2 above) |
| VF-P | flag: nothing is said about moduli stabilisation; the sources say these examples describe a cosmology only once the other moduli are stabilised |
| VF-I | not applicable: the slope does not depend on the candidate — **so the result is about slopes, and about no compactification in particular** |
| VF-R | one hypothesis set run |

## 6. Expectations written before the run (tier X estimates of `VF_J0B_REPORT.md` §3)

| λ | estimated E | expected verdict |
|---|---|---|
| √(2/7) = 0.535 (caveated example) | 4.7 | not disfavoured |
| √(2/3) = 0.816 | 6.4 | not disfavoured |
| 2/√5 = 0.894 (caveated example) | 8.4 | not disfavoured |
| √2 = 1.414 | 67 | disfavoured |
| √(8/3) = 1.633 | 146 | disfavoured |
| √6, √(26/3) | refused | not evaluated |

The run also tests these estimates: a large disagreement is reported as a failure of the quadratic
approximation, whatever the verdicts.

## 7. What was known beforehand

The DR2 best fit (−0.858, −0.510) and its improvement over ΛCDM (6.999), from test X4; published
fits of the same potential on related data (`LITERATURE_PINS.md` §4), which already report slopes
of about 0.4–0.7 and state that slopes of √2 and above are excluded. Nothing in this run is blind.

## 8. Reporting

Results go to `RESULT.json` and `RESULT.md` in this directory. Wording: "disfavoured at 99 %",
"not disfavoured at 99 %", never "confirmed", "predicted" or "detected". Tier of every number: B
(computed with controls) for the χ² values; the reading of a slope as a property of a
compactification stays tier C.

## 9. What this run does not do

It does not test any compactification candidate, any K3 surface or any level. It does not amend
P1–P3 of `audit/PRE_REGISTRATION.md`. It does not run the agent loop, hypothesis set H2, a hold-out
or the SH0ES-calibrated variant. It is one look at one data combination, with nothing blind.

---
Generated-by: Claude (Fable 5.2) | Verified-by: the guards of `run.py` at run time | Reviewed-by:
the owner's "freeze and run" covers the three points above; the file itself was not read by a second party
