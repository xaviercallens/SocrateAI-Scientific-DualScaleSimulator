# Campaign H1-exclusion-v1 — result (2026-11-29)

Run of `run.py` under the registration frozen at commit `30cd50f` (pushed before the run; the
script checked both). Numbers: `RESULT.json`. Tier **B** for the χ² values. **An exclusion record,
not the test of a prediction:** nothing in this run was blind (registration §7).

## 1. Guards, regression, reference

- Frozen layer and the five input hashes: unchanged.
- **Regression against test X4: exact.** χ² at the recorded parameters: 1404.279531 (ΛCDM) and
  1397.280842 (CPL), equal to the recorded values to the sixth decimal.
- Reference fits: no minimum below the recorded ones was found. CPL improvement over ΛCDM: 6.9987.
- Consistency rows: the point (−1, 0) returns E = 6.9987 and S = 0; the recorded CPL pair returns E = 0.

## 2. Candidates (primary cut, 1 580 supernovae)

E = χ²_min(candidate) − χ²_min(CPL); rule fixed in advance: "disfavoured at 99 %" iff E > 10.38.
S = χ²_min(ΛCDM) − χ²_min(candidate).

| slope λ | (w0, wa) | E | S | verdict | E estimated before the run |
|---|---|---|---|---|---|
| √(2/7) = 0.535 (caveated example) | (−0.957, −0.064) | 4.72 | +2.28 | not disfavoured at 99 % | 4.7 |
| √(2/3) = 0.816 | (−0.897, −0.149) | 6.31 | +0.69 | not disfavoured at 99 % | 6.4 |
| 2/√5 = 0.894 (caveated example) | (−0.876, −0.178) | 8.27 | −1.27 | not disfavoured at 99 % | 8.4 |
| √2 = 1.414 (the conjectured minimum) | (−0.669, −0.438) | 68.57 | −61.57 | **disfavoured at 99 %** | 67 |
| √(8/3) = 1.633 | (−0.539, −0.575) | 150.56 | −143.56 | **disfavoured at 99 %** | 146 |
| √6 = 2.449 | — | — | — | refused, not evaluated: the required dark-energy density cannot be reached | — |
| √(26/3) = 2.944 | — | — | — | refused, not evaluated: same reason | — |

Both starts of every candidate agree to better than 10⁻³; no nuisance parameter is at a bound. At
λ = √2 the fit is pushed to Ω_m = 0.344, h = 0.635; at √(8/3) to Ω_m = 0.364, h = 0.614.

No candidate is reported as preferred over ΛCDM: the largest S is +2.28, against a threshold of
9.33 that no (w0, wa) candidate can reach on these data.

**Disclosed variant (1 590 supernovae, no verdict):** E = 4.59, 6.35, 8.36, 69.35, 151.87 in the
same order. The same reading.

## 3. What this says

- Read as dark energy in a flat universe with a ΛCDM early history, an exponential runaway with
  slope √2 or √(8/3) is disfavoured by this data combination by 69 and 151 units of χ² relative to
  the best (w0, wa) fit, far beyond the registered 10.38. Steeper slopes cannot produce the
  required dark-energy density at all.
- The three slopes below the conjectured minimum are not disfavoured, and none improves on ΛCDM by
  more than 2.3.
- The estimates written before the run were within 4 % of the evaluated values at every slope: the
  quadratic approximation used in `VF_J0B_REPORT.md` held, even far from the best fit.

## 4. What it does not say

- **Nothing about any compactification.** The slope does not depend on the candidate geometry in
  this hypothesis set, and no geometric datum was certified or used.
- Gate VF-D is INCONCLUSIVE: the coupling of a rolling modulus to matter was not specified, so a
  long-range-force bound was not applied.
- The sources say these runaway examples describe a cosmology only once the other moduli are
  stabilised; the run assumes nothing about that.
- The 99 % line was measured with ΛCDM as the truth; that it holds when the candidate is the truth
  is assumed. At 69 and 151 the conclusion does not hang on that; at 8.27 it could.
- The same conclusion is already in the published literature for related data combinations
  (`LITERATURE_PINS.md` §4). This run adds the programme's own judge and data pins, not a discovery.
- Not independently re-run by a second party.

## 5. Reproduce

    python3 vacua_filter/tools/inputs.py --fetch
    python3 vacua_filter/campaigns/H1_exclusion_v1/build_candidates.py     # noise-free; rebuilds candidates.json
    python3 vacua_filter/campaigns/H1_exclusion_v1/run.py                  # loads the real data vector

---
Generated-by: Claude (Fable 5.2) | Verified-by: the guards, the regression against test X4 and the
consistency rows of `run.py` | Reviewed-by: N
