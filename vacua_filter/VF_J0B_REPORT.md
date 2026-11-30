# VF-J0b — option (b): can Layer T make the prediction sparse? (2026-11-29)

Run after the owner's choice at the stop point of VF-J0 (charter VF-D9): option (b) first, then
(a) or (c) according to the result. **No real data vector was evaluated.** Inputs: noise-free model
vectors, the 1 000 null mocks of VF-J0, and the two recorded numbers of test X4 (the DR2 best fit
and its improvement over ΛCDM). Every "estimate" below is a quadratic approximation built from
those, tier **X**; every other number is tier **B**. Layer T itself is tier **C** and a **draft**.

## 1. The question, fixed before the numbers

VF-J0 showed that on the present data a positive result at 99 % needs essentially one prediction,
lying on the best fit. So option (b) is met only if a hypothesis set of Layer T

1. gives at most two predictions the judge can tell apart,
2. passes gate VF-I (the score depends on the certified geometry, consistently across hypothesis draws), and
3. has a prediction estimated above the single-candidate 99 % threshold (6.04).

The criterion is not vacuous: a made-up single prediction placed on the recorded best fit meets
condition 3 (control in `journal/J0b_layer_t_screen.json`).

## 2. Layer T, version 0 (draft)

One canonical modulus rolling in V = V0 exp(−λφ), starting from rest. Two hypothesis sets
(`translate/layer_t.py`, `translate/hypothesis_sets.json`):

| set | rule | does the candidate's geometry enter? |
|---|---|---|
| H1 single runaway | λ as printed in the literature for a runaway limit (for a one-modulus limit with metric d/(2s²) and V ∝ s^(−k): λ = k√(2/d)) | **no** — the slope belongs to the type of limit |
| H2 assisted runaway | 1/λ_eff² = Σ 1/λ_i²; for N identical exponentials λ_eff = λ₁/√N | **yes** — N is read as a Hodge number of the candidate |

**Sources** (`LITERATURE_PINS.md` §4). The slopes of H1 are the values printed in
arXiv:2209.11821 (one-modulus limits: √2, √(2/3), √6, read on the page; two examples below the
conjectured bound, √(2/7) and 2/√5, which that paper itself calls "not enough to conclude one way
or another") and in arXiv:2405.09323 (√(8/3), √(26/3)). The conjectured bound for asymptotic limits
in four dimensions is λ ≥ √2; it is a conjecture. The assisted relation is eq. (6) of
arXiv:astro-ph/0506076, read on the page. **Reading N as a Hodge number is this draft's own
assumption; no source read makes it.** The sources also state that such examples describe a
cosmology only once the remaining moduli are stabilised.

**From a slope to (w0, wa).** The exact model is solved (`translate/quintessence.py`), and the pair
assigned to it is the one the judge itself reports on noise-free data of that model. A model the
(w0, wa) form cannot reproduce to 0.1 unit of χ² is refused, not approximated.

| λ | (w0, wa) | residual of the projection | χ² against it if ΛCDM is true |
|---|---|---|---|
| 0.2 | (−0.994, −0.009) | < 0.001 | 0.03 |
| 0.4 | (−0.976, −0.036) | < 0.001 | 0.43 |
| 0.6 | (−0.945, −0.081) | < 0.001 | 2.27 |
| √(2/3) = 0.816 | (−0.897, −0.149) | 0.001 | 8.27 |
| 1.0 | (−0.843, −0.222) | 0.002 | 19.96 |
| 1.2 | (−0.769, −0.318) | 0.002 | 45.8 |
| √2 = 1.414 | (−0.669, −0.438) | 0.005 | 101.8 |
| √(8/3) = 1.633 | (−0.539, −0.575) | 0.033 | 221 |
| 2.0 | — | 0.88: **refused** | — |
| √6 = 2.449 | — | **refused**: the required dark-energy density cannot be reached | — |

Controls (5 checks, 2 controls, `journal/J0b_quintessence.json`): the solver satisfies its
constraint and matches the slow-roll formula at small λ; λ → 0 gives the ΛCDM vector; a model with a
step in the dark-energy density is refused by the projection rule; a slope with no solution is
refused. Moving the reference Ω_m from 0.303 to 0.310 shifts the pair by 0.003. A published table
for the same potential (arXiv:2405.09323, Table 8, least-squares pairs at a slightly different
density) gives (−0.856, −0.191), (−0.689, −0.403), (−0.558, −0.559) at λ = 1, √2, √(8/3): within
0.02–0.04 of the pairs above, by a different extraction rule (as quoted by the reading agent).

All these models lie on one line of the (w0, wa) plane, of slope about −1.4. The recorded best fit,
(−0.858, −0.510), is not on it.

## 3. Result of the screen (candidates: the 75 Nikulin triples of family VF-E2)

**H1, slope by slope** (the same for every triple):

| λ | χ² against it if ΛCDM is true | estimated χ² above the best fit | estimated S |
|---|---|---|---|
| √(2/7) = 0.535 (caveated example) | 1.6 | 4.7 | +2.3 |
| √(2/3) = 0.816 | 8.3 | 6.4 | +0.6 |
| 2/√5 = 0.894 (caveated example) | 12.9 | 8.4 | −1.4 |
| √2 = 1.414 (the conjectured minimum) | 101.8 | 67 | −60 |
| √(8/3) = 1.633 | 221 | 146 | −139 |
| √6, √(26/3) | refused | refused | refused |

| | H1 single runaway | H2 assisted runaway |
|---|---|---|
| distinct slopes | 7 | 92, from 0.18 to 1.41 |
| refused by the projection rule | 2 | none |
| predictions the judge can tell apart | 4 | 5 |
| gate VF-I | not applicable: the geometry does not enter | **FAIL** — share of variance carried by geometry 0.32, permutation p = 0.999 |
| largest estimated S | +2.3 | +2.4, at λ = 0.62 |
| estimated above the single-candidate 99 % threshold (6.04) | none | none |
| estimated more than 10.38 above the best fit ("disfavoured at 99 %") | √2 and √(8/3) | 2 of 225 rows (λ ≥ 1) |

- **H1** does not depend on the candidate at all, and it is not one prediction but four. The
  slopes at and above the conjectured minimum √2 are estimated far outside what the data allow —
  and they would be rejected even if ΛCDM were exactly true. The three slopes below it are
  estimated inside the allowed region, none significantly better than ΛCDM.
- **H2** depends on the geometry, but not robustly: reading N as h¹¹ or as h²¹ reverses the order of
  the candidates, because the two Hodge numbers are anti-correlated across the triples. That is
  what the failed gate records. 171 of its 225 rows have λ < 0.4 and sit within half a unit of χ²
  of ΛCDM: the judge cannot tell them from ΛCDM or from one another.
- Along the whole exponential line the estimated score never exceeds 2.4, against 6.999 for the
  free (w0, wa) fit: this model class reaches about a third of the improvement the data offer.
  Published fits of the same potential report λ between about 0.4 and 0.7 with uncertainties of
  about 0.2 (arXiv:2405.17396, 2405.18747, 2504.04226, as quoted by the reading agent), which is
  where the estimated score peaks.

**Option (b): not met.** No hypothesis set gives a single prediction on the best fit; the one set in
which geometry enters fails the identifiability gate. A positive result is out of reach with this
Layer T on the present data.

## 4. Which branch follows

- **(a), exclusion — for H1 at λ ≥ √2.** This is the one place where the data have decisive power:
  the slopes at and above the conjectured minimum are estimated to be excluded by a wide margin, and
  steeper ones cannot even produce the required dark-energy density. The published analyses read
  for this screen say the same. This is an estimate (tier X), not an evaluation. Turning it into a
  registered evaluation is a short run — a handful of candidate points and two reference fits — but
  it needs the register frozen first, and three things the freeze cannot settle without the owner:
  1. Layer T is a draft written by the session's author; the owner has not reviewed it.
  2. Gate VF-D is not defined for a rolling modulus (its coupling to matter is unspecified), so by
     the specification's own rule the verdict at that gate is INCONCLUSIVE.
  3. The DR2 best fit was known when Layer T was written (register §4b).
- **(c), wait and build Layer F — for H2 and for anything positive.** H2 uses the Hodge numbers of
  the candidates, which are not yet certified in Lean, so by the specification's gating those
  candidates may not reach Layer C; and the present data cannot separate them anyway. What can be
  done meanwhile is VF-J1 and VF-J2 (the Lean statements for the K3 lattice and the 75 Hodge pairs).
  That needs a session in which the Lean build tool is allowed; it is refused in this one.

## 5. Limits of this screen

- Two hypothesis sets, both exponential. A different potential (a hilltop axion, for instance)
  moves the line in the (w0, wa) plane; this screen says nothing about it.
- The estimates rest on a quadratic approximation of the real-data likelihood around its recorded
  best fit, with the curvature measured on ΛCDM mocks. It reproduces the recorded improvement
  (6.84 against 6.999) and the single-candidate test of VF-J0, but far from the best fit it is
  crude: "67" and "146" mean "very large", not those digits.
- The geometry-independence of H1 is a property of this draft, in which the slope is attached to a
  type of limit. A Layer T that derived the type of limit from the candidate's certified data would
  be a different, and more interesting, layer; nothing read for this screen provides it.
- Not independently re-derived by a second party.

---
Generated-by: Claude (Fable 5.2), with one reading agent | Verified-by: the controls of
`journal/J0b_*.json`; the one-modulus slopes and the assisted relation read on the page |
Reviewed-by: N
