# VF-J8 — horizontal four-form flux: what base data decide (2026-12-02)

Status: formal layer; family VF-E4, the 462 smooth-flagged bases. Done on the owner's "do both horinzontla fluxes et models with guage algebras"
(VF-D15). **No data is evaluated, nothing is scored, nothing here is a prediction.** Literature in `LITERATURE_PINS.md` §8. These results are
**new and not reviewed** by the owner.

## 1. The answer in one paragraph

**Whether a horizontal flux exists cannot be decided from the base.** Integral horizontal (2,2) classes exist only on special loci of complex
structure; for the generic Weierstrass models of this programme there is none (Braun–Collinucci–Valandro p.13, read on the page). What base data
do decide is (a) the **budget** any supersymmetric flux must fit, 0 ≤ ½∫G∧G ≤ χ/24 = 12 + 15c₁³, with ½∫G∧G an integer, and (b) for BCV's family of
horizontal fluxes at the locus a₆ = ρτ, the **tadpole of each choice**, ∫_B c₁·[ρ]·(6c₁ − [ρ]) per unit, from the intersection numbers alone.

## 2. Computed (tier B; `generators/toric_hflux.py`, `data/toric_hflux.json`)

For each of the 462 smooth-flagged bases and each toric divisor, [ρ] = D_i (ρ = x_i, τ a generic section of 6c₁ − D_i):
T_i = 6c₁²·D_i − c₁·D_i², the tadpole ½∫G² of one unit; n units cost n²T_i, leaving N_D3 = χ/24 − n²T_i.

| result | value |
|---|---|
| toric divisors examined | 3 534 |
| T_i < 0 | **none** |
| T_i = 0 | 134 divisors on 124 bases, all with c₁²·D_i = c₁·D_i² = 0: by positivity (GVW (2.6)) a primitive flux there would vanish |
| T_i > 0 | from 2 to 198 |
| one unit fits the budget | on every divisor of every base: the largest T_i is 18.5 % of χ/24 |
| units allowed on the best divisor of a base | from 3 (P³: T = 92, χ/24 = 972) to 20 |

So BCV's construction never runs into the tadpole at one unit on these bases; the number of units, not their existence, is what the budget limits.
That no T_i is negative is consistent with positivity: had one been, the corresponding flux could not be supersymmetric.

**Controls** (`--selftest`): P³ gives T = 4·1·23 = 92 on each divisor and at most 3 units; (P¹)³ gives 48 on each divisor (a second base, computed
from its fan); taking a₆ in 5c₁ instead of 6c₁ changes T on P³ to 76; a budget reduced below T rejects one unit.

## 3. What this step does not do

- It does not show that horizontal flux exists on any base: BCV's tuned model is smooth by their dimension count (p.11), not checked here; that
  γ_ρ is primitive is derived (it needs H¹'¹ not to jump at a₆ = ρτ), not printed.
- [ρ] is taken among the toric divisors only; other effective classes with 6c₁ − [ρ] effective are not enumerated.
- Horizontal fluxes other than BCV's family (GVW §2.5: components of G₃ type) are not treated.
- Not in Lean yet: T_i uses the intersection tables that are in Lean (VF-J4b, VF-J6), so a kernel check of the table above is a direct next step.

## 4. Reproduce

    python3 vacua_filter/generators/toric_hflux.py --selftest
    python3 vacua_filter/generators/toric_hflux.py --emit

*Generated-by: Claude (Opus 5.5), 2026-12-02, with a reading agent | Verified-by: the controls above; the [S] passages of
`LITERATURE_PINS.md` §8 re-read by the session's main author | Reviewed-by: N*
