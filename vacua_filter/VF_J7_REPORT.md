# VF-J7 — gauge algebras forced on the generated bases (2026-12-02)

Status: formal layer, first stage; family VF-E4 with a forced singular fibre. Done on the owner's "do both horinzontla fluxes et models with
guage algebras" (VF-D15). **No data is evaluated, nothing is scored, nothing here is a prediction.** Literature in `LITERATURE_PINS.md` §7.
These results are **new and not reviewed** by the owner (the review of VF-D15 covers VF-J4f, VF-J5 and VF-J6).

## 1. What is decided, and how

For a generic Weierstrass model over a toric base, a toric divisor with forced orders (ord f, ord g) carries a Kodaira type (already
certified in Lean, VF-J4) and a gauge algebra, fixed by the type and, for IV, I₀* and IV*, by the monodromy of the leading
coefficients (Morrison–Taylor; Grassi–Morrison). With generic coefficients the monodromy is read off the monomials (Anderson–Taylor §9):

| type (orders) | algebra | rule used (generic coefficients) |
|---|---|---|
| II | none | — |
| III | su(2) | — |
| IV (≥2, 2) | su(3) / su(2) | su(3) iff the leading coefficient of g is a single monomial, even on D |
| I₀* (2, 3) | so(8) / g₂ | so(8) iff f₂ and g₃ are single monomials with f₂³ ∝ g₃² |
| I₀* (2, ≥4) | so(8) / so(7) | g₃ ≡ 0: so(8) iff f₂ is a single even monomial |
| I₀* (≥3, 3) | so(8) / g₂ | f₂ ≡ 0: so(8) iff g₃ is a single monomial, a cube on D |
| IV* (≥3, 4) | e₆ / f₄ | e₆ iff the leading coefficient of g is a single even monomial |
| III*, II* | e₇, e₈ | — |

"Single monomial" is certified: either two distinct monomials of the slice {⟨m, v_j⟩ ≥ −n, ⟨m, v_i⟩ = c} are exhibited, or one monomial with
six certificates that bound every coordinate of every slice monomial by its own — the certificates of VF-J4 with the level −1 replaced by c,
each checked by an exact integer test (`check_slice_certificate`). Applying Anderson–Taylor's rule beyond P¹-bundles, the evenness test on
the neighbouring curves and the I₀* proportionality test are this programme's derivations ([D] in the pins).

## 2. Results (tier B; `generators/toric_gauge.py`, `data/toric_gauge.json`)

**Against the printed list (tier B against tier L).** For P(O ⊕ O(n)) over P², the computed algebra equals Morrison–Taylor §5.1 for every
printed n: su₂ (4), g₂ (5), so₈ (6), f₄ (7, 8), e₆ (9), e₇ (10, 11, 12), e₈ (18); n = 0–3 carry none. The list was not used to build the rule.

**Over the 2 879 admitted generated fans:** 1 318 carry a forced gauge algebra (the other 9 fans with a forced fibre have type II only).
By divisor: su(2) 829 (569 from type IV, 260 from III), g₂ 343, f₄ 102, su(3) 69, so(8) 46, e₆ 2; **no so(7), e₇ or e₈** among the generated
fans (e₇ and e₈ occur only on the first family's P¹-bundles above). None of the 462 smooth-flagged fans carries an algebra, as it must (the flag
excludes orders (≥1, ≥2)).

**Several factors.** 70 fans carry two or three factors. On intersecting divisors only g₂ ⊕ su(2) (48), su(2) ⊕ su(2) (7) and su(2) ⊕ su(3) (1)
occur — each in Morrison–Taylor's printed list (6.1) of two-factor algebras; the other factors sit on disjoint divisors.

**Controls** (`--selftest`; each can fail and was seen to): treating every leading coefficient as a square turns the printed f₄ (n = 7) into e₆;
a uniqueness certificate with its constant shifted by one is rejected by the exact check; adding one monomial to a slice breaks its uniqueness.

## 3. What this step does not do

- **Resolved models.** The Euler number, c₂ and the flux quantization of the resolved fourfold (half-integral quanta become possible) need an
  explicit resolution and a pinned formula for each algebra; none is computed here. Without them the D3 tadpole of these 1 318 fans is not known.
- Matter at codimension two, Mordell–Weil and abelian factors, torsion; the (4, 6) points at codimension three beyond VF-J4's checks.
- **Not in Lean yet.** The rule and the certificates are in Python; a Lean version (the slice certificates generalized to level c, the
  evenness and proportionality tests) is the next step.
- That the generated fans are all toric bases (they are not a classification), or that any of these models is physical.

## 4. Reproduce

    python3 vacua_filter/generators/toric_gauge.py --selftest
    python3 vacua_filter/generators/toric_gauge.py --emit          # about 40 s with 4 processes

*Generated-by: Claude (Opus 5.5), 2026-12-02, with a reading agent | Verified-by: the comparison and controls above; the [S] passages of
`LITERATURE_PINS.md` §7 re-read by the session's main author | Reviewed-by: N*
