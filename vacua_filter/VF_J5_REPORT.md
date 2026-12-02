# VF-J5 — the flux layer for smooth Weierstrass elliptic fourfolds (2026-11-30)

Status: formal layer only, family VF-E4 (elliptic fourfolds over the generated toric bases, with flux). Done on the owner's "va y flux et
certification" (2026-11-30). **No data is evaluated, nothing is scored, nothing here is a prediction.** Tiers as in `README.md`; literature
inputs are pinned in `LITERATURE_PINS.md` §6, with the passages that carry the result re-read by the session's author.

## 1. What this step is, and why it is small

The flux of a smooth Weierstrass elliptic fourfold with a section is much more constrained than the flux of the K3×K3 census of VF-J3.
Reading the sources (§6 of the pins) gives three facts, and the rest follows from them:

1. **Quantization is integral.** For a smooth Weierstrass Calabi–Yau fourfold with section over a smooth base, c₂(Y)/2 is integral, so
   G₄ itself is integrally quantized (Collinucci–Savelli: the proposition that c₂ − c₁² is even on any smooth complex manifold of
   dimension at most three, applied to the base; the term 12F² is twice a class). Tier L.
2. **Lorentz invariance** of a vertical flux means ∫G₄∧π\*D_a∧π\*D_b = 0 and ∫G₄∧S∧π\*D_a = 0 (Krause–Mayrhofer–Weigand (4.4)). For
   G = aⁱ S·D_i + bⁱʲ D_iD_j these two families are exactly the pairings of G with its own generators, so ∫G² = aⁱ(G·S·D_i) + bⁱʲ(G·D_iD_j) = 0:
   **a vertical flux that satisfies them contributes nothing to the tadpole.** (An identity; that such a flux is then zero as a class follows from the
   positivity of ∫G∧G on self-dual fluxes, standard but not read here.)
3. **The tadpole** N_D3 + ½∫G₄² = χ(Y)/24 (KMW (4.12)) with χ/24 = 12 + 15∫c₁³ (Sethi–Vafa–Witten, with ∫c₁c₂ = 24).

So in the vertical sector the flux layer reduces to one number per base: the D3 charge **N_D3 = 12 + 15 c₁³**, a positive integer. This is a finding about
the formal layer, not a statement that no flux exists: horizontal fluxes at special complex structure, resolved models with gauge algebra and torsion in H⁴ are
**not covered** (§5).

## 2. What was computed (tier B; `generators/toric_flux.py`, `data/toric_flux.json`)

The algebra of classes on Y is built exactly: polynomials in the Chern classes c₁, c₂, c₃ of the base and the zero section S, with S·S = −c₁·S and
degree-4 truncation, and the total Chern class c(Y) = c(B)(1+2F)(1+3F)(1+F−c₁)/(1+6F), F = S + c₁ (Collinucci–Savelli (9)). On every generated fan whose
Weierstrass model can be smooth (no stratum with forced orders (≥ 1, ≥ 2): **462 fans**, 1 with 4 rays, 7 with 5, 26 with 6, 85 with 7, 343 with 8):

| check | result |
|---|---|
| c₁(Y) = 0 | holds |
| c₂(Y) = c₂(B) + 11c₁² + 12 S·c₁ (CS (11) with S² = −c₁S) | holds |
| χ(Y) = ∫c₄(Y), from the Chern class above, equals Sethi–Vafa–Witten's 12(24 + 30c₁³) | holds on all 462: **an independent route to the pinned formula**; it does not depend on c₃(B) |
| ∫c₂(Y)² = 576 + 120c₁³ = 480 + χ/3 | holds on all 462 |
| N_D3 = χ/24 = 12 + 15c₁³ is a positive integer | holds; **c₁³ ranges over 24–72, so N_D3 over 372–1 092** (P³: c₁³ = 64, χ = 23 328, N_D3 = 972) |
| c₂(B) − c₁² is even against every toric divisor | holds on **all 4 639** generated fans, smooth-flagged or not (a finite check of Collinucci–Savelli's proposition) |

The 462 flagged fans have c₁³ > 0 and −K_B nef (this is the regularity of VF-J4d: "no forced orders" ⟺ weak Fano), i.e. the almost-Fano condition that
Collinucci–Savelli mention as a route to smoothness. **The flag is a necessary condition for a smooth model, not a proof that one exists**; the paper itself says
the route "could be not sufficient".

**Controls** (`--selftest`, each can fail and does): S·S = +c₁·S gives a χ different from SVW's; F = S (no c₁ shift) breaks c₁(Y) = 0 or c₂(Y); ∫c₁c₂ = 23 instead of 24
changes χ; χ does not depend on c₃(B) (SVW has no c₃ term); adding an odd class to the pairing fails the parity check on P³; the unshifted parity check passes on P³.

## 3. In Lean (`ToricFlux{Defs,Statements,Proofs}.lean`)

Six theorems, all new statements. **For every integer c₁³** (omega): ∫c₂(Y)² = 576 + 120c₁³ = 480 + χ/3 with χ = 12(24 + 30c₁³) (`flux_c2_squared`); χ = 24·(12 + 15c₁³), so the D3
charge is an integer (`flux_tadpole_integral`); the minimal flux of Collinucci–Savelli, ∫c₂²/8 = χ/24 + 60 (`flux_minimal_flux`). **Over P³**: 972 D3-branes and χ = 23 328 (`flux_p3`).
**On the finite tables** (kernel evaluation): the D3 charge is positive on every smooth-flagged base that has an intersection table in the package (`flux_tadpole_positive`), and
c₂ − c₁² is even against every toric divisor on every base that has one — the 37 + 18 + 53 tables (`flux_c2_even`), the finite form of Collinucci–Savelli's proposition.
Gates: ten data files regenerate identically and the flux checks and their controls pass; `lake build` 0 (100 jobs); no `sorry` 0; axiom audit 0 — **135 theorems audited, 0 failing** (with the
3 904 fans of §VF-J4f); lock 0. Negative controls, run on 2026-11-30 with `--reuse-cache` (`python3 vacua_filter/tools/lean_gate.py --negative-control --reuse-cache --only false_flux_c2_squared_constant,false_flux_p3_charge,parity_check_inverted,false_statement_342_ray7_fans,tampered_witness_in_ray7_data,verdict_check_inverted,false_statement_ray8_admitted_2199`): the `sorry` control went red as designed (G1 0, G2 1, G3 1; 136 theorems audited, 1 failing), and each of the seven mutations makes `lake build` exit 1 — three for the flux files (a false constant, a false P³ charge, an inverted parity check) and four for the 7- and 8-ray files (a false fan count, a false admitted count, an inverted verdict check, a tampered witness). The run records only that the build fails, not which line failed; the journal `journal/J1_J2_lean_gate.json` carries the exit codes. A first attempt was stopped by the system for low memory before any control finished, which is why the gate now takes `--reuse-cache` for the `sorry` control too.

## 4. Two findings worth keeping

- **The D3 charge is large and varies by a factor ≈ 3 over the generated bases** (372 to 1 092 for G₄ = 0), set entirely by c₁³; it is the same number for all
  vertical-flux choices. It is an integer, so there is never an obstruction from the tadpole at this level, and a base is not distinguished by it in any way
  that matters physically (tier C, and not claimed).
- **A corrected source.** Krause–Mayrhofer–Weigand's eq. (4.7) as printed disagrees with Collinucci–Savelli (11) (it gives ∫c₂² = −8 256 on P³); the computation here
  uses (11), which reproduces Sethi–Vafa–Witten's ∫c₂² = 480 + χ/3, and the pins say so.

## 5. What this step does not do

- **Horizontal fluxes.** Braun–Collinucci–Valandro exhibit, on a smooth fourfold at special complex structure, a non-vertical Lorentz-invariant flux with
  −½∫G² = −∫_B c₁[ρ][τ]. Not treated; it needs the complex-structure locus, not only the base.
- **Resolved models and gauge algebras.** The 1 327 admitted generated fans that carry a forced singular fibre need a resolution, and then half-integral quantization
  is possible (Collinucci–Savelli, §9 as quoted). Not treated.
- **Torsion** in H⁴(Y, Z), and a **minimal integral basis** of the vertical lattice (Grimm–Hayashi, footnote 3: "a hard question"). Not treated.
- **That a smooth model exists** for a flagged base, **that G vanishes as a class** (positivity of ∫G∧G not read), and the physics of the D3 charge (tier C).
- The 3 904 fans certified by the first oracle with 7 and 8 rays have no intersection table in Lean; the flux statements in Lean cover the bases that have one.
  The 462 Python results cover all of them.
- The statements of this layer are **new**: the owner's review of 2026-11-30 (VF-D12) covers the statements frozen before them, not these.

## 6. Reproduce

    python3 vacua_filter/generators/toric_flux.py --selftest
    python3 vacua_filter/generators/toric_flux.py --emit          # about a minute
    python3 vacua_filter/tools/lean_gate.py

**Review (added 2026-12-02):** the owner reviewed these statements on 2026-12-02 (VF-D15 in `README.md`); the sentences above that say they are not covered by VF-D12 remain true of VF-D12.

*Generated-by: Claude (Sonnet 5.5), 2026-11-30 | Verified-by: the checks and controls above; the literature passages marked [S] in `LITERATURE_PINS.md` §6
were re-read | Reviewed-by: N*
