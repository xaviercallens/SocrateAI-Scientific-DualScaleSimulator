# Vacua filter — literature pins (VF-J0.10)

Fetched from arXiv on 2026-11-29. The PDFs are not committed; each is identified by its arXiv
version and sha256. **[S]** = the quoted passage was read by the session's main author on the page
given. **[A]** = quoted by a reading agent with page number, not re-read. Nothing here is typed from
memory. Tier of every value: **L**.

## 1. Nikulin triples (family VF-E2)

| what | source | sha256 (PDF) | page | status |
|---|---|---|---|---|
| existence conditions 1)–7) of an even 2-elementary lattice with invariants (t₊, t₋, a, δ); the triples are the (r, a, δ) for which both (1, r−1, a, δ) and (2, 20−r, a, δ) satisfy them | Alexeev, Nikulin, arXiv:math/0406536v6, Theorem 9.9 | `0f2b252025d978d0de36d2be4a2812995b97a2bf0ff779bb8582878e3a6c088a` | 121–122 | [S] |
| "There are in total 75 triplets (r, a, δ)" (attributed to Nikulin) | Goto, Livné, Yui, arXiv:1212.3399v5, Theorem 2.1 | `5238a88fba8bc21816980de771d1140674c27fca362298aa9d46dfeaa72b7135` | 4 | [A] |
| fixed locus: empty at (10,10,0); two elliptic curves at (10,8,0); otherwise a curve of genus g = (22−r−a)/2 and k = (r−a)/2 rational curves | Artebani, Sarti, Taki, arXiv:0903.3481v2, Theorem 3.1 | `6cb84208741a9af008b0563fd56e72cf97958069d239205f52260bbccd4f8b4b` | 10 | [A] |

**Computed check (tier B).** `tools/nikulin_table.py` generates the triples from the seven conditions
as printed and finds **75** (16 with δ = 0, 59 with δ = 1). Dropping any one of the seven conditions
changes the count (268, 130, 106, 87, 79, 77, 77), so each condition is exercised. Table:
`data/nikulin_triples.json`. Twelve triples have no image under r → 20 − r in the table; a "mirror"
control in VF-J2 must use the 63 that do.

## 2. Borcea–Voisin Hodge numbers (families VF-E1, VF-E2)

| what | source | sha256 (PDF) | page | status |
|---|---|---|---|---|
| h¹¹ = 5 + 3r − 2a, h²¹ = 65 − 3r − 2a | Artebani, Boissière, Sarti, arXiv:1501.07895v1 | `ad8ef235cadd7b60f7d4758ab105d2c5013dc5303f728ad58643341f2c812685` | 5 | [A] |
| h¹¹ = 11 + 5N − N′, h²¹ = 11 + 5N′ − N, with N fixed curves of total genus N′; N = (r−a+2)/2, N′ = (22−r−a)/2 | Cattaneo, Garbagnati, arXiv:1312.3481v1, Prop. 4.1 | `c9bbd30eb471e289b17bd4c1bafa27491f80f0ab46a60b1fbff5b19d0b4d1d8e` | 10 | [A] |

**The Enriques case (10,10,0): pinned on 2026-11-29, after VF-J0.** Ferrara, Harvey, Strominger,
Vafa, "Second-Quantized Mirror Symmetry", arXiv:hep-th/9505162v2
(`1f0fc2681f76c29e4fbc879ab9bdd68e8d30b9415491a1c6b0be3b1366fbda18`), §2, printed p. 3 [S]: X is "a
freely acting orbifold of K3 × T²" by Θ = θ₁θ₂, with θ₁ the free involution whose quotient "is
known as an Enriques surface" and θ₂ the inversion of T²; "Thus h^{1,1} = 11 … Thus h^{21} = 11",
"a Calabi-Yau space with Euler number zero". The abstract calls it "a self-mirror Calabi-Yau space
X with h¹¹ = h²¹ = 11". This agrees with the N-form at N = N′ = 0; the (r, a) form would give
(15, 15), and none of the three Borcea–Voisin sources above states the exception. The two forms
agree on the other 74 triples (computed, and proved in Lean: `bv_hodge`). One of the three sources prints "11 − 5N − N′" once (p. 37 of
arXiv:1212.3399v5) against "11 + 5N − N′" elsewhere: a misprint in the source, recorded [A].

## 3. Hard bounds (gate VF-D)

| bound | value as printed | source | sha256 (PDF) | page | status |
|---|---|---|---|---|---|
| gravitational-strength Yukawa range | "ranges < 38.6 µm" at 95 % confidence | Lee, Adelberger, Cook, Fleischer, Heckel, arXiv:2002.11761v1 | `ffcddf6d2c1a758f07112a3125ae8583254a3089b1022ac2cf459a052652504c` | 1, 5 | [A]; agrees with `audit/PRE_REGISTRATION.md` A7 |
| toroidal radius of the largest extra dimension | "less than 30 µm" (an implication of the 2σ constraints; no separate confidence level printed) | same | same | 5 | [A]; agrees with A7 |
| axion–photon coupling, helioscope | g_aγ < 0.66 × 10⁻¹⁰ GeV⁻¹ (95 % C.L.), for m_a ≲ 0.02 eV | CAST Collaboration, arXiv:1705.02290v2 | `789e52967331f03d4d32c56388e49670a8dc961509d12300faa42d7a1dd2a36b` | 1, 7 | [A] |
| axion–photon coupling, horizontal-branch stars | g_aγ < 0.66 × 10⁻¹⁰ GeV⁻¹ (95 % CL); 0.50 or 0.76 under other helium assumptions | Ayala, Domínguez, Giannotti, Mirizzi, Straniero, arXiv:1406.6053v2 | `369d25f522740056629691141bb252f3477e8c43aa883c657f55b196a3979006` | 1, 4 | [A] |
| reheating temperature from nucleosynthesis | T_RH > 4.1 MeV (95 %) | de Salas et al., arXiv:1511.00672v1 | `fce36d5ee2405e82455f30a946ba8eada645699e493fe8952aaaf0c00d378da2` | 1 | [A] |

**The modulus-mass bound is a spread, not a number.** The specification says "of order 10 TeV, exact
value to be sourced and fixed". What the sources print:

| statement | source | page | status |
|---|---|---|---|
| "the mass of the lightest modulus should be in a window between O(10) − O(1000) TeV … the lower bound is required for consistency with BBN" | Kane, Sinha, Watson, arXiv:1502.07746v1 (`b54da2bba5d5a7d663231c75ef3926c3dded9d1e0a5456adf9beff8b0384371a`) | 5 | [S] |
| T_r = c^{1/2} (10.75/g_*)^{1/4} (m_σ / 50 TeV)^{3/2} T_BBN, T_BBN ≃ 3 MeV, with Γ_σ = (c/2π) m_σ³/Λ², c "at most O(100)" | same, eqs. (4)–(5) | 5 | [S] |
| "Lifetimes shorter than about 10⁻² seconds require moduli masses larger than about 30 TeV" | Acharya, Kane, Kuflik, arXiv:1006.3272v3 (`c022a6707e7d6956d1e3f3b11c69c7e3b4dafa5cde15153d6dcb84b6dc66a8ad`) | 1 | [S] |

So the bound depends on the decay-width coefficient c and on the reheating temperature required:
10, 30 and 50 TeV all appear. The register must fix **one value with its (c, T_RH)**; that choice is
the owner's. At the freeze (VF-D15) it is **not applied in version 0**: `REGISTER.md` §5 gives the reason.

## 4. Layer T: slopes of exponential runaways (VF-J0b)

Convention used: V = V0 exp(−λφ), canonical φ, reduced Planck units (arXiv:2405.09323v2, eqs. (1.1),
(1.4) [A]). One source prints the exponent with the opposite sign (arXiv:1806.09718v2, eq. (12) [A]).

| what | value as printed | source | sha256 (PDF) | page | status |
|---|---|---|---|---|---|
| one-modulus limit, type II (Δd = 1), V ∼ f²/s, G_ss = 1/(2s²) | γ = √2 | Calderón-Infante, Ruiz, Valenzuela, arXiv:2209.11821v3, §3.2, eq. (3.12) | `dc9fc67b3c91d68cb8b330100b9087da51750c1384896ad868715ab0d77fd0dd` | printed 26–27 | [S] |
| one-modulus limit, type IV (Δd = 3), V ∼ A₃/s | γ = √(2/3) | same, eq. (3.13) | same | printed 27 | [S] |
| one-modulus limit, type IV, V ∼ A₁/s³ | γ = √6 | same | same | printed 27 | [S] |
| two-moduli examples below the conjectured bound | γ = √(2/7), γ = 2/√5; "not enough to conclude one way or another" | same, Tables 2 and 5 | same | PDF 33, 40, 42–43 | [A] |
| general relation for K = −log Π (sⁱ)^{dᵢ}, V = Σ A_l Π (s^k)^{l_k} | μ_lⁱ = −√(2/dᵢ) lᵢ | same, eqs. (2.51), (2.53), (4.4) | same | PDF 18–19, 44 | [A] |
| explicit compactifications | λ = √(8/3) and λ = √(26/3) | Andriot, Parameswaran, Tsimpis, Wrase, Zavala, arXiv:2405.09323v2 | `dbd4d73baacc35ccb7164902b4a68a0e9f6b6bd8e026d07d7314d1a38eae27b0` | PDF 50 | [A] |
| conjectured bound in asymptotic limits | "λ ≥ √2"; "to this day there is no known counter-example to this claim" | same | same | PDF 5 | [A] |
| the same bound, general dimension | c_d^strong = 2/√(d−2) | arXiv:2209.11821v3, eq. (2.13) | as above | PDF 9 | [A] |
| assisted relation | 1/λ_eff² = 1/λ₁² + 1/λ₂²; p_eff = 2/λ_eff² = Σ pᵢ; valid in the presence of a perfect fluid | Kim, Liddle, Tsujikawa, arXiv:astro-ph/0506076v2, eq. (6) | `2563db56edf414cacc842c8b325c32e54bd09bcd2a65ec5c95783f9aa80cee10` | 2 | [S] |
| (w0, wa) of the exponential potential, least-squares over 0.2 ≤ a ≤ 1, Ω_φ0 = 0.685 | λ = 1: (−0.8559, −0.1914); √2: (−0.6885, −0.4034); √(8/3): (−0.5584, −0.5586) | arXiv:2405.09323v2, Table 8 | as above | PDF 37 | [A] |
| thawing calibration | w_a ≈ −1.58 (1 + w₀) | Linder, arXiv:1501.01634v1, eq. (1) | `3a95c4ed34ba501263312bf06279e79fee9c87cc4836518a035f30f56c5f8a67` | 2 | [A]; the coefficient was not found in the paper it is attributed to (arXiv:0808.0189) |

Published constraints on λ in a flat universe, as quoted [A]: 0.42 ± 0.22 at 68 % (CMB + DESI +
Pantheon+; arXiv:2405.17396v2, PDF p. 17, which also states that the string values "conjectured to be
always greater than √2 … are excluded"); 0.60 +0.38/−0.27 (CMB + DESI + Union3; arXiv:2405.18747v1,
Table I); 0.698 +0.173/−0.202 (DESI DR2 + Planck distance priors + DESY5; arXiv:2504.04226v2,
Table I). These are other groups' fits on other data combinations, recorded for comparison only.

Caveats printed in the source and carried here [S]: the one-modulus examples embed in a
four-dimensional theory only if the remaining complex-structure moduli are stabilised, and they
"will not describe accelerated cosmologies until Kähler moduli stabilization is also achieved"
(arXiv:2209.11821v3, printed p. 27).

Not found in any source read: a general-N statement of the assisted relation (it is printed for
two fields and as a sum of power-law indices); any reading of N as a Hodge number.

## 5. Elliptic fibrations over toric threefold bases (VF-J4)

| what | as printed | source | sha256 (PDF) | page | status |
|---|---|---|---|---|---|
| monomials of f, g | "the elements of the dual lattice M = N* that satisfy ⟨m, v_i⟩ ≥ −4, −6 for f, g respectively" | Morrison, Taylor, "Non-Higgsable clusters for 4D F-theory models", arXiv:1412.6112v4 | `3739c13886385053379d9ce31abc047d867061748304ae38cc8b1da108e62247` | PDF 22 | [A] |
| orders on a divisor | deg_{Dα} f = min_{m∈F} ⟨m, w_α⟩ + 4, deg_{Dα} g = min_{m∈G} ⟨m, w_α⟩ + 6 | Anderson, Taylor, arXiv:1405.2074v4, eq. (4.2) | `8de2f7b970f9b8f9282b64b6424875313b71827b8ed0198f7c2b5ea9ba0b8d1d` | PDF 24 | [A] |
| orders on a curve D_i ∩ D_j | min(⟨u,v_i⟩ + ⟨u,v_j⟩ + 8) for f, + 12 for g | same, eq. (4.3); Taylor, Wang, arXiv:1510.04978v3, eq. (2.16) | as above; `747f3d4d30ea874992a49e9262013e021a5a842c76db70b0201ecad36e6a68d4` | PDF 24; PDF 9 | [A] |
| orders at a point D_i ∩ D_j ∩ D_k | min(⟨u,v_i⟩ + ⟨u,v_j⟩ + ⟨u,v_k⟩ + 12) for f, + 18 for g | Taylor, Wang, eq. (2.17) | as above | PDF 9 | [A] |
| excluded orders | (4, 6) on a divisor: "excluded" (2.18); the same on D_iD_j (2.19); (8, 12) at a point: "excluded" (2.20) | Taylor, Wang | as above | PDF 9–10 | [A] |
| the same, in words | (4, 6) on a divisor: "a 'non-minimal singularity' that cannot be resolved to give a total space that is Calabi-Yau"; on a codimension two locus: "again a non-minimal singularity"; at a point: "the degree of vanishing is not sufficient … for this we would need additional vanishing to order (8, 12)" | Morrison, Taylor | as above | printed 5–6 | [S] |
| orders-to-type table | I₀ (≥0, ≥0, 0); II (≥1, 1, 2); III (1, ≥2, 3); IV (≥2, 2, 4); I₀* (≥2, ≥3, 6); IV* (≥3, 4, 8); III* (3, ≥5, 9); II* (≥4, 5, 10); non-min (≥4, ≥6, ≥12) | Morrison, Taylor, Table 1 | as above | printed 5 | [S] |
| P¹ bundles over P² | "for n = 4 … (1, 2) … type III … su₂ … for n = 5, 6, …, 12, the associated gauge algebras are g₂, so₈, f₄, f₄, e₆, e₇, e₇, e₇, and for n = 18 the gauge algebra is e₈. For 13 ≤ n ≤ 17, there is a codimension two (4, 6) locus associated with a curve on S" | Morrison, Taylor, §5.1 | as above | printed 15–16 | [S] |
| the same family, count | "valid model with t = 18 … valid models for 0 ≤ t ≤ 12"; "a total of 14 distinct bases" | Anderson, Taylor | as above | PDF 47 | [A] |

**Comparison with the oracle (tier B against tier L).** For the family P(O ⊕ O(n)) over P², the
generator's oracle (`generators/toric_bases.py`) admits exactly n = 0, …, 12 and n = 18 — 14
bases — and gives the types III (n = 4), I₀* (5, 6), IV* (7, 8, 9), III* (10, 11, 12), II* (18),
each compatible with the algebra printed above; for 13 ≤ n ≤ 17 it finds the (4, 6) curve inside
the divisor. The printed list was not used to build the oracle.

**Not printed in any source read, and derived for this programme:** the criterion used for curves
*inside* a divisor — where the orders are (≥4, 5) [or (3, ≥6)], two distinct leading monomials of g
[of f] make the leading coefficient a section of a non-trivial bundle, which vanishes on a curve,
where the orders reach (4, 6). It reproduces the printed statement for 13 ≤ n ≤ 17.

**Euler number and tadpole (VF-J4b).**

| what | as printed | source | sha256 (PDF) | page | status |
|---|---|---|---|---|---|
| Euler number | "χ = 12 ∫_B c₁(c₂ + 30c₁²). (2.12)" | Sethi, Vafa, Witten, arXiv:hep-th/9606122v1 | `c82ba4003758068daefeeabdcab8c57be3c8c319f53609160f2e3fe867e1da41` | printed 7 | [S] |
| its hypotheses | "valid precisely for elliptic four-folds with (i) a section, and (ii) a smooth Weierstrass model. If either condition is relaxed, the formula does not hold." | same | same | printed 8 | [S] |
| tadpole | "I = χ/24"; "the tadpoles can be canceled in a supersymmetric fashion by inclusion of branes if and only if I is a positive integer"; over P³ "χ/24 = 972" | same | same | PDF 3, 6 | [A] |
| Hodge relation | "χ(X) = 6(8 + h^{1,1} + h^{3,1} − h^{2,1}). (2.6)" | Klemm, Lian, Roan, Yau, arXiv:hep-th/9701023v2 | `078ddc08f929741a615c8341e14188104771fef05c3dcb94cfaf48c683f06ce2` | PDF 8 | [A] |
| fourfolds over toric Fano bases, X₆ fibre: (c₁³)_B, χ, h¹¹, h³¹ | P³: 64, 23328, 2, 3878 · F₀⁽²⁾: 54, 19728, 3, 3277 · F₁⁽²⁾: 56, 20448, 3, 3397 · F₂⁽²⁾: 62, 22608, 3, 3757 · (P¹)³: 48, 17568, 4, 2916 · P¹ × F₁⁽¹⁾: 48, 17568, 4, 2916; "∫_B c₁c₂ = 24"; "h₂₁ = 0 for all fibre types and all bases" | same, Tab. 6.1 | same | printed 23 | [S] |

**The whole table (VF-J4c), read on the page [S].** Its 18 rows, as (h₁₁ of the base, c₁³, χ of the
X₆ fibration): (1, 64, 23328) · (2, 54, 19728) · (2, 56, 20448) · (2, 62, 22608) · (2, 54, 19728) ·
(3, 48, 17568) · (3, 52, 19008) · (3, 44, 16128) · (3, 48, 17568) · (3, 50, 18288) · (3, 50, 18288) ·
(3, 46, 16848) · (4, 42, 15408) · (4, 44, 16128) · (4, 40, 14688) · (4, 46, 16848) · (5, 36, 13248) ·
(5, 36, 13248). The blow-up generator (`generators/toric_blowups.py`) finds 18 Fano fans carrying
exactly these triples; the table was used only to compare.

**Comparison with the oracle (tier B against tier L).** `generators/toric_intersections.py` computes
c₁³ from the fan and finds c₁·c₂ = 24 on all 37 bases. For the six bases above it gives the same
c₁³ and, through the formula, the same χ. The table was not used to build the oracle. F₀ × P¹ is
(P¹)³ in another presentation and gives the same numbers. For the two remaining flagged bases
(n = 3 and F₂ × P¹, which are not Fano) no published value was read.

## 6. Four-form flux on smooth Weierstrass elliptic fourfolds (VF-J5)

Fetched from arXiv on 2026-11-30 by a reading agent; the passages marked **[S]** here were re-read by the session's main author on
the PDF pages given (PDF page = printed page + 1 for Collinucci–Savelli and Krause–Mayrhofer–Weigand). Everything not so marked is
**[A]**. Tier L.

| what | source | sha256 (PDF) | page | status |
|---|---|---|---|---|
| Weierstrass model `Y² = X³ + fXZ⁴ + gZ⁶` in a WP²,₃,₁ bundle over B₃, F = c₁(O(1)⊗K⁻¹), the section Z = 0 has Poincaré dual F − c₁(B₃); total Chern class c(Z₄) = c(B₃)(1+2F)(1+3F)(1+F−c₁)/(1+6F) (eq. (9)); constraint F²(F − c₁) = 0 so on Z₄, F² = F·c₁ (eq. (10)); c₂(Z₄) = 12F² + c₂(B₃) − c₁²(B₃) (eq. (11)) | Collinucci, Savelli, arXiv:1011.6388 (v2) | `d5b43f8a08045d792d2c7fe3fe09f9b90fa3553b0094e11c0f839d61ce35c4d1` | 5–6 (PDF 6–7) | [S] |
| a Poincaré-preserving G₄ satisfies ∫G₄·D·D′ = 0 for all D, D′ ∈ H¹'¹ ∩ H²(Z₄, Z) (eq. (12)); "if G₄ is to preserve Poincaré invariance … c₂(Z₄) must always be even, so that G₄ can be shifted back to zero" | same | same | 6 (PDF 7) | [S] |
| **Proposition**: for any smooth complex manifold of complex dimension at most three, c₂ − c₁² of its tangent bundle is always even (proof by Wu classes); the term 12F² is twice a Poincaré dual of an integral 4-cycle | same | same | 6–7 (PDF 7–8) | [S] |
| abstract: "for smooth, elliptically fibered Calabi–Yau fourfolds with a Weierstrass representation, the flux is always integrally quantized"; conclusion c₂(Z₄)/2 ∈ H⁴(Z₄, Z); "the hypotheses … constitute no restriction on the base B₃"; resolved fourfolds "will evade our proposition, and may induce half-integrally quantized fluxes"; minimal flux gives ½∫G₄∧G₄ = ⅛∫c₂² = χ/24 + 60 (eq. (17)) | same | same | 1, 9, 32 | [A] |
| smooth models "can be constructed in practice (even if sometimes it could be not sufficient)" from an almost Fano base (anticanonical bundle nef and big); "if c₁(B₃) becomes negative on some 2-cycle" the total space is singular | same | same | 5 (PDF 6) | [S] |
| quantization G₄ + ½c₂(Ŷ₄) ∈ H⁴(Ŷ₄, Z) (eq. (4.5)); Lorentz-invariance conditions ∫G₄∧π*[D_a]∧π*[D_b] = 0 and ∫G₄∧[Z]∧π*[D_a] = 0 (eq. (4.4)); tadpole N_D3 + ½∫G₄∧G₄ = χ(Ŷ₄)/24 (eq. (4.12)) | Krause, Mayrhofer, Weigand, arXiv:1109.3454 | `c75d5ab6dc3d872dfd234ad6a3f9a1f155509f7da1ea36ce30ada101a8a16371` | 23, 24, 25 (PDF 24–26) | [S] |
| intersection numbers: ∫D_a D_b D_c Z = ∫_B D_a D_b D_c (B.4); ∫D_a D_b Z Z = −∫_B D_a D_b c₁(B₃) (B.5) | same | same | 47 (PDF 48) | [S] |
| the paper's eq. (4.7), c₂(Y₄) = c₂(B₃) − c₁² + 12[Z]², differs from Collinucci–Savelli (11) (it gives ∫c₂² = −8256 on P³, not +8256): **not used** | same | same | 24 | [A] |
| a G₄ ∈ H⁴_V (vertical): G₄ = m^{AB} ω_A∧ω_B; Θ_{AB} = ∫G₄∧ω_A∧ω_B; Lorentz invariance Θ_{0α} = 0, Θ_{αβ} = 0 (eqs. (2.15)–(2.18)); a minimal integral basis of H⁴_V is "a hard question" (footnote 3) | Grimm, Hayashi, arXiv:1111.1232 | `c2162598e955a649dbee9eeaae848e7e941a9737d09511191ff5b3cd2e44e01b` | 8–10 | [A] |
| a smooth fourfold with G₄ of type (2,2), primitive, one leg on the fibre; condition γ·D_i·D_j = 0 and γ·D_i·(F+K) = 0 (eq. (4.6)); H_V spanned by products of H¹'¹; for generic a₆ the horizontal flux is trivial in homology | Braun, Collinucci, Valandro, arXiv:1107.5337 (v3) | `2d80d0a664a066c1ac1403ad08b12705da4d260eadf28cb5e5da66788f2e474a` | 5, 11–14 | [A] |
| quantization of the M-theory flux G/2π − λ/2 ∈ H⁴(Y, Z), λ = p₁/2, for spin Y; λ/2 integral iff the intersection form on H⁴ is even | Witten, hep-th/9609122 (v2) | `47ef4175ee8844f48d93972ca2dcb39619912e520e1394e4f8d9c37a874d92d2` | 2–3, 9 | [A] |
| ∫c₂² = 480 + χ/3; I = χ/24 = 12 + 15∫c₁³ (with ∫c₁c₂ = 24); χ = 12∫c₁(c₂ + 30c₁²); valid "precisely for elliptic fourfolds with (i) a section, and (ii) a smooth Weierstrass model"; **the flux term is not in this paper** | Sethi, Vafa, Witten, hep-th/9606122 | `c82ba4003758068daefeeabdcab8c57be3c8c319f53609160f2e3fe867e1da41` | 3, 5–6, 8–9 | [A] |
| the flux tadpole χ/24 = (1/8π²)∫G∧G + n | Dasgupta, Rajesh, Sethi, hep-th/9908088 | `b8c3c546f14093412b89997a5768861955ed265d96357f1d8caf6b116527e411` | 2 | [A] |

Correction recorded: arXiv:1006.0226 is Grimm–Weigand, *On Abelian Gauge Symmetries and Proton Decay in Global F-theory GUTs*, not Grimm–Krause–Weigand
(that is arXiv:0912.3524, not fetched); nothing was used from it.

**Derived here (tier B, not in any source as written).** (i) With F = S + c₁ and S·S = −c₁·S (CS (10)–(11) by substitution; KMW (B.5)),
c₂(Y) = c₂(B) + 11c₁² + 12 S·c₁. (ii) For a vertical flux G = aⁱ S·D_i + bⁱʲ D_iD_j, the two Lorentz conditions are the pairings of G with
its own generators, so ∫G² = aⁱ(G·S·D_i) + bⁱʲ(G·D_iD_j) = 0 for every vertical flux that satisfies them: the vertical sector adds nothing to the tadpole. That such a
flux vanishes as a class follows from the positivity of ∫G∧G on self-dual fluxes (Hodge–Riemann), which is standard but was **not read** here.
(iii) Not covered by any of these sources and not treated: horizontal fluxes at special complex structure (BCV, where a non-vertical Lorentz-invariant flux exists on a smooth
fourfold), resolved models with gauge algebra, and torsion in H⁴(Y, Z).

## 7. Gauge algebras forced on toric divisors (VF-J7)

Fetched from arXiv on 2026-12-02 by a reading agent; the passages marked **[S]** were re-read by the session's main author in the PDF
text (page offsets: Morrison–Taylor printed = PDF − 1; Anderson–Taylor printed = PDF − 2; Grassi–Morrison printed = PDF). Tier L.

| what | source | sha256 (PDF) | page | status |
|---|---|---|---|---|
| Table 1: II "none"; III "su(2)"; IV "su(3) or su(2)"; I₀* "so(8) or so(7) or g₂"; IV* "e₆ or f₄"; III* "e₇"; II* "e₈"; "the precise gauge algebra is fixed by monodromy conditions that can be identified from the form of the Weierstrass model" | Morrison, Taylor, arXiv:1412.6112v4 | `3739c13886385053379d9ce31abc047d867061748304ae38cc8b1da108e62247` | 5 (PDF 6) | [A] |
| "For type IV and IV∗, the monodromy is determined by the leading coefficient in g. For a type IV codimension one singularity, if ĝ₂ is a perfect square, then there is no nontrivial monodromy and the gauge algebra is su₃; otherwise it is su₂"; "for a type IV∗ singularity the gauge algebra is e₆ (no monodromy) if ĝ₄ is a perfect square, and f₄ otherwise"; so₇ "occurs only when ĝ₃ vanishes identically and f̂₂ is not a perfect square; in all other cases the gauge algebra (of generic models) is g₂" | same | same | 12–13 (PDF 13–14) | [S] |
| I₀*: "x³ + f̂x + ĝ = (x − α)(x − β)(x + α + β) and the gauge algebra is so(8)"; "(x − λ)(x² + λx + µ) and the gauge algebra in so(7)"; "In all other cases, the gauge algebra is g₂" | same | same | App. A, 30 (PDF 31) | [A] |
| monodromy covers: IV "ψ² − (g/z²)\|z=0", I₀* "ψ³ + (f/z²)\|z=0·ψ + (g/z³)\|z=0" (irreducible g₂, two components so(7), three so(8)), IV* "ψ² − (g/z⁴)\|z=0" | Grassi, Morrison, arXiv:1109.0042v2, Table 4 | `37568911632631e10096aeccfcc19926364022bc483e820cccd70bbef0324368` | 12 | [A] |
| **generic coefficients on a toric divisor**: "When there is no restriction other than the vanishing of certain monomials, g₂(u, v) is only guaranteed to be a perfect square if it contains only a single even monomial u²ⁿv²ᵐ"; IV*: e₆ "only possible when it is a single even monomial"; I₀*: "The generic gauge algebra factor is g₂. The algebra becomes so₈ when f₂³ = cg₃² … which is only possible when each contains only a single monomial"; "so₇, which occurs when g₃ = 0 and f₂(u, v) is not a perfect square" | Anderson, Taylor, arXiv:1405.2074v4, §9 (stated for P¹-bundles over toric surfaces) | `8de2f7b970f9b8f9282b64b6424875313b71827b8ed0198f7c2b5ea9ba0b8d1d` | 60–61 (PDF 62–63) | [S] |
| the same paper prints the so₈ monomials as "f₂ = au³ⁿv³ᵐ, g₃ = bu²ⁿv²ᵐ", inconsistent with f₂³ = cg₃² (the exponents are swapped; Morrison–Taylor App. A has f̂ = Aû², ĝ = Bû³): **the consistent form is used** | same | same | 61 | [A] |
| comparison list, P(O ⊕ O(n)) over P²: n = 4 su₂; n = 5, …, 12: g₂, so₈, f₄, f₄, e₆, e₇, e₇, e₇; n = 18 e₈ | Morrison, Taylor, §5.1 | as above | 15–16 (PDF 16–17) | [S] (already in §5) |
| the only two-factor algebras on intersecting divisors: "su₂ ⊕ su₂, su₂ ⊕ su₃, su₃ ⊕ su₃, g₂ ⊕ su₂, so₇ ⊕ su₂" (6.1) | same | same | 19 (PDF 20) | [A] |

**Derived here [D].** (i) Applying Anderson–Taylor's rule to every generated toric base (they state it for P¹-bundles; the argument — a generic
member of a linear system spanned by two or more monomials is not a square — does not use the bundle structure). (ii) A single monomial m on D_i is
"even" (a square of a section) iff its order ⟨m, v_j⟩ + n along every curve D_i·D_j is even: in each torus chart of D_i those orders are the
exponents of the two local coordinates. (iii) For I₀* at orders (2, 3) with single monomials f₂ ∝ m_f, g₃ ∝ m_g: f₂³ ∝ g₃² iff 3·ord_j(m_f) = 2·ord_j(m_g)
for every adjacent j; with g₃ ≡ 0 the cubic is x(x² + f₂), so₈ iff f₂ is a square; with f₂ ≡ 0 it is x³ + g₃, so₈ iff g₃ is a cube.

## 8. Horizontal four-form flux (VF-J8)

| what | source | sha256 (PDF) | page | status |
|---|---|---|---|---|
| the integral horizontal (2,2) lattice "does not contain any elements generically. When we fix some of the complex structure moduli, some integral four-forms can become of type (2, 2). This is precisely what happens for the integral cycle (4.10), which becomes of type (2, 2) when a₆ factorizes as a₆ = ρτ" | Braun, Collinucci, Valandro, arXiv:1107.5337v3 | `2d80d0a664a066c1ac1403ad08b12705da4d260eadf28cb5e5da66788f2e474a` | 13 | [S] |
| the tuned model "Y₋Y₊ − z⁶ρτ − XQ = 0 (4.4)", "generically describes a smooth fourfold"; cycle σ_ρ (4.5); flux γ_ρ ≡ σ_ρ − [ρ]·F (4.10); γ_τ = −γ_ρ (4.14); τ constant ([ρ] = 6K̄) gives a trivial γ_ρ | same | same | 11–12 | [A] |
| tadpole: "Q^F_D3 = −½∫G₄∧G₄ = −∫_{B₃} c₁(B₃)·[ρ]·(6c₁(B₃) − [ρ]) = −∫_{B₃} c₁(B₃)·[ρ]·[τ] (4.27)" | same | same | 14 | [S] |
| "the second Chern class of such Calabi-Yau manifolds is always even"; G₄ + c₂/2 ∈ H⁴(Z) | Collinucci, Savelli, arXiv:1011.6388v2 (§6 above) | as in §6 | 4–5 | [A] |
| "x² ≅ x·λ modulo 2 … the intersection form on H⁴(X, Z) is even when λ is divisible by two" (3.5) | Witten, hep-th/9609122v2 (§6) | as in §6 | 8 (PDF 9) | [A] |
| N = χ/24 − ½∫G∧G/(2π)² (2.1); supersymmetry: G of type (2,2) and primitive, "it implies that G is self-dual and hence in particular that ∫G∧G/(2π)² ≥ 0, (2.6) with equality only if G = 0"; "N must be positive. Only membranes and not anti-membranes … preserve the same supersymmetry"; ∫G∧G/(2π)² ≤ χ/12 (2.7) | Gukov, Vafa, Witten, arXiv:hep-th/9906070v2 | `75aaae80e32dc80d2b1b9de71c71260e737b2f9de19ea3876cc104639c2a9679` | 2–4 (PDF 3–5) | [S] for (2.6)–(2.7) |
| "If G obeys the shifted quantization condition … the right hand side of (2.1) is always integral" | same | same | 3 (PDF 4) | [A] |

**Derived here [D].** (i) With G₄ integral (Collinucci–Savelli) and the intersection form even (Witten (3.5) with λ = −c₂ even), ½∫G∧G is an integer;
with (2.6)–(2.7), 0 ≤ ½∫G∧G ≤ χ/24 for any supersymmetric flux and no anti-D3-branes. (ii) For [ρ] = D_i a toric divisor, ρ = x_i and τ a generic
section of 6c₁ − D_i (effective), so (4.27) gives T_i = 6c₁²·D_i − c₁·D_i² per unit. (iii) That γ_ρ is primitive is not printed; it follows from
γ·D·D′ = 0 if H¹'¹ does not jump at a₆ = ρτ, which BCV do not state. (iv) χ is unchanged on the tuned locus (a smooth deformation).

## Not opened

Nikulin's 1979/1983 papers and the originals of Voisin and Borcea (not on arXiv); references [6–8]
of arXiv:1006.3272 and [18] of arXiv:1502.07746; the supplemental material of arXiv:2002.11761; any
neutron-star cooling table.

---
Generated-by: Claude (Fable 5.2), with one reading agent | Verified-by: [S] passages read on the
page; the 75 count recomputed from the printed conditions | Reviewed-by: N
