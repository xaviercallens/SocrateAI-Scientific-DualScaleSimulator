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
the owner's, and it stays `TBD` in `REGISTER_DRAFT.md`.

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

## Not opened

Nikulin's 1979/1983 papers and the originals of Voisin and Borcea (not on arXiv); references [6–8]
of arXiv:1006.3272 and [18] of arXiv:1502.07746; the supplemental material of arXiv:2002.11761; any
neutron-star cooling table.

---
Generated-by: Claude (Fable 5.2), with one reading agent | Verified-by: [S] passages read on the
page; the 75 count recomputed from the printed conditions | Reviewed-by: N
