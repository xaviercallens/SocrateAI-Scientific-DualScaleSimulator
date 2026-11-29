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

**Not pinned: the Enriques case (10,10,0).** None of the three sources read states its Hodge pair
or excludes it from the (r, a) formula. The specification gives (11, 11). The N-form at N = N′ = 0
gives (11, 11); the (r, a) form gives (15, 15). The two forms agree on the other 74 triples
(computed). A source stating (11, 11) for the free quotient is still to be fetched before VF-J1
writes it as a Lean statement. One of the three sources prints "11 − 5N − N′" once (p. 37 of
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

## Not opened

Nikulin's 1979/1983 papers and the originals of Voisin and Borcea (not on arXiv); references [6–8]
of arXiv:1006.3272 and [18] of arXiv:1502.07746; the supplemental material of arXiv:2002.11761; any
neutron-star cooling table.

---
Generated-by: Claude (Fable 5.2), with one reading agent | Verified-by: [S] passages read on the
page; the 75 count recomputed from the printed conditions | Reviewed-by: N
