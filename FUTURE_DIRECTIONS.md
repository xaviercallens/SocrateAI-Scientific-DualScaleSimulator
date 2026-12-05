# Future directions (pistes futures)

Started 2026-12-04 from the owner's memos of 2026-12-02 (veille report; E0 protocol), recorded in `ROADMAP.md`, section
"December 2026". Everything here is **Tier C**: leads, not claims, and not scheduled. Each lead enters `TODO.md` only once its prerequisite
and its pre-registration exist. References are given as in the memos, from a web search, **unpinned**: pin them (LeanMaster
`papers/foundations/`, file and lines) before citing them anywhere.

## 1. The "what condenses?" rule — calibration and tests

**Positive control, garage scale: E0** (coupled pendulums, Aubry–André). For small oscillations,
ω² x_n = (g/ℓ_n + 2k/m) x_n − (k/m)(x_{n+1} + x_{n−1}). This is Aubry–André with J = k/m and g/ℓ_n = V₀ + λ cos(2πβn + φ). The
self-dual point is λ = 2J, with dual pairs λ ↔ 4J²/λ (in units of J: 1 ↔ 4, 1.5 ↔ 2.67). The memo's prediction is
IPR_x(λ) = IPR_k(4J²/λ), with the transition in Arm V only. Arm P (random, equal variance) localises without a sharp transition, and
Arm 0 (uniform) checks the rig. The rig measures each mode's shape, so it gets both the width in position and, by Fourier transform,
the width in momentum. That second moment is what the published data lack.

Design notes for the twin (M9), derived by the session [D]. *Checked numerically on 2026-12-05 by the twin (PR #16,
`experiments/e0_twin/E0_TWIN_REPORT.md`):*
- *Notes 1 and 2 hold exactly, to about 1e-14.*
- *Note 3 was imprecise. The boundary twist of the dual is **Nφ + π**, because the phase sits on every one of the N bonds, not on one
  bond.*
- *The twin also found that the memo's three phases {0, 2π/3, 4π/3} are one configuration on the ring, and that the prediction
  IPR_x(λ) = IPR_k(4J²/λ) is exact on the physical ring only at reflection-symmetric phases φ ∈ (π/21)ℤ.*

The original notes, as written:

1. On a ring of N = 21 with β = 13/21, the dual basis is the discrete Fourier basis with its wavenumbers permuted, because 13 is
   coprime to 21. IPR_k from a plain DFT therefore equals the dual-basis IPR.
2. After removing the constant V₀ + 2J, the spectra map as spec H(J, λ) = (λ/2J) · spec H(J, 4J²/λ). Pair the modes by rescaled
   frequency.
3. The dual Hamiltonian carries the phase φ into the hopping, as a twist of the ring's boundary. It also carries a sign change, which
   on an odd ring is a further twist of π. Compare phase-averaged IPRs, or matched twists, not one configuration against another.
   On the open chain the duality is only approximate; the twin measures by how much.

Variants:

- **E0 v2, ring** (periodic boundary): the duality is exact for β = 13/21.
- **E0-bis, LC chain** (positive control): 21 resonators near 1 kHz, with C_n modulated. This is a generalised eigenproblem, which
  matches Aubry–André only for weak modulation with C_c ≪ C_n. Changing λ means changing capacitors. Sort the coils by their quality
  factor.
- **E0-ter, optics** (the missing negative control): a lens maps grating pitch d to λf/d, with self-dual pitch d* = √(λf) ≈ 0.25 mm at
  635 nm and f = 100 mm. A comb gives a comb, so the prediction is that nothing special happens at d*, and the observables vary
  continuously through it. **Safety:** never use DVD-burner diodes without goggles for their wavelength. Prefer the low-power 635 nm
  laser, and never look into the beam.
- **E0-D, public data first:** the Zenodo archive of the Aubry–André optical lattice clock (arXiv 2610.17499); the momentum distributions
  of New J. Phys. 11 (2009) 033023; position profiles of Lahini et al. (arXiv 0807.2845); theory on the momentum side, arXiv 1010.3093.

Further tests of the rule:

- **Displacement:** Aubry–André variants with a mobility edge, where exact duality is broken. The prediction is that the transition
  follows the generalised duality condition, not λ = 2J.
- **Transverse-field Ising chain:** Kramers–Wannier duality exchanges order and disorder, so a forced transition is predicted.
  Reference given: arXiv 2605.24086. Finite-size scaling at the self-dual critical point (Zhang and Ding, arXiv 1910.12538) gives a
  prediction with no free parameter.
- **Out of equilibrium:** Ising chains measured along a Fibonacci sequence (arXiv 2605.24086); self-dual criticality induced by
  decoherence (arXiv 2502.14034).
- **Negative control in a real system:** still missing (the compact boson is on paper only). Candidate: superconducting films on the
  BKT line.

## 2. Laboratory partners (E2, E3)

- **E2:** noise at the superconductor–insulator transition. Microwave radiometry of a quantum-critical hybrid Josephson array
  (arXiv 2409.09835) tests a non-equilibrium effective temperature whose voltage law is fixed by the dynamical critical exponent. Related:
  self-duality in indium-oxide films (arXiv 1504.08115), and superinsulators as a charge BKT phase.
- **E3:** dual Shapiro steps (I = 2nef), observed at PTB-Braunschweig, CNRS-Grenoble and Royal Holloway (arXiv 2605.14080). A single
  parameter drives the crossover between conventional and dual steps (Phys. Rev. B, "Conventional and dual Shapiro steps in small
  Josephson junctions"), and it can serve as the control axis.
- Contact one group at a time, CNRS-Grenoble first. Contact is the owner's to make. No number is claimed before measurement.

## 3. Black-hole entropy and dyon counting

- **Logarithmic corrections:** for quarter-BPS black holes in N = 4 the macroscopic log correction vanishes and agrees with the
  microscopic count (arXiv 1005.3044, 1106.0080).
- **Logarithms of the charge ratio:** Saha, Sen and Shanmugapriya (arXiv 2605.30417) find terms in the logarithm of the charge ratio,
  matched microscopically against Dijkgraaf–Verlinde–Verlinde and David–Jatkar–Sen, the system of chapter 40. Sen (arXiv 2606.17149)
  signals a different duality frame. The exact coefficient has not been read yet; this lead becomes M10.
- **Long run:** restitution to Chandrasekaran (WP7), and a well-posed question to the authors of 2605.30417 on the duality frame.

## 4. Lean ecosystem

- **Physlib** (formerly PhysLean, physlib.io; includes Lean-QuantumInfo), Lean4PHYS, PhysProver (arXiv 2601.15737). Check
  `docs/PHYSLIB_OVERLAP.md` before writing any physics module. Possible contributions upstream: the U(1) winding chain, the XY
  barrier, scalar focusing.
- **Modular forms:**
  - the formalised q-series library (arXiv 2607.01544: Jacobi triple product, Bailey's lemma, Rogers–Ramanujan);
  - `morley-smith-formal` (theta series of even unimodular lattices, checked with Comparator);
  - Hanke's ModularFormsKB (written by Claude under human direction, kernel-checked; the same method as ours).
- **Tau Ceti:** the theta and Jacobi modules are not at the pinned version, so there is an open slot. Contribute only if the Physlib
  inventory shows a real gap.

## 5. K3 selector

- **Fallback:** the symmetric selector (Fricke fixed point), judged elegant but ambiguous from N = 7. It is activated only by the
  pre-registered failure of the attractor selector's paired control.

## 6. Vacua filter (this repository)

- **Resolved models:** the Euler number and flux quantization of the resolved fourfold, with the gauge algebras of VF-J7 (half-integral
  quanta become possible). Without them the D3 tadpole of the 1 318 fans carrying an algebra is not known.
- **More physics:** matter at codimension two; Mordell–Weil and abelian factors.
- **Lean:** the two VF-J7 tallies still in Python, the 1 318 fans and the several-factor result.
- **Horizontal flux:** classes [ρ] beyond the toric divisors.

*Generated-by: Claude (Opus 5.5), 2026-12-04, from the owner's memos of 2026-12-02 | Verified-by: none (leads, Tier C); the
geometric-mean statement and the design notes of §1 were checked on paper only | Reviewed-by: N*
