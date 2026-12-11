# DualScaleSimulator — roadmap

Last updated 2026-12-04 (section "December 2026" added from the owner's memos of 2026-12-02). Decisions and their evidence:
`audit/DUALSCALE_TO_STREAMS_DECISIONS_2026_09_28.md`. Task list: `TODO.md`. Future leads: `FUTURE_DIRECTIONS.md`. Session re-orientation: `scripts/session_status.sh`.
(`specs/roadmap.md` is the September strategy note that started the AXE 1–3 work; it is history, not this roadmap.)

Tiers follow Mathesis: **A** kernel-verified and adequate · **B** exact/numeric with negative control ·
**L** literature · **C** conjecture · **X** exploratory. Nothing in this repository is above B except
what it imports from LeanMaster / Stream 1 and cites by SHA.

## Where the programme stands

| track | state | evidence |
|---|---|---|
| Six-axis simulation pipeline (quintessence, symmetron, tadpole Lean, moonshine, NANOGrav, Kummer-Langevin + TDA) | runs end-to-end, telemetry byte-reproducible, CI green | `TELEMETRY_PROVENANCE.json`, CI run 36473488754 |
| Local `proofs/` | review-only; 78/83 theorems standard-axiom, 5 fail (`BuscherRules.inv_inv`, 4 × `HoloAlg`); replacement is external LeanMaster. *Dated note 2026-12-05: 8 axioms of `BuscherRules.lean` and `HoloAlg.lean` derive False; both files are OUT OF THE BUILD (F6, owner's decision), see `audit/F6_RETRACTION_BUSCHER_HOLOALG_2026-12-05.md`.* | `audit/lean_axiom_report.json`, `audit/lean_replacement_map.md` |
| Free parameters | 6 → 2 (`mu_sym`, `c4_pta_product`), by imported Ω_Λ and a ψ = φ/φ₀ rewrite — **not** a derivation; 2 → 0 closed by derivation, tested only as the hypothesis change M0 | `audit/zero_param_loop/REPORT.md`, `audit/reverse_zero/` |
| M0 vs data | 0.86σ from ΛCDM without CMB priors, **2.16σ disfavoured with** them; DR2 CPL 1.63σ is a pipeline action, not a P1 verdict | `audit/reverse_zero_r2/` |
| K3 × T² blind re-derivation | v3: 68 agree / 0 disagree / 261 not computed of 332 LeanMaster targets; rigidity 3 of 35 | `audit/k3t2_rigidity_v3/REPORT.md` |
| TDA instrument | alpha path validated on real Re6Zr vortex maps; lower-star path needs a value-distribution-preserving null; three pipeline defects repaired with a regression guard; CMB lenses null | `audit/tda_validation/`, `audit/FLUID_TO_COSMOLOGY_BRIDGE.md` |
| Which K3 | level 12 is **fitted, not forced**; level 7 is Stream 1's; no criterion selects | `audit/K3_SELECTION.md` |
| Modular potential (L1) | built, invariant to ~1e-30, opt-in; log mode shows a level-dependent force over y = 0.30–2.00; L5 ODE runs incomplete | `specs/LEANFLOW_ARCHITECTURE.md`, `audit/l5_level_runs/` |
| Vacua filter (VF) | general register v0 frozen 2026-12-02 (VF-D15), no positive result possible on DR2; Layer F in Lean: 334 theorems on the open PRs #13 (VF-J8) and #14 (VF-J7), 255 on #13 alone, 199 on main | `vacua_filter/README.md`, `vacua_filter/REGISTER.md` |
| Papers / deposit | Zenodo v2 `10.5281/zenodo.22872083` (2026-09-21); GitHub pre-release `v0.2.0-audit-2026-09-28` | `project_zenodo_deposit` memory, `audit/PAPER_FACTS.md` |

## The three decisions of 2026-09-28

- **D1 — modular potential: gated, not adopted.** Adoption needs the L5 criterion met in log mode
  *and* a generic-start trajectory reaching a stable late-time state.
- **D2 — no level chosen; N becomes an explicit reported parameter.** Both levels run; selection only
  by an observable that discriminates or a structural criterion that provably selects.
- **D3 — finish L5, pre-registered (A10), log mode, starts at y ∈ {0.5, 0.8, 1.2}, bounded Jacobian,
  two skeptics.**

## Milestones (in order; each has a checkable exit)

1. **M1 — level explicit** (`.claude/workflows/level-explicit-parameter.js`). Exit: `workshopcosmo`
   takes `level` and `potential` as arguments; `FRICKE_Y` is derived; a test shows the modular
   potential's output changes with `level` and the double well's does not (documenting the defect,
   not hiding it); default behaviour byte-identical to `TELEMETRY_PROVENANCE.json`.
2. **M2 — L5 verdict** (`.claude/workflows/l5-level-observable.js`). Exit: A10 committed before data;
   ≥ 1 completed run at each N from each start; skeptic reports; `audit/l5_level_runs/REPORT.md`
   with one of {met, not met, inconclusive} and the numbers.
3. **M3 — adoption gate decision** (manual, user). Reads M2. If met + attractor: L2 (Γ₀(N)⁺ fold) and
   L3 (Fricke reflection) become buildable; if not met: the manuscript sentence "the level has no
   observable consequence on this potential" is written and L2/L3 stay closed.
4. **M4 — LeanFlow spec closure** L4 (bridge honest or deleted), L6 (performance story retired or
   logged), L7 (declared-but-unused dependencies dropped). Independent of M1–M3; mechanical.
5. **M5 — next Zenodo version** only when M2 changes a manuscript claim. Always a NEW version under
   concept `22683564`; regenerate and hash-check the bundle zip first.

## December 2026 — the owner's memos of 2026-12-02 (veille report; E0 protocol)

Two memos framed by the owner, written with Claude, **Tier C as a whole**: "Évolution du programme SocrateAI après la veille de
décembre 2026" (addressed to the Agora-LeanMaster, QuantumFluids, DualScale-LeanProposal and LeanFlow agents) and "Préparation
expérimentale E0 — Dualité d'Aubry–André sur pendules couplés". They are not in the repository; this section records what they
decide and what they ask, routed to the repository that will carry each item. They extend an earlier memo, "Chandrasekaran ×
SocrateAI" (its WP1–WP7, D2, D3), **which is not found in any repository on this machine**. Every reference they give comes from a web
search and is **unpinned**: pin it (in LeanMaster `papers/foundations/`) before any deliverable cites it.

### Rules restated by the memos (consistent with the standing rules below)

- Tiers A (kernel + nanoda replay), As (kernel, no replay), L, C, X (floating-point computation). This repository's B (exact or
  numeric with a negative control) sits between As and X; its X means exploratory. No agent promotes a claim between tiers.
- Statements are frozen by the owner; an agent supplies proofs, certificates and controls, never a new statement without validation.
- Axioms: propext, Classical.choice, Quot.sound; no `sorry`, no `axiom`; `native_decide` labelled apart.
- One negative and one positive control per module; a section "what this module does not prove" in every README.
- Pre-registration under a git tag before any numerical experiment.
- Quarantine kept: α′ = ℓ_P c/H₀; holographic dark energy with L = c/H; fluid ↔ K3 identification; M₂₄ as a selector; the 27720 lock;
  any "first formalization" claim.

### Decision on the K3 selector (owner, December 2026)

- **Adopted: the attractor selector.** Minimise the discriminant of the charge form under positivity; it selects the smallest black
  hole, X₃ = Inose(E_ω × E_ω), D = −3, τ = ω, T = A₂. Reason given: "duality relabels, the sector is the cause".
- **Control arm:** X₄ = Inose(E_i × E_i), D = −4, τ = i, run in parallel (Arm V / Arm P / Arm 0 template of the K3 review; the
  template file is not found in the repositories on disk — to locate).
- **Fallback:** the symmetric selector (Fricke fixed point on the K3 period modulus), ambiguous from N = 7 (W₇ has two fixed points);
  activated only if the attractor selector fails its paired control, with the failure criterion pre-registered in `SELECTOR.md`.
- **How it sits with the K3 ledger** (Agora-K3-DarkMatter `CLAUDE.md`, re-read 2026-12-04; brief
  `briefs/STREAM2_DEC2026_ATTRACTOR_SELECTOR_RECONCILIATION_2026_12_04.md`, K3 PR #105):
  - **Within cooper_s7 it is already adopted.** AM-8's SEL-D (minimal |disc T| within a family) picks the same surface, D = −3,
    T = A₂, the X₃ of LeanMaster's `smallest_black_hole`. The agreement is forced, so it is not corroboration.
  - **Across families: decided 2026-12-04, option B** (D44′; the owner's words: "va pour B considerant notre nouvelle capacite de
    tester plus avec notre boucle"). Amendment AM-10 to C6 and ledger item 15: minimal |disc T| across the Tier-A register selects
    X₃ (cooper_s7, D = −3). X₄ (cooper_s10, D = −4) is its paired control arm. It is a selector rule, not a score. Checked by
    `check_C6_selector_crossfamily.py` (10 controls).
  - **Still open:** the fallback's failure criterion and the Arm template. `SELECTOR.md` stays a draft until the owner gives them.
  - Here, as before: no K3-selection claim. The output reads "selected by the attractor criterion".

*(Dated note, 2026-12-11, added on the owner's authorisation; nothing above is edited.)* **The Fricke fallback is activated.**
- The owner read condition 2 of their level 1 as the hard gates C1/C2/C3b/T3 (D49′). X₄ passes them all, as X₃ does, so level 1
  fails and the fallback is activated (frozen `SELECTOR.md` of K3-DarkMatter, tag `selector-freeze-2026-12-09`).
- Fallback points:
  - cooper_s7, fixed points of W₇: z = 1/27 (D₀ = −28) and z = −1 (D₀ = −7), both, no tiebreak (D51′);
  - cooper_s10, fixed point of W₁₀: z = 1/16 (D₀ = −40).
- X₃ and X₄ are still the picks computed by C6, but "Adopted: the attractor selector" above no longer describes the programme's
  selection.
- Nothing is runnable on these points: the Arm V / Arm P / Arm 0 template is still not posable, for want of an observable at a CM
  point.
- No physical reading.
- Sources (K3-DarkMatter): `briefs/T0_DECISIONS_2026_12_11_STREAM2.md`, `briefs/STREAM2_SEL_L1_FALLBACK_ACTIVATION_2026_12_11.md`,
  `data/certificates/SEL_L1_CONDITION2_HARD_GATES.json`.

### Working rule "what condenses?" (Tier C, decided with the owner)

A self-dual point of ℓ ↦ aL/ℓ forces a transition at √(aL) only if the two sides condense two different dual objects (order and
disorder, position and momentum, Cooper pairs and vortices). If both sides are the same theory relabelled (the compact boson), the
self-dual point is not special. Lean statement proposed for freezing (Tier A aimed; needs Mathlib, so it lives in LeanMaster or the
LeanProposal, not in `vacua_filter/lean`): `forced_transition_at_geometric_mean` — φ monotone and φ(aL/ℓ) = ¬φ(ℓ) off √(aL) force
φ = false below and true above. A paper check by the session (not a proof): if ℓ < √(aL) and φ(ℓ) = true, then aL/ℓ > √(aL) has
φ = false, contradicting monotonicity; the other side is symmetric. Its negative control (φ(aL/ℓ) = φ(ℓ)) admits a constant φ, so it
does fail to force a transition.

### Milestones added (each has a checkable exit; owner-gated steps marked)

6. **M6 — P0 in Lean** (LeanMaster). WP1: the arithmetic chain of Chandrasekaran's logarithmic coefficient (257/302 gives 106/45, as
   stated by the memo), with a negative control; WP4: uniqueness of the state by density, reducing open question §7.2 to one named
   hypothesis; D2: the dual-scale kernel — (a) a unique transition at √(aL), (b) an invariant observable that is a function of
   |log(ℓ/s)|, (c) S_XX = S_X̃X̃ at the self-dual point — including `forced_transition_at_geometric_mean` once frozen;
   `docs/PHYSLIB_OVERLAP.md`: each of our modules against Physlib (duplicate / complementary / absent), no code. Exit: the five gates
   per Lean item, the overlap table committed. *Blocked in part: WP1, WP4 and D2 need the Chandrasekaran memo.*
7. **M7 — selector frozen, then D3** (Agora-K3-DarkMatter; D3 needs no selector and may start first). `SELECTOR.md` with the decision above and the fallback's failure
   criterion, **frozen by the owner**; then the fixed points of W_N and the Gauss–Bonnet arithmetic for Γ₀(7)+7 and Γ₀(10)+. Exit:
   `SELECTOR.md` at a tag; the computations with a negative control.
   *D3 run 2026-12-05 (K3 PR #105, `D3_FRICKE_FALLBACK.json`, 8 controls), a record:*
   - Γ₀(10)+ in Conway–Norton notation is Γ₀(10)\* (3/4 = 3/4); the Fricke-only Γ₀(10)+10 fails.
   - The Fricke fallback is ambiguous at N = 7 (D = −28, −7) and unique on X₀(10)\* (D = −40).
8. **M8 — E0-D, public data before hardware** (this repository, `data/public/AA_OLC/`). Inventory of the Zenodo archive of the
   Aubry–André optical lattice clock (DOI 10.5281/zenodo.23250626, md5 given in the memo) against arXiv 2610.17499; **owner verdict**
   (transition test, second-moment test, or neither) written before any analysis; then pre-registration; digitisation of the momentum
   distributions of New J. Phys. 11 (2009) 033023 in two independent passes. Exit: `INVENTORY.md` and the verdict; stop rules as in the
   memo ("off topic", "inconclusive", no fitting of J afterwards).
9. **M9 — E0 digital twin and pre-registration** (this repository; hardware only after). Diagonalise the dynamical matrix with the
   design values (N = 21, β = 13/21, V₀ ≈ 30 s⁻², J ≈ 2 s⁻²), compute IPR_x and IPR_k per arm (V quasi-periodic, P random of equal
   variance, 0 uniform) on the open chain and on the ring, and set the thresholds from it; tag the registration (λ/J ∈ {1, 1.5, 2, 2.67,
   4}, three phases, three draws, stop rule on Arm 0 at 10 %). Exit: the twin's report and the tag. Building the rig is the owner's call.
10. **M10 — charge-ratio test** (K3 / LeanMaster). (a) reader agent: the exact N = 4 log(charge ratio) term of arXiv 2605.30417 with its
    conventions and duality frame, pages cited; (b) immortal counts m = 1 well beyond order 3, exact; (c) pre-registered fit of
    log d − π√|D| against log(charge ratio). **Blocked until (a) shows our conventions are in the same duality frame** (Sen,
    arXiv 2606.17149, warns they may not be); verdicts "not comparable" / "inconclusive" pre-registered.
11. **M11 — E2/E3 pre-registration** (2 pages, no number claimed before measurement). E2: noise at the superconductor–insulator
    transition, for a microwave radiometry group — Arm V dual pair, Arm P non-dual pair at matched resistance, Arm 0 generic point. E3:
    dual Shapiro steps, the crossover parameter as the control axis, dual and non-dual regimes at equal microwave energy. One group at a
    time (CNRS-Grenoble first). Contact is the owner's.

### Where each item lives

| item | repository | state on this machine |
|---|---|---|
| WP1, WP4, D2 kernel, q-series bridge (chapter 40: 1/Φ₁₀, Göttsche numbers, immortal counts), Physlib overlap | Agora-LeanMaster (`DualScaleDyons` is the closest existing module) | cloned; local `main` behind origin |
| `SELECTOR.md` (draft; scope = AM-10, K3 PR #105), D3, Arm template, charge-ratio test | Agora-K3-DarkMatter (Stream 2, selection and geometry) | cloned |
| "what condenses?" tests, E0 / E0-D / twin, E2/E3 registrations | this repository (dual-scale hypothesis) | here |
| items addressed to QuantumFluids | QuantumFluids | **not cloned here** |

## Standing rules that shape every milestone

- Nothing is adopted or claimed without its acceptance criterion passing in a committed file.
- `proofs/` is not edited; LeanMaster is read-only from here; every Lean citation carries a SHA.
- No zero-parameter claim, no K3-selection claim, no physical-observable claim (Stream 1 F5b).
- Haiku-first workflows, evidence-bound; producer never verifies itself; negative controls everywhere.
- Push, `reset --hard`, `rm`, and any Zenodo action need explicit confirmation.
