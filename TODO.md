# TODO — DualScaleSimulator

Kept short on purpose; the reasoning is in `ROADMAP.md` and the decisions note. Tick by commit SHA.

## December 2026 — from the owner's memos of 2026-12-02 (ROADMAP.md, section "December 2026")

Owner actions (nothing below them starts without them):

- [ ] **(owner) Point to the "Chandrasekaran × SocrateAI" memo** — WP1–WP7, D2 and D3 refer to it; it is in none of the repositories
      on this machine.
- [x] **(owner) Selector scope — answered 2026-12-04: option B** (AM-10, D44′; executed in K3 PR #105).
- [ ] **(owner) Freeze `SELECTOR.md`** — still needs the fallback's failure criterion and the Arm template.
- [ ] **(owner) Freeze `forced_transition_at_geometric_mean`** (statement in ROADMAP; paper check done, not a proof) and say which
      repository carries it (LeanMaster or the LeanProposal; it needs Mathlib).
- [ ] **(owner) Merge VF PR #13** (`gh pr merge 13 --repo xaviercallens/SocrateAI-Scientific-DualScaleSimulator --squash`), then the
      session moves VF-J7 (PR #14) onto main.

Now (P0, no owner gate):

- [ ] `docs/PHYSLIB_OVERLAP.md` in LeanMaster: each of our modules against Physlib — duplicate / complementary / absent, file names,
      no code, no conclusion on physics.
- [ ] **M8 step 1** — E0-D inventory: download the Zenodo archive (DOI 10.5281/zenodo.23250626), check its md5, unpack to
      `data/public/AA_OLC/`, write `INVENTORY.md` (files, columns, units, figure of arXiv 2610.17499, whether λ/J and a momentum-side
      observable appear). No analysis. Then the owner's verdict.
- [x] **M9 step 1 — done 2026-12-05, draft PR #16** (findings: the three ring phases coincide; the prediction is exact only at
      symmetric phases; Q needed ≥ ~10³; the owner chooses boundary, IPR_k basis, arm P's distribution, phases). Original entry: E0 digital twin, written and tagged as a design computation before any comparison: IPR_x, IPR_k per arm, open
      chain and ring; thresholds for the registration come from it. Check the three design notes of `FUTURE_DIRECTIONS.md` §1 there.
- [ ] Pin every reference of the memos in LeanMaster `papers/foundations/` before any deliverable cites it.

Blocked:

- [ ] WP1, WP4, D2 kernel (M6) — need the Chandrasekaran memo.
- [ ] Charge-ratio test (M10 b, c) — blocked until the reader agent has shown that our charge conventions are in the same duality frame
      as arXiv 2605.30417 (Sen, arXiv 2606.17149, signals a frame difference).
- [x] D3 computations (M7) — run 2026-12-05 in K3 PR #105 (record; fallback ambiguous at N = 7, unique on X₀(10)\*).

Next:

- [ ] P1: WP2 and WP5 (scalar focusing; entanglement product in finite dimension) — need the Chandrasekaran memo.
- [ ] P1: q-series bridge — rewrite the truncated series of chapter 40 (1/Φ₁₀, Göttsche numbers, immortal counts) on the pinned q-series
      library; start with the Jacobi triple product and ∏(1 − pʳ)⁻²⁴ ↦ 1, 24, 324, 3200 as a theorem with a negative control.
- [ ] P2: WP6 (numerical replication of Chandrasekaran's appendix C.4 under doubling of N); addendum to "When does self-duality cause
      physics?" (cases G1, corner area, and G2, spatial topology with the null state).
- [ ] P3: E2 and E3 two-page pre-registrations (M11); restitution to Chandrasekaran (WP7) and the question on the duality frame to the
      authors of arXiv 2605.30417, once WP1, WP4 and M10 (a) are done.
- [ ] Vacua filter: resolved models (Euler number and flux quantization with the gauge algebras), not started.

## Earlier milestones still open (M1, M2)

- [x] **Run `level-explicit-parameter`** — done 2026-09-28, merged as `52d5907`. Verifier 9/9;
      the anti-rigging review rejected one tautological test, rewritten by hand with a negative
      control. Launch note: a workflow file written mid-session is not found by name — use
      `Workflow({scriptPath: ".claude/workflows/<file>.js"})`.
- [ ] **Write and commit A10** (the L5 registration) — the workflow's first phase does this and
      refuses to run data if the commit is missing. Review the addendum text before the run phase.
- [ ] **Run `l5-level-observable`** — `Workflow({name: "l5-level-observable"})`. Needs ≥ 12 GB free
      (check `free -g`; the 2026-09-27 run was killed by the memory guard while ollama held 15 GB).
      Expected wall time 1–3 h on 3 processes.
- [ ] **Save the L5 report** — subagents cannot write `.md`; the orchestrator writes
      `audit/l5_level_runs/REPORT.md` from the returned `report` field.

## Next (M3, M4)

- [ ] **M3 decision** (user): adopt or not, from the L5 report. Record the answer in
      `specs/LEANFLOW_ARCHITECTURE.md` L1 and in `audit/K3_SELECTION.md` §5.
- [ ] **L4** — `leanflow/bridge/lean_ipc.py`: either point it at a real lake target with an exit-code
      gate (S1-F14 is fixed, but the charges checked still sum to zero by construction), or delete it.
- [ ] **L6** — delete the benchmark table / GPU narrative from the manuscript sources, or commit a
      timing log with hardware, command and timestamp.
- [ ] **L7** — drop `rayon` from `rust_simulator/Cargo.toml`; sweep other declared-unused deps.
- [ ] **`workshopcosmo.main()`** prints "100% CONSILIENCE" unconditionally; make it read the axiom
      audit (5/83 non-standard) and the run results.

## Later

- [ ] `reverse-to-zero-v3` with the staged r3 data (Planck plik-lite, DESI DR1 LSS with randoms,
      SMICA) once the X2 mock gate has power.
- [ ] Bound `c4_pta_product` unconditionally (X3 gave a CURN-conditional interval only).
- [ ] TopoDB: decide whether the 557-run corpus moves to the LeanFlow MCP repo.
- [ ] Next Zenodo version only if a manuscript claim changes (M5).

## Done this cycle (for the record)

- [x] 2026-09-28 six `loop/*` branches merged and pushed (`7a43244`); release `v0.2.0-audit-2026-09-28`.
- [x] 2026-09-27 L5 force scan: log mode level-dependent over y = 0.30–2.00 (`1fe526f`).
- [x] 2026-09-27 `scripts/session_status.sh`; Stream 2 brief filed (`a6daf7b`).
