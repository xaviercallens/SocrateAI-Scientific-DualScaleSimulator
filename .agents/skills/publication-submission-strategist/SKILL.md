---
name: publication-submission-strategist
description: >-
  Strategizes publication venue selection (JHEP, CPC, JCAP, SciPost, NeurIPS/ICLR),
  drafts tailored cover letters to journal editors, optimizes title/abstract framing
  for crossover theoretical physics and AI-for-Science audiences, and conducts
  pre-submission technical audits. Use this skill when preparing submission packages,
  deciding target journals, or writing cover letters.
---

# Publication submission strategist (rewritten 2026-12-07 for manuscript v3.0)

Follow `.agents/rules/publication_framing_rules.md`. The previous version of this skill suggested venue framings and
cover-letter templates built on withdrawn claims (speedups, cost cuts, in-loop SIMD assertions, rusty-SUNDIALS, a
"certified" closed loop). They are removed. See the manuscript appendix (C1–C44).

## 1. Venues
The manuscript (v3.0) reports tiered evidence and claims no new physical result. When suggesting a venue, state that
fit honestly:
- **Computer Physics Communications.** The closest fit: computational practice (pinned kernel-checked library, CI axiom
  audit, a source and commit for every number, a pre-registered numerical re-run) and the errors that practice caught.
- **JHEP.** Only as a short, scoped contribution on the kernel-checked integer T-duality and lattice statements. Expect
  the question "what is new in physics?". The honest answer is "nothing claimed".
- **SciPost Physics.** Its acceptance criteria ask for a breakthrough or a new pathway. Let the editors judge the scope;
  a companion journal may fit better.
- **JCAP, NeurIPS/ICLR.** Not recommended: the cosmology runs are dimensionless toys, and the AI/formal coupling is
  design only.

The current cover letters are `papers/T-dulaity alone/submission/COVER_LETTER_{JHEP,CPC,SCIPOST}.tex` (rewritten
2026-12-07). Start from them. Do not reuse earlier templates.

## 2. Pre-submission checks
1. **LaTeX.** In `papers/T-dulaity alone`, run `pdflatex` twice. Expect exit code 0, no undefined citations or
   references, no overfull boxes, and no Type 3 fonts (`pdffonts`).
2. **Lean.** Run `lake build` (exit code read directly, not through a pipe). The axiom audit must pass in CI
   (`axiom-rule.yml`). Quote theorem counts only from a run made that day.
3. **Tests.** Run `pytest` on the modified modules and quote the count that run gives, not a number from this file.
4. **Figures.** Manuscript v3.0 uses exactly three figures. Check each against its source, never against numbers in
   this file.
   - `figure_cosmo_simulations.png`: predates the September 2026 corrections; the manuscript says so (Limitations).
   - `figure_frontier_numerics.pdf`: redrawn from committed outputs by `scripts/paper_tduality_frontier_figure.py`, with
     no new computation.
   - `figure_tda_mapper_seed0.pdf`: redrawn by `scripts/paper_tduality_tda_figure.py` from the seed-0 run of the
     pre-registered re-run (`experiments/tda_mapper_rerun_v1/`). The script asserts node, edge, component and class
     counts against the run's summary.
   - Deleted in v3.0 and not to be restored:
     - `figure_serverless_spot_scaling.*` and `figure_invariant_conservation_5min.*`, drawn from hand-written formulas
       (C20); their generator script was removed on 2026-12-07;
     - `figure_tda_mapper.png`, whose Mapper counts are superseded.
5. **Numbers.** Every number in the abstract, the letters and the slides must appear in the manuscript with its source.
   Grep for any number you are about to write.
6. **Archives.** Do not submit or quote `zenodo_bundle/` or the STALE outreach files in `submission/*.md`.
