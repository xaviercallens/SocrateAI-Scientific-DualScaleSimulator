# Workspace agent directives: string-theory publication (rewritten 2026-12-07)

This repository contains the LeanFlow code and the manuscript `papers/T-dulaity alone/T_duality_Alone.tex`, now at
v3.0 (2026-12-06). Its appendix lists every withdrawn or corrected claim (C1–C44).

Whenever you help with paper editing, journal submission, cover letters, referee replies or presentations, follow
[.agents/rules/publication_framing_rules.md](rules/publication_framing_rules.md). The repository's `CLAUDE.md` rules
(tiers A/As/L/C/X, pre-registration, quarantine list) take precedence over anything in `.agents/`.

## Core directives
1. **Describe the paper as v3.0 does.** It is a tiered account: what is kernel-checked, what holds by construction, what
   is exploratory numerics, and what is design only. It is not a "breakthrough architecture".
2. **The manuscript is the source of truth.** Copy no number from older drafts, outreach files or memory. Every number
   must come from the manuscript or from a committed run that it cites.
3. **Withdrawn claims stay withdrawn.** This covers:
   - speedups and cost figures (C5, C20, C21);
   - in-loop SIMD contract assertions and socket/FFI IPC (C14, C15);
   - rusty-SUNDIALS integration runs;
   - the "closed verification loop" (C33);
   - min(y) = 0.289, which is the value of a clamp;
   - certification of tadpole cancellation, Buscher involutions, the c-theorem or Coleman–De Luccia.
4. **Langevin + Mapper is a toy model.** Its cluster labels are thresholds, not defect identifications.
5. **Superseded files are archives, not sources.** These are older outreach texts with a banner: `zenodo_bundle/`, the
   `submission/*.md` files and the `.agents` files marked STALE.
