# Data errata: flags in committed result files (2026-12-06)

The owner decided on 2026-12-06: « Annoter sans réécrire ». The JSON files below are archives of past runs and are left
**unchanged**, including their copies in `zenodo_bundle/`. This file lists the flags in them that are false or misleading,
with the reason and the evidence. A paper or document that cites one of these files should point here.

The status column uses three values:
- **FALSE**: contradicted by the repository or by the paper's own correction notice;
- **MISLEADING**: true as a statement about code, but overstated as a physics claim;
- **WITHDRAWN**: the physics claim behind the flag was withdrawn.

Files last changed: `simulation_results.json` on 2026-09-10 (`a9dbb11`); `tda_mapper_skeleton.json` in `3112667`.

## `simulation_results.json`

| key | value in file | status | reason and evidence |
|---|---|---|---|
| `cross_engine_consilience.sundials_integrated` | `true` | FALSE | No rusty-SUNDIALS integration run exists in this repository. `workshopcosmo.py` l. 762 only loads a CSV from an external `RUSTY_SUNDIALS_DIR`, if present. The paper's correction notice (`T_duality_Alone.tex` l. 58) says: "`rusty-SUNDIALS` is loaded only from an absent sibling repository, so no such integration run exists in this repository". |
| `cross_engine_consilience.sundials_attractor_distance` | `4.79e-09` | FALSE (no source run) | Same reason: no rusty-SUNDIALS run exists to produce this distance. |
| `cross_engine_consilience.independent_engines` | lists "rusty-SUNDIALS (Rust BDF)" and "Lean 4 (Kernel Verifier)" | FALSE / MISLEADING | rusty-SUNDIALS: see above. Lean 4 checks statements about entered constants; it does not integrate or check this simulation's trajectories, so it is not an independent "engine" for the same result. |
| `axe6_kummer_tda_langevin.lean_certification_verified` and `theorems_verified_count = 11` | `true`, `11` | MISLEADING | `KummerTDAAnomalyCertification` compiles, and the axiom audit shows standard axioms only (CI run 47569085605). Its statements are bookkeeping on hard-coded values, true by construction; they do not certify the Langevin run. |
| `axe6_kummer_tda_langevin.mapper_nodes`, `mapper_edges`, Betti numbers, string counts | 186 / 528 / … | INCONSISTENT, origin undetermined | Three committed sources disagree: this file, `tda_mapper_skeleton.json` (170 / 480) and the paper (187 / 557). The paper's set comes from commit `a9dbb11` and is reproduced exactly by a replay; this file's set (186 / 528, 101 strings) matches no commit found. All three sets are superseded by the seeded, pre-registered re-run `prereg-tda-mapper-rerun-v1` (PR #23, `experiments/tda_mapper_rerun_v1/results.json`), which also fixes the vortex-winding bug (`c2e82ea`). |
| `axe3_formal_proof.status = PASS`, `zero_sorry`, `theorems_verified_count = 9` (`proofs/TadpoleCancellation.lean`) | `PASS` | WITHDRAWN (physics) | The file compiles with standard axioms only. The orientifold/tadpole content it encodes (O7-planes at the 16 Kummer points) was withdrawn on 2026-09-18 in favour of the Tripathy–Trivedi content (paper, "Orientifold content (corrected)"). A PASS here is arithmetic, not tadpole cancellation. |
| `axe2_symmetron.cassini_bound_satisfied` | `true` | MISLEADING | The run uses dimensionless units. The physical assignment in the paper (μ = 10⁻³ eV, M = 10 M_Pl) gives ρ_c ≈ 10⁶¹ ρ_crit and cannot satisfy ρ_in ≫ ρ_c ≫ ρ_out, so no statement about the Cassini bound follows (paper revision of 2026-12-06). |
| `axe1_quintessence.modulus_positivity_guaranteed` | `true` | MISLEADING | The reported floor min(y) = 0.289 is the value of the clamp constant `FRICKE_Y = 1/√12`, not a minimum reached by a trajectory (commit `269a4fe`, 2026-09-21). The clamp itself was dead code and has been removed (`leanflow/core/projections.py` l. 119–121, finding S1-F3). The flag therefore records no derived guarantee. |

## `tda_mapper_skeleton.json`

| key | value in file | status | reason and evidence |
|---|---|---|---|
| `summary.tadpole_cancellation_certified` | `true` | WITHDRAWN | Same as `axe3_formal_proof` above: the tadpole content was withdrawn on 2026-09-18, and nothing in the Mapper run certifies tadpole cancellation. |
| `summary.num_nodes`, `num_edges`, `betti_1_cycles`, `unique_kummer_vacua_reached` | 170 / 480 / 316 / 2 | INCONSISTENT | According to the pre-registration's provenance check (PR #23, PREREG §2), this is test output from the grid 32 / t_max 10 configuration, committed by accident in `3112667`. It is superseded by the v1 re-run. In addition, "Kummer vacua" is a label of the toy model (tier C), not an identification with the 16 fixed points of T⁴/ℤ₂. |

## Other summary files (`vacuum_decay_cdl_summary.json`, `frontier_loops_summary.json`, `tachyon_condensation_summary.json`, `swampland_geodesic_summary.json`)

| key | status | reason |
|---|---|---|
| `c_theorem_satisfied`, `holographic_c_theorem_delta_c_negative` | WITHDRAWN | The paper's correction notice withdraws the holographic c-theorem claim. The run is a flat-space bounce with no holographic dual computed. |
| file name `vacuum_decay_cdl_*` | MISLEADING | The bounce is a flat-space Coleman bounce with no gravitational backreaction, not Coleman–De Luccia (downgraded 2026-09-18, commit `c14d1b7`). |
| `k_theory_class_conserved`, `k_theory_charge_conserved`, `rr_charge_match` | MISLEADING | The "K-theory class" is a ℤ³ integer bookkeeping model, conserved by construction; it is not a computation of K₀(X). |

**Not reviewed here:** `axe4_moonshine_voa.*` (conformal Ward, Clebsch–Gordan), `axe5_nanograv.*`, `bound_satisfied`,
`eft_cutoff_broken`, `convergence_achieved`. Their absence from this list does not mean they are correct.

---
Generated-by: Claude (Opus 5.5), 2026-12-06 | Verified-by: each line checked against the cited file, commit or paper line; no
third-party review | Reviewed-by: Xavier (en attente)
