# TDA Mapper re-run v1: pre-registration

**Written 2026-12-06, before any run.** Nothing below has been executed. The
registration is the **latest** commit on branch
`prereg/tda-mapper-rerun-2026-12-06` that touches this directory. The first
commit, cb3b27f, was corrected by a follow-up, and the tag goes on the
follow-up. The registration becomes one in
the sense of `CLAUDE.md` ("pré-enregistrement sous tag git") only once the
owner tags it; the proposed tag name is `prereg-tda-mapper-rerun-v1`. A
public timestamp exists only once the tag is pushed.

Owner decision (2026-12-06): re-run the Kummer Langevin + TDA Mapper pipeline
with seeds and cite that run in `papers/T-dulaity alone/T_duality_Alone.tex`.

`run.sh` in this directory is the **authoritative** runner. Section 6 repeats
its commands for the reader. If the two disagree, `run.sh` is what runs, and
the disagreement is reported as a defect. Neither file may be edited after
the tag.

Tier: **X** throughout (exploratory numerics of a toy 2D field model). See
section 11.

---

## 0. Before tagging: decisions the owner must make

These are listed first because each one changes what the tag freezes.

| # | Decision | Default if the owner says nothing |
|---|---|---|
| O1 | **Vortex-count defect D1** (section 7). `kummer_langevin.rs:316` computes the fourth corner angle as `phi2.atan2(phi2)`. It should be `phi2.atan2(phi1)`. So the published "58 vortex cores (∮∇θ = ±2π)" is not a winding number, and neither is any re-run value. The defect also reaches the Mapper, because vortex points are always kept in the subsample (`tda_mapper.py:64-75`) and the CosmicString rule uses vorticity (`tda_mapper.py:167`). The fix is a one-character change, but it changes behaviour, so it would need its own commit and test **before** the tag. That makes this v1 a different experiment. | Run the code as it is. Report the number under the name "vortex plaquettes (code diagnostic, defect D1)". The paper must not call it a winding count. |
| O2 | `"tadpole_cancellation_certified": True` (`tda_mapper.py:237`) and the figure title "Lean 4 Tadpole Anomaly: 0 (Certified)" (`tda_mapper.py:309`) are hard-coded constants. F6 (#19) withdrew the tadpole badge. Should they be removed before the tag? Removing them is a behaviour change to the outputs only, with no effect on any number. | Leave the code alone. Neither item is reported (section 7). Do not put the figure in the paper as generated. |
| O3 | Paper-vs-code mismatches D2 and D3 (section 7): the gradient stencil and the sign of the Kummer cosine term. | Run the code as it is. The paper text must describe what the code does, not the reverse. |
| O4 | Whether to run the optional provenance replay P (section 9). | Not run. |

### 0 bis. Owner decisions recorded 2026-12-06 (before the tag)

- **O1: fix it.** Commit `c2e82ea` changes `kummer_langevin.rs:316` to `atan2(phi2, phi1)` and adds four tests:
  - a planted vortex gives +1;
  - a planted antivortex gives −1;
  - a uniform field gives 0;
  - a regression case: corner angles −120°, −90°, 30°, 135°, winding +1. This case **fails on the old code** (it reads 0) and passes after the fix. The three smooth cases pass on the old code too, so they do not detect the bug.

  `cargo test --release`: 25 passed. Only the defect diagnostic changes; the field dynamics and every random stream are unchanged. The reported "vortex plaquettes" are now plaquettes with non-zero winding ∮∇θ/2π. Through vorticity, the Mapper subsample and the CosmicString class change too. So v1 is a new experiment, and its numbers are not comparable with set P.
- **O2: default kept** (not asked). The code stays as it is, and the hard-coded field and the figure title are not reported.
- **O3: run the code as it is; correct the paper.** The paper will describe ε(2 − cos − cos) and will no longer write "16 degenerate minima = 16 Kummer fixed points".
- **O4: run the replay P** (section 9) after the tag, as a separate provenance check. Its result (byte-identical or not) is recorded in `runs/provenance_replay.txt` and in the paper's correction history. It does not change what is cited.

---

## 1. Purpose and what is cited

The paper currently gives three sets of numbers that do not agree with each
other or with the repository (section 2). This run replaces all of them with
one seeded, reproducible run.

- **Cited value:** the seed 0 run.
- **Spread:** min and max (plus median, mean and sample sd in `results.json`) over seeds 0, 1, 2, 3, 4.
- **No pass/fail on the values.** This is a descriptive measurement and tests no hypothesis. Whatever the run produces is cited. That includes DomainWall = 0, 0 attractor ids, and values far from the old 187/557/376. No value is required to match the old numbers.
- **The old numbers will not be reproduced, and this is expected.** At HEAD, `--seed 42` does not reproduce the paper's trajectory. The paper's run used a hard-coded initial seed of 42 and a hard-coded dynamics seed of 1337 (`a9dbb11:rust_simulator/src/kummer_langevin.rs:77,330`). Since c214e73 the dynamics seed has been `seed ^ 0x9E3779B97F4A7C15` (`kummer_langevin.rs:339-342`). No `--seed` value at HEAD gives the 1337 stream.

## 2. Provenance of the three existing number sets (from `git log`, nothing run)

| Set | Where | Values | Produced by |
|---|---|---|---|
| **P** (paper) | `T_duality_Alone.tex` l.51, 407, 952, 989–997, 1003, 1057, 1066, 1137, 1161 | 187 nodes, 557 edges, 6 components, β₁ = 376; classes 10/1/176; 58 vortex, 29 wall cells; 25 344 configurations | Matches the files committed in **a9dbb11** (2026-09-10). `tda_mapper_skeleton.json` there has summary 187/557/6/376, classes 10/1/176, 6 attractor ids. `kummer_langevin_summary.json` and `rust_simulator/kummer_langevin_summary.json` there both give grid 48, 500 steps, t = 25, 58 strings, 29 walls, 25 344 points, with no `seed` field. The point cloud sha256 is `9da1934a…1b09`, identical to `rust_simulator/kummer_langevin_pointcloud.csv` at HEAD. At a9dbb11 the binary ignored every CLI flag (S1-F11), so it always ran `SimConfig::default()`: grid 48, t_max 25, init seed 42 and dynamics seed 1337, both hard-coded. **That run was therefore seeded, and it was deterministic in code.** Whether re-executing a9dbb11 reproduces these files byte for byte has **not** been checked (optional step P). |
| **S** | `simulation_results.json` → `axe6_kummer_tda_langevin` (committed in a9dbb11) | 186 nodes / 528 edges / β₁ 348 (implied C = 348 − 528 + 186 = 6); final_string_count 101 | **Undetermined.** Checked at every commit, on every branch and stash, that touches `kummer_langevin_summary.json`, `rust_simulator/kummer_langevin_summary.json`, `simulation_results.json` or `tda_mapper_skeleton.json`: a9dbb11, 82cdd0d, c214e73, 3112667 and stash 3bd79c7. None of them has a point cloud, summary or skeleton with these values. The committed string counts are 58, 43 (82cdd0d: 48/25 with the new seed 42 and 19 wall cells; the skeleton was not regenerated in that commit), 105 and 199, never 101. The config and code version are unknown. |
| **H** | `tda_mapper_skeleton.json` at HEAD | 170 / 480 / 6 / β₁ 316; classes 2/0/168; 2 attractor ids | Committed in **3112667** (2026-09-21), together with a root `kummer_langevin_summary.json` of grid 32, t_max 10, seed 42 (199 strings, 89 wall cells, 11 264 points). This is the test configuration `run_full_tda_langevin_pipeline(grid_size=32, t_max=10.0)` (`tests/test_workshopcosmo.py:283`), so test output was committed by accident. It does **not** match the sha256 values in `TELEMETRY_PROVENANCE.json`, which describe the c214e73 set at grid 32, t_max 15, seed 42: 197/570/6/379, classes 6/5/186, 5 ids, 105 strings, 49 walls. `TELEMETRY_PROVENANCE.json` (root and `zenodo_bundle/`) is therefore stale against the files on disk. |

**The paper's sentence "the Mapper pipeline is not seeded, and re-running it
yields different counts" (l.51, 989, 1003, 1161) is not supported by the code.**
For a fixed CSV, `scripts/tda_mapper.py` has no unseeded randomness
(section 4.2). The variation recorded in `audit/PAPER_FACTS.md:105-107` comes
from the test suite overwriting the shared point-cloud file with different
configurations (S1-F12), not from the Mapper. The determinism gate in
section 8 tests this directly.

## 3. Code and commit

Base: `origin/main` at **8f449b4** (2026-12-06). The registration adds files under
`experiments/tda_mapper_rerun_v1/`, plus one diagnostic fix in `kummer_langevin.rs`
(commit `c2e82ea`, owner decision O1). No dynamics code is changed.

| Stage | Path | Last change | sha256 at registration |
|---|---|---|---|
| Langevin SDE | `rust_simulator/src/kummer_langevin.rs` | c2e82ea (O1 fix; before it: c214e73, `c9130613…91d9`) | `defdf444e77cf780e3ac137e6fea9a670e9309296365fa1224c58b5b9cce780a` |
| CLI | `rust_simulator/src/main.rs` (`--mode kummer`) | c214e73 | `ca06b959ca935e6c217712f21357b4dffbd56e91bb677ea3eeaf5aff6bac38c3` |
| | `rust_simulator/src/lib.rs` | | `eee74d386a3d3831298f2e58908707dbd0a544d329c29aa77fdf595067ddf7bc` |
| | `rust_simulator/Cargo.toml` | | `2485aa783c7af258864365caa13a2e68c1f9ce85c92662880f9a7cbc371e932f` |
| RNG pins | `rust_simulator/Cargo.lock`: rand 0.8.8, rand_chacha 0.3.1, rand_core 0.6.4, rand_distr 0.4.3 | | `5173eab7244906add03be470b0ac6e9d6d4b6b90c5ba3c0bfe9bcc1d07090b03` |
| Mapper | `scripts/tda_mapper.py` | 899ce16 (comments only since dc34442) | `ae015c9603616fbf73cabe993d68bea881712094a5b661627ea378b9c8ab7315` |

`workshopcosmo.run_full_tda_langevin_pipeline` is **not** used. Its defaults
are grid 32 and t_max 15, which is not what the paper describes. It also runs
the Lean audit step, which has nothing to do with the numbers here.
`scripts/frontier_loops_simulation.py` and `scripts/run_end_to_end_usecases.py`
play no part in producing the point cloud or the Mapper graph.

Environment expected (recorded at run time into `runs/env.json`):
- rustc and cargo 1.96.1, built with `--release --locked` (StdRng/ChaCha12 output is pinned only by `Cargo.lock`);
- `~/venv/bin/python` 3.10.12 with numpy 2.2.6, pandas 2.3.3, scikit-learn 1.7.2, networkx 3.4.2 and matplotlib 3.10.9.

A different version is not a reason to stop, but it is recorded and reported.

## 4. Seed handling: what exists, what was changed

**No seeding change was needed, and none was made.** (The O1 fix, `c2e82ea`, touches only the winding diagnostic.)

### 4.1 Langevin (Rust)

- Initial field: `StdRng::seed_from_u64(config.seed)` (`kummer_langevin.rs:86`), with φ₁ and φ₂ drawn from N(0, 0.05²) per cell and π = 0.
- Dynamics noise: `StdRng::seed_from_u64(config.seed ^ 0x9E3779B97F4A7C15)` (`kummer_langevin.rs:339-342`).
- `config.seed` is set by `--seed N` (`main.rs:28,50`). The default is 42.
- Nothing else is random. The stage is single-threaded (rayon is a dependency but is not used in this module).
- Existing tests: `test_same_seed_identical_summary` (positive control) and `test_different_seed_differs` (negative control), both at `kummer_langevin.rs:451+`.
- **Silent-fallback risk:** `main.rs:26-28` parses with `v.parse().ok()`, so an unparsable value silently becomes the default, and an unknown flag only prints a warning. `run.sh` therefore checks each `kummer_langevin_summary.json` for `grid_size=48`, `total_steps=500`, `final_time=25.0`, `seed=N` and `point_cloud_size=25344`, and also greps for "unrecognised flag". It aborts on any mismatch.

### 4.2 Mapper (Python)

- The only random step is the subsample in `load_point_cloud`: `regular_df.sample(n=…, random_state=42)` or `vortex_df.sample(n=…, random_state=42)` (`tda_mapper.py:72,75`). This seed is hard-coded and does not depend on `--seed`.
- DBSCAN is deterministic for a given point order. The point order is fixed by `concat` followed by `sort_values("t")`, which is deterministic for fixed pandas and numpy versions.
- `--seed` / `MAPPER_SEED` only calls `np.random.seed` (`tda_mapper.py:94`). Nothing reads the global numpy RNG, so **the flag is inert**. `run.sh` unsets `MAPPER_SEED` and does not pass `--seed`.
- The figure uses `spring_layout(seed=42)` (`tda_mapper.py:278`). It affects the PNG only.
- **Consequence:** the Mapper subsample is the same draw for every seed. The spread over seeds 0–4 therefore measures Langevin noise only, not Mapper subsampling noise. Making `--seed` drive the subsample would be a behaviour change and is out of scope for v1.

## 5. Parameters (every value)

**Rule:** where the paper states a value, use it. Where the paper is silent,
use the code default and say so.

### 5.1 Langevin (`SimConfig::default()`, `kummer_langevin.rs:36-56`, plus CLI)

| Parameter | Value | Source |
|---|---|---|
| grid_size | 48 (periodic 48×48) | paper l.952 ("48 × 48 grid"); passed explicitly with `--grid-size 48` |
| t_max | 25.0 | The paper never states t_max. 25.0 is the `SimConfig::default()` value, and it is passed explicitly with `--t-max 25`. Set P's own run at a9dbb11 used `SimConfig::default()` (48/25) because flags were ignored, and `TELEMETRY_PROVENANCE.json` calls 48/25 "the Rust defaults". The paper's 25 344 = 48² × 11 does **not** pin t_max: any t_max with a step count divisible by 10 gives 11 snapshots. |
| dt | 0.05 → 500 steps | code default (not settable by CLI) |
| κ (gradient coupling) | 1.0 | code default |
| γ (friction) | 0.8 | code default |
| λ (quartic) | 1.0 | code default |
| v₀ | 1.5 | code default |
| T_c | 1.0 | paper l.51, 952; code default |
| T_init | 2.5 | code default |
| cooling | T(t) = T_init / (1 + 0.35 t), so T(25) = 0.25641 | code default (α_cooling = 0.35) |
| vev² | v₀²(1 − T/T_c) for T < T_c, else 0 | code |
| ε_kummer | 0.25 | code default |
| lattice_a | 1.5, so k = 4π/a = 8.3776 | code default |
| use_supergravity | false (EFT proxy potential) | code default |
| initial noise | N(0, 0.05²) per field per cell | code |
| noise | η ~ N(0, 2γT(t)/dt) per field per cell per step | code (`kummer_langevin.rs:233`) |
| integrator | π ← π + dt(κ∇²φ − ∂V − γπ + η); then φ ← φ + dt·π (semi-implicit Euler, 5-point Laplacian) | code |
| snapshots | every `total_steps/10` = 50 steps, plus the last: t = 0, 2.5, …, 25, which is 11 snapshots × 2304 cells = 25 344 rows | code |
| seeds | 0, 1, 2, 3, 4 (primary 0), plus a repeat of 0 | this prereg |

Potential as coded (`kummer_langevin.rs:126-147`): V = (λ/4)(|φ|² − vev²)² + ε(2 − cos kφ₁ − cos kφ₂).

### 5.2 Mapper (`scripts/tda_mapper.py` defaults)

| Parameter | Value | Source |
|---|---|---|
| max_points | 6000. All points with vorticity ≠ 0 are kept and the rest are drawn with `random_state=42`. If there are more than 6000 vortex points, the input is 6000 vortex points only. | code default (paper silent) |
| lens 1 | energy_density = ½·grad_sq + V, taken from the CSV | paper l.981 (f₁); code |
| lens 2 | ‖φ‖ = √(φ₁² + φ₂²) | paper (f₂); code |
| lens normalisation | each lens is mapped to [0, 1] between its 1st and 99th percentile **over the subsample**, then clipped | code (paper silent) |
| cover | 10 × 10 boxes. Interval i is [0.1·i, min(0.1·i + 0.135, 1)], closed. | intervals = 10: code default (paper silent); overlap = 0.35: paper l.985 and code |
| boxes skipped | any box with fewer than 5 points | code |
| clustering features | φ₁ and φ₂, each standardised over the subsample. grad_sq is **not** used, although the code comment says it is (D6). | code |
| clusterer | DBSCAN, eps = 0.30, min_samples = 5, Euclidean, algorithm 'auto'. Label −1 (noise) is dropped. | code defaults (paper says only "DBSCAN") |
| node | one per (box, DBSCAN cluster) | code |
| edge | between two nodes that share at least one subsampled point (weight = number shared) | code |

## 6. Exact commands (all in `run.sh`)

From the repository root at the tag, with a clean tree:

```bash
bash experiments/tda_mapper_rerun_v1/run.sh
```

which does, in order:

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
       MPLBACKEND=Agg PYTHONHASHSEED=0; unset MAPPER_SEED
nice -n 19 cargo build --release --locked -j 2 --manifest-path rust_simulator/Cargo.toml
# for N in 0 (into runs/seed0), 0 again (into runs/seed0_repeat), then 1 2 3 4:
nice -n 19 rust_simulator/target/release/rust_simulator --mode kummer \
    --grid-size 48 --t-max 25 --seed N \
    --output-csv  experiments/tda_mapper_rerun_v1/runs/seedN/kummer_langevin_pointcloud.csv \
    --output-json experiments/tda_mapper_rerun_v1/runs/seedN/kummer_langevin_summary.json
#   -> config guard (section 4.1), then mapper_input.json via the script's own load_point_cloud
nice -n 19 ~/venv/bin/python scripts/tda_mapper.py \
    --input       experiments/tda_mapper_rerun_v1/runs/seedN/kummer_langevin_pointcloud.csv \
    --output-json experiments/tda_mapper_rerun_v1/runs/seedN/tda_mapper_skeleton.json \
    --output-png  experiments/tda_mapper_rerun_v1/runs/seedN/tda_mapper_graph.png \
    --intervals 10 --overlap 0.35
# determinism gate after seed0_repeat; negative control after seed 4;
# aggregate -> experiments/tda_mapper_rerun_v1/results.json; runs/MANIFEST.sha256
```

All outputs go under `experiments/tda_mapper_rerun_v1/runs/`. Nothing at the
repository root or in `rust_simulator/` is written, apart from the
git-ignored `rust_simulator/target/`.

## 7. What is reported, and how each number is computed

Every number comes from `results.json`, which `run.sh` generates from the
per-seed JSON files. No number is typed by hand. For each number below the
paper gets the seed 0 value and the range [min, max] over seeds 0–4.

| Reported quantity | Paper locations | Definition, exactly as the code computes it |
|---|---|---|
| Mapper nodes V | l.51, 407, 989, 991, 993, 1003, 1137, 1161 | `graph.number_of_nodes()`: the number of non-noise DBSCAN clusters, summed over the 100 cover boxes that hold at least 5 points |
| Mapper edges E | l.51, 989, 991, 1003, 1161 | `graph.number_of_edges()`: distinct node pairs that share at least one subsampled point |
| Components C | l.989, 991, 1003 | `nx.number_connected_components(graph)` |
| Cycle rank β₁ | l.51, 407, 991, 997, 1003, 1057, 1066, 1137, 1161 | `max(0, E − V + C)` (`tda_mapper.py:218`). This is the cycle rank of the Mapper graph. It is **not** a persistent-homology Betti number, and it is not a count of cosmic strings. |
| AttractorVacuum / DomainWall / CosmicString node counts | l.995–997, 1066 ("10 attractor-vacuum clusters") | For each node, with means over its points: **CosmicString** if mean\|vorticity\| > 0.08, or if Σ\|vorticity\| ≥ 4 and mean‖φ‖ < 0.35. Otherwise **DomainWall** if mean energy > the 60th percentile of energy **over the subsample**, or if mean‖φ‖ ≥ 0.35 and mean energy > the subsample median. Otherwise **AttractorVacuum** (`tda_mapper.py:167-174`). These are threshold labels on clusters. They are not defect identifications. |
| Attractor ids reached | (paper uses none directly; skeleton field `unique_kummer_vacua_reached`) | The number of distinct modal `attractor_id` values among the AttractorVacuum nodes. `attractor_id` is the index of the nearest of the 16 points ((i − 1.5)·0.75, (j − 1.5)·0.75) (`kummer_langevin.rs:205-222`). Under the coded potential these points are maxima of the cosine term, not minima (D3). |
| Vortex plaquettes ("vortex cores" in the paper) | l.952 | `final_string_count`: the number of plaquettes (i, j) → (i+1, j) → (i+1, j+1) → (i, j+1) of the final field (t = 25) whose summed wrapped angle differences, divided by 2π and rounded, are non-zero. **Defect D1:** the fourth corner angle is `atan2(φ₂, φ₂)` and not `atan2(φ₂, φ₁)`, so this is not the winding number ∮∇θ/2π. |
| Wall cells ("domain-wall interface cells") | l.952 | `final_wall_pixel_count`: the number of cells of the final field with grad_sq > 0.65, where grad_sq = ¼[(Δₓφ₁)² + (Δ_yφ₁)² + (Δₓφ₂)² + (Δ_yφ₂)²] uses **forward** differences (D2) |
| Configurations | l.952 (25 344) | `point_cloud_size` = 48² × 11. This is a configuration check (the guard requires it), not a measurement. |
| Mapper input | (new; should be stated next to the Mapper numbers) | from `mapper_input.json`: points fed to the Mapper, how many of them are vortex points, and which subsample branch ran |

**Not reported:** `tadpole_cancellation_certified` (hard-coded `True`) and the
PNG title (hard-coded certification text); see O2. `symmetry_broken` and
`mean_field_norm` are recorded in `results.json` but are not proposed for the
paper.

**Paper-vs-code discrepancies** (owner decisions O1 and O3; only D1 is fixed in code):
- **D1:** the vortex diagnostic bug described above. **Fixed in `c2e82ea`** (O1); the run uses the fixed code.
- **D2:** the paper says (l.984) that the gradient uses 4th-order centred differences. The code uses 0.5 × forward difference (`kummer_langevin.rs:302-305`).
- **D3:** the paper's potential has +ε[cos(4πφ₁/a) + cos(4πφ₂/a)], with minima at kφ = π, i.e. at the 16 `attractor_id` centres. The code has ε(2 − cos − cos), with minima at kφ = 0 mod 2π, so the centres are maxima. The `attractor_id` labels and the paper's "16 degenerate minima corresponding to the 16 Kummer fixed points" therefore do not describe the coded potential.
- **D4:** the "unseeded" sentence (section 2).
- **D5:** the hard-coded certification field and title (O2).
- **D6:** the clustering-feature comment (section 5.2).

## 8. Determinism check, controls and stopping rule

- **Positive control (determinism gate):** seed 0 is run twice, into `runs/seed0` and `runs/seed0_repeat`. The sha256 values of `kummer_langevin_pointcloud.csv`, `kummer_langevin_summary.json`, `mapper_input.json` and `tda_mapper_skeleton.json` must be identical. The PNG hash is recorded but is not part of the gate, because the font and rasteriser stack is outside the experiment.
- **Negative control:** the five seeds must give five distinct point-cloud hashes.
- **S1:** if the determinism gate fails, stop at once. Report no numbers. Diagnose and write a new prereg version (v2). Do not retry until it passes.
- **S2:** if the negative control fails, stop. Report no numbers. The seed is not reaching the RNG.
- **S3:** a crash, a config-guard failure, or the budget cap being hit is **not** a result. Fix the environment only (no code or parameter change), delete `runs/` and re-run **the whole script**. Do not replace a seed. Record every attempt and its reason in the results commit message.
- **S4:** exactly seeds 0–4 plus the seed 0 repeat. No extra seeds, configurations or Mapper settings after any output has been seen. Any other configuration (for example the 32/15 workshopcosmo default, or t_max = 10) needs a new prereg.

## 9. Outputs to commit (after the run, on this branch, in one commit)

- `results.json`: all reported numbers, per seed and as spread.
- `runs/env.json`: toolchain, crate pins, binary sha256, code sha256, git HEAD and describe.
- `runs/MANIFEST.sha256`: sha256 of **every** file in `runs/`, including the point clouds and PNGs that are not committed.
- `runs/determinism_gate.txt`, `runs/negative_control.txt`, `runs/cargo_build_stdout.txt`.
- per seed (`seed0`–`seed4`, `seed0_repeat`): `kummer_langevin_summary.json`, `tda_mapper_skeleton.json`, `mapper_input.json`, `rust_stdout.txt`, `mapper_stdout.txt`.
- for seed 0 only: `kummer_langevin_pointcloud.csv` (about 2 MB) and `tda_mapper_graph.png` (about 1.7 MB). The other clouds and PNGs are git-ignored (`.gitignore` here), are pinned by the manifest, and can be regenerated.

**Optional provenance replay P (owner decision O4; not part of v1 and does
not change what is cited).** In a separate worktree at a9dbb11, run
`nice -n 19 cargo build --release --locked -j 2` and then
`rust_simulator --mode kummer` in a scratch directory. At that commit flags
are ignored, so it writes `kummer_langevin_pointcloud.csv` and
`kummer_langevin_summary.json` to the working directory. Then run
a9dbb11's `scripts/tda_mapper.py --input <that csv>`. Compare against the
committed point cloud sha256 `9da1934a14e94a52aa26039d2a0904f4365350d68e1c99cba6362c55bdde1b09`,
summary `5fe914e8…3f83` and skeleton `1ce31cb0…8dee` (the a9dbb11 blobs). A
match would show that set P was reproducible all along, and that only the
"unseeded" sentence was wrong. The cost is under 5 CPU-minutes.

## 10. CPU budget

These are estimates from reading the code. Nothing was run, and the old
telemetry records no timings.

- Langevin: 48² cells × 500 steps ≈ 1.15 M cell updates, each with 4 trig calls and 2 normal draws, plus 11 defect scans. That is **≲ 1 s** in a release build. Writing the 25 344-row CSV is negligible.
- Mapper: reading 25k rows, 100 DBSCAN calls on boxes of ≤ 6000 two-dimensional points, and a graph of about 200 nodes take a few seconds. The 300-dpi spring-layout PNG takes about 5–20 s.
- One-time `cargo build --release` (rand, serde, serde_json, rayon) at `-j 2`: about 1–3 CPU-minutes.
- **Total for 6 runs plus the build: about 5 CPU-minutes. Hard cap: 1 CPU-hour.** All processes use `nice -n 19` and at most 2 cores (cargo `-j 2`; the simulation stages are single-threaded and BLAS/OpenMP are pinned to 1 thread). Another session shares this machine. If the cap is hit, apply S3.

## 11. What this does not show

- **Tier X.** All numbers describe one toy simulation: a 2-component real scalar field on a 48×48 periodic lattice, with an ad hoc Mexican-hat-plus-cosine potential and a hand-chosen cooling schedule. Its Mapper graph depends on hand-set cover, DBSCAN and classification thresholds.
- The 16 `attractor_id` centres are not identified with the 16 fixed points of T⁴/ℤ₂, and nothing here derives from K3, K3 × T² or a Kummer surface. `scripts/tda_mapper.py:36-38` notes that no observable in the script derives from K3 × T².
- "CosmicString", "DomainWall" and "AttractorVacuum" are threshold labels on DBSCAN clusters. They are not cosmic strings, domain walls or vacua, and they are not D-branes. Since `c2e82ea`, the "vortex plaquettes" number counts plaquettes with non-zero winding. It counts lattice defects of this toy field, not cosmic strings.
- β₁ here is the cycle rank of a graph. It is not persistent homology and it is not a topological invariant of the field.
- Five seeds give a spread, not a distribution or an error bar with coverage. The spread excludes Mapper subsampling noise (section 4.2) and every parameter choice.
- This run tests nothing, so it cannot confirm or falsify any physical claim in the paper. It only replaces irreproducible numbers with reproducible ones.
- Nothing here bears on the Lean layer. In particular it gives no support to "tadpole anomaly 0 (certified)", which F6 withdrew.
