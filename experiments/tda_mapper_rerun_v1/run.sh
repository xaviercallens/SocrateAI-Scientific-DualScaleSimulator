#!/usr/bin/env bash
# experiments/tda_mapper_rerun_v1/run.sh
#
# AUTHORITATIVE runner for the pre-registered re-run described in PREREG.md.
# If this file and PREREG.md disagree, this file is what runs, and the
# disagreement is a defect to report (not a licence to edit after the tag).
#
# Run from anywhere inside the repository, at the registration tag, with a
# clean working tree:
#     bash experiments/tda_mapper_rerun_v1/run.sh
#
# Light by design: nice -n 19, cargo -j 2, every numeric library pinned to
# one thread. The Langevin and Mapper stages are single-threaded.
set -euo pipefail

REPO="$(git rev-parse --show-toplevel)"
cd "$REPO"

EXP=experiments/tda_mapper_rerun_v1
RUNS="$EXP/runs"
PY="${PY:-$HOME/venv/bin/python}"
SEEDS=(0 1 2 3 4)
GRID=48
TMAX=25
NICE=(nice -n 19)

export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
       NUMEXPR_NUM_THREADS=1 MPLBACKEND=Agg PYTHONHASHSEED=0
# The Mapper's --seed / MAPPER_SEED is inert (PREREG.md section 4.2); unset it
# so nothing suggests otherwise.
unset MAPPER_SEED

# Budget cap (PREREG.md section 10): no single process may use more than 1 CPU-hour.
ulimit -t 3600

die() { echo "ABORT: $*" >&2; exit "${2:-2}"; }

# ---------------------------------------------------------------- 0. guards
[ -z "$(git status --porcelain --untracked-files=no)" ] \
  || die "tracked files modified; run only on the registered commit"
[ -e "$RUNS" ] && die "$RUNS already exists; refusing to overwrite"
[ -x "$PY" ] || die "python interpreter $PY not found"
mkdir -p "$RUNS"

# ---------------------------------------------------------------- 1. build
"${NICE[@]}" cargo build --release --locked -j 2 \
  --manifest-path rust_simulator/Cargo.toml > "$RUNS/cargo_build_stdout.txt" 2>&1 \
  || die "cargo build failed (see $RUNS/cargo_build_stdout.txt)"
BIN=rust_simulator/target/release/rust_simulator
[ -x "$BIN" ] || die "binary $BIN missing after build"

# ---------------------------------------------------------------- 2. environment record
"$PY" - "$RUNS/env.json" "$BIN" <<'EOF'
import hashlib, json, platform, subprocess, sys
import numpy, pandas, sklearn, networkx, matplotlib
out, binpath = sys.argv[1], sys.argv[2]
def sh(cmd):
    return subprocess.run(cmd, capture_output=True, text=True, check=True).stdout.strip()
def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()
lock = open("rust_simulator/Cargo.lock").read().split("[[package]]")
pins = {}
for blk in lock:
    name = [l for l in blk.splitlines() if l.startswith("name = ")]
    ver = [l for l in blk.splitlines() if l.startswith("version = ")]
    if name and ver:
        n = name[0].split('"')[1]
        if n in ("rand", "rand_core", "rand_chacha", "rand_distr"):
            pins[n] = ver[0].split('"')[1]
env = {
    "git_head": sh(["git", "rev-parse", "HEAD"]),
    "git_describe": sh(["git", "describe", "--tags", "--always", "--dirty"]),
    "rustc": sh(["rustc", "--version"]),
    "cargo": sh(["cargo", "--version"]),
    "rust_rng_crates_from_Cargo_lock": pins,
    "binary_sha256": sha(binpath),
    "python": platform.python_version(),
    "python_executable": sys.executable,
    "numpy": numpy.__version__, "pandas": pandas.__version__,
    "scikit_learn": sklearn.__version__, "networkx": networkx.__version__,
    "matplotlib": matplotlib.__version__,
    "platform": platform.platform(),
    "code_sha256": {p: sha(p) for p in (
        "rust_simulator/src/kummer_langevin.rs", "rust_simulator/src/main.rs",
        "rust_simulator/src/lib.rs", "rust_simulator/Cargo.toml",
        "rust_simulator/Cargo.lock", "scripts/tda_mapper.py")},
}
json.dump(env, open(out, "w"), indent=2)
EOF

# ---------------------------------------------------------------- 3. one run
run_one() {
  local seed="$1" out="$2"
  mkdir -p "$out"

  # 3a. Langevin point cloud (Rust)
  "${NICE[@]}" "$BIN" --mode kummer --grid-size "$GRID" --t-max "$TMAX" --seed "$seed" \
      --output-csv "$out/kummer_langevin_pointcloud.csv" \
      --output-json "$out/kummer_langevin_summary.json" \
      > "$out/rust_stdout.txt" 2>&1 || die "rust run failed for seed $seed"
  ! grep -q "unrecognised flag" "$out/rust_stdout.txt" \
      || die "rust binary ignored a flag for seed $seed"

  # 3b. config guard: main.rs turns an unparsable value into the default
  #     silently (v.parse().ok()), so check what actually ran.
  "$PY" - "$out/kummer_langevin_summary.json" "$seed" <<'EOF'
import json, sys
s = json.load(open(sys.argv[1])); seed = int(sys.argv[2])
want = {"grid_size": 48, "total_steps": 500, "final_time": 25.0,
        "seed": seed, "point_cloud_size": 25344}
bad = {k: (s.get(k), v) for k, v in want.items() if s.get(k) != v}
if bad:
    sys.exit(f"CONFIG GUARD FAILED (got, wanted): {bad}")
EOF

  # 3c. what the Mapper is actually fed (uses the script's own loader)
  "${NICE[@]}" "$PY" - "$out" <<'EOF'
import json, sys
sys.path.insert(0, "scripts")
import pandas as pd
from tda_mapper import load_point_cloud
out = sys.argv[1]
full = pd.read_csv(f"{out}/kummer_langevin_pointcloud.csv")
max_points = 6000
nv = int((full["vorticity"].abs() > 0).sum())
nr = len(full) - nv
if len(full) <= max_points:
    branch = "no_subsample"
elif max_points - nv > 0 and nr > max_points - nv:
    branch = "all_vortex_points_plus_regular_sample"
elif nv > max_points:
    branch = "vortex_points_only_sample"
else:
    branch = "no_subsample_fallthrough"
loaded = load_point_cloud(f"{out}/kummer_langevin_pointcloud.csv", max_points=max_points)
stats = {
    "n_points_full_cloud": int(len(full)),
    "n_vortex_points_full_cloud": nv,
    "n_points_fed_to_mapper": int(len(loaded)),
    "n_vortex_points_fed_to_mapper": int((loaded["vorticity"].abs() > 0).sum()),
    "subsample_branch": branch,
    "subsample_random_state": 42,
}
json.dump(stats, open(f"{out}/mapper_input.json", "w"), indent=2)
EOF

  # 3d. Mapper graph (Python). No --seed: it is inert.
  "${NICE[@]}" "$PY" scripts/tda_mapper.py \
      --input "$out/kummer_langevin_pointcloud.csv" \
      --output-json "$out/tda_mapper_skeleton.json" \
      --output-png "$out/tda_mapper_graph.png" \
      --intervals 10 --overlap 0.35 \
      > "$out/mapper_stdout.txt" 2>&1 || die "mapper failed for seed $seed"
}

hash_gated() {  # the files the determinism gate compares
  ( cd "$1" && sha256sum kummer_langevin_pointcloud.csv kummer_langevin_summary.json \
      mapper_input.json tda_mapper_skeleton.json )
}

# ---------------------------------------------------------------- 4. seed 0 twice, gate
run_one 0 "$RUNS/seed0"
run_one 0 "$RUNS/seed0_repeat"
if ! diff <(hash_gated "$RUNS/seed0") <(hash_gated "$RUNS/seed0_repeat") \
     > "$RUNS/determinism_diff.txt"; then
  echo "DETERMINISM GATE FAILED: see $RUNS/determinism_diff.txt" > "$RUNS/DETERMINISM_FAILED.txt"
  die "determinism gate failed; stopping rule S1 applies (PREREG.md section 8)" 3
fi
echo "PASS: seed0 and seed0_repeat hash-identical on the gated files" > "$RUNS/determinism_gate.txt"

# ---------------------------------------------------------------- 5. remaining seeds
for s in "${SEEDS[@]}"; do
  [ "$s" = 0 ] && continue
  run_one "$s" "$RUNS/seed$s"
done

# ---------------------------------------------------------------- 5b. negative control
# Different seeds must give different point clouds; otherwise --seed is not
# reaching the RNG and the "spread over seeds" would be fake.
n_distinct=$(for s in "${SEEDS[@]}"; do sha256sum < "$RUNS/seed$s/kummer_langevin_pointcloud.csv"; done | sort -u | wc -l)
if [ "$n_distinct" -ne "${#SEEDS[@]}" ]; then
  echo "NEGATIVE CONTROL FAILED: only $n_distinct distinct clouds for ${#SEEDS[@]} seeds" > "$RUNS/NEGATIVE_CONTROL_FAILED.txt"
  die "negative control failed; stopping rule S2 applies (PREREG.md section 8)" 4
fi
echo "PASS: ${#SEEDS[@]} seeds gave ${n_distinct} distinct point clouds" > "$RUNS/negative_control.txt"

# ---------------------------------------------------------------- 6. aggregate (no number typed by hand)
"$PY" - "$RUNS" "${SEEDS[@]}" <<'EOF'
import json, statistics, sys
runs, seeds = sys.argv[1], [int(s) for s in sys.argv[2:]]
rows = []
for s in seeds:
    d = f"{runs}/seed{s}"
    ls = json.load(open(f"{d}/kummer_langevin_summary.json"))
    mp = json.load(open(f"{d}/tda_mapper_skeleton.json"))["summary"]
    mi = json.load(open(f"{d}/mapper_input.json"))
    rows.append({
        "seed": s,
        "mapper_nodes": mp["num_nodes"],
        "mapper_edges": mp["num_edges"],
        "mapper_components": mp["num_connected_components"],
        "mapper_cycle_rank_beta1": mp["betti_1_cycles"],
        "class_AttractorVacuum": mp["classes"]["AttractorVacuum"],
        "class_DomainWall": mp["classes"]["DomainWall"],
        "class_CosmicString": mp["classes"]["CosmicString"],
        "attractor_ids_reached": mp["unique_kummer_vacua_reached"],
        "vortex_plaquettes_final": ls["final_string_count"],
        "wall_cells_final": ls["final_wall_pixel_count"],
        "point_cloud_size": ls["point_cloud_size"],
        "mean_field_norm_final": ls["mean_field_norm"],
        "symmetry_broken_flag": ls["symmetry_broken"],
        "n_points_fed_to_mapper": mi["n_points_fed_to_mapper"],
        "n_vortex_points_fed_to_mapper": mi["n_vortex_points_fed_to_mapper"],
        "subsample_branch": mi["subsample_branch"],
    })
numeric = [k for k, v in rows[0].items()
           if k != "seed" and isinstance(v, (int, float)) and not isinstance(v, bool)]
spread = {}
for k in numeric:
    xs = [r[k] for r in rows]
    spread[k] = {"min": min(xs), "max": max(xs), "median": statistics.median(xs),
                 "mean": statistics.mean(xs), "sd_sample": statistics.stdev(xs)}
json.dump({"primary_seed": 0, "seeds": seeds, "per_seed": rows, "spread_over_seeds": spread,
           "not_reported": ["tadpole_cancellation_certified (hard-coded True)",
                            "PNG title text (hard-coded certification wording)"]},
          open(f"{runs}/../results.json", "w"), indent=2)
EOF

# ---------------------------------------------------------------- 7. manifest
( cd "$RUNS" && find . -type f ! -name MANIFEST.sha256 -print0 | sort -z \
    | xargs -0 sha256sum > MANIFEST.sha256 )
echo "done: $EXP/results.json, $RUNS/MANIFEST.sha256"
