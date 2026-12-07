# T-duality on K3 × T²: manuscript v3.0 and artefacts

**Version 3.0 (2026-12-06)** of *Tiered Formal and Numerical Methods for T-Duality on K3 × T²: Kernel-Checked Lattice Facts,
By-Construction Lean Models, and Exploratory Simulations* (Xavier Callens). It replaces all earlier versions of this Zenodo
record. Start with `CORRECTION_NOTICE.md`.

| file | content |
|---|---|
| `T_duality_Alone.pdf`, `T_duality_Alone.tex`, `figures/` | the manuscript, 24 pages, with its source and three figures |
| `CORRECTION_NOTICE.md` | what changed since the first version, and what stands |
| `DATA_ERRATA.md` | false or misleading flags in older result files, which are kept unchanged |
| `tda_mapper_rerun_v1.tar.gz` | the pre-registered Langevin + TDA Mapper re-run: `PREREG.md`, `run.sh`, outputs for five seeds, determinism and provenance checks |
| `source_snapshot_<commit>.tar.gz` | the whole repository at the published commit (`git archive`) |
| `metadata.json` | the metadata of this record |
| `LICENSE` | Apache License 2.0 (repository licence, decided 2026-12-07) |
| `MANIFEST_SHA256.txt` | SHA-256 of every file above |

**Reproduce the Mapper re-run.** Unpack the source snapshot, then run `experiments/tda_mapper_rerun_v1/run.sh`. The
pre-registration (git tag `prereg-tda-mapper-rerun-v1` in the repository) fixes the configuration before the run.

**Evidence tiers.** Kernel-checked results come from the LeanMaster library, release v2.2.0
(github.com/xaviercallens/SocrateAI-Scientific-Agora-LeanMaster). The local Lean files of this repository hold by
construction, and the numerics are exploratory. The manuscript states the tier of every claim.
