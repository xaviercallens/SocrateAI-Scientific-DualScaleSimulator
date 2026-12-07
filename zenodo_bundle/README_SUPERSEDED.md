# zenodo_bundle/: archive of the 2026-09-21 Zenodo version (superseded)

This directory is the corrected Zenodo bundle **prepared** on 2026-09-21 (commit `269a4fe`) as a new version of concept
record 22683564. Whether it was actually published on Zenodo could not be checked from this machine (Zenodo refuses its
requests); the manuscript says only that it was prepared. It is **kept unchanged** as an archive. Do not edit it in place.

The current manuscript is v3.0 (2026-12-06), at `papers/T-dulaity alone/T_duality_Alone.tex` with its PDF next to it.
It has a new title and supersedes this bundle. In particular:
- its appendix lists the corrections C1–C44;
- the TDA Mapper statistics in `tda_mapper_skeleton.json` and `kummer_langevin_summary.json` here are superseded by
  the pre-registered re-run `experiments/tda_mapper_rerun_v1/` (tag `prereg-tda-mapper-rerun-v1`), which also fixes a
  vortex-winding bug (`c2e82ea`);
- the false or misleading flags in the result JSON files here are listed in `DATA_ERRATA.md` at the repository root.

The v3.0 bundle is built by `scripts/build_release_v3.py` (see `release/v3.0/`). Nothing has been uploaded.

Generated-by: Claude (Opus 5.5), 2026-12-07 | Verified-by: file list and dates checked against git | Reviewed-by: Xavier (en attente)
