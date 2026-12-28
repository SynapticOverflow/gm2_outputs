# gm2_outputs

Archive supporting the manuscript "A prior-robust sensitivity and factorial-necessity analysis of tri-modal viral-ultrasound gene delivery for lysosomal neurodegeneration: uncertainty quantification and cross-disease generalizability" (PLOS Computational Biology submission).

Current release: **v2.0.0**. Cite the archive with the Zenodo concept DOI 10.5281/zenodo.22926574 (all versions), or with the version DOI of v2.0.0 (see the manuscript's Data availability statement).

## What changed in v2.0.0

- The hard-coded first-order GM2 loss terms of the v2 simulator (0.01 per day on brain GM2 and 0.05 per day on liver GM2) are removed. The corrected simulator is `gm2_analysis/gm2_model_v3.py`.
- The **primary model for all results in the manuscript is M3**: `gm2_analysis/gm2_model_v3_m3.py` (v3 with multiplicative noise scale sigma_g = 0.01). SHA-256: `81c2ce15c561e0865cc65e0162f8068178d2bb1a45d93698d7dad81ed4ea6553`.
- New analyses: six noise variants (M1-M3, L1-L3), Sobol rigor checks (40-seed adequacy, sample-seed replicates, Morris screening, dummy parameters), and the rebound-cause test.
- A release test suite (18 tests).
- `gm2_analysis/gm2_model_v2.py` (SHA-256 begins `6693427fa909a0a9`) is kept unchanged for provenance. It is **not** the model behind the manuscript's results.

See CHANGELOG.md for details.

## Layout

- `gm2_analysis/`: simulators (`gm2_model_v2.py`, `gm2_model_v3.py`, `gm2_model_v3_m3.py`), drivers, raw outputs, parameter provenance, figure scripts and inputs.
  - `v3_rerun/`: staging scripts, SLURM jobs, and the v3/M3 reruns of the Sobol, cross-disease and factorial analyses (`RUN_LOG.md`, `RESULTS_V3.md`).
  - `sobol_rigor/`: Sobol rigor checks and the 40-seed adequacy analysis.
  - `rebound_cause/`: the rebound-cause counterfactual test.
  - `tests/`: the release test suite.
  - `dt_refinement_dt0.05/`: dt = 0.05 d refinement.
- `task_outputs/`: model-verification tests, external-benchmark comparison and its matched-control recomputation, bootstrap percentile intervals, the width-sensitivity correlation, and the noise-seed sensitivity check, with their scripts.

## Reproducing the manuscript results

1. **Use the staging script.** The driver scripts committed under `gm2_analysis/drivers/` still contain `from gm2_model_v2 import ...`, because they are the archived v2-era drivers. `stage_rundir_primary.py` copies them into a run directory and repoints the import to M3 (`gm2_model_v3_m3`). Running a driver directly from the repository without staging uses the old v2 model and will **not** reproduce the manuscript.
2. Check the simulator before running: `sha256sum gm2_analysis/gm2_model_v3_m3.py` must give the hash above.
3. Run the jobs in the order given in `RELEASE_READINESS.md` (section 5). The full run takes about 5.6 node-hours on TACC Lonestar6 (Python 3.9.7, NumPy 2.0.2, SciPy 1.13.1, pandas 2.3.3, SALib 1.5.2).
4. Run the test suite: `sbatch gm2_analysis/tests/jobs/job_full_tests.slurm` (about 2 minutes; 18 tests: 13 pytest and 5 in the v3 suite script; it also checks the model hashes).

All production simulations use a Milstein step of dt = 0.2 d. The dt = 0.05 d refinement does not replace any production result.

## Legacy outputs from the v2 model

The files below were computed with `gm2_model_v2.py` and are kept unchanged for provenance. They are no longer the manuscript's results.

- Single noise path (seed 42): `gm2_analysis/sobol_outputs/gm2_full14_*.json`, the two convergence grids, the 30 cross-disease files `sobol_lsd_*.json`, and the matching records in `task_outputs/percentile_cis.json`. `task_outputs/seed_sensitivity/` shows that rankings below rank 1 and index magnitudes depend on that seed.
- The raw model outputs listed in `task_outputs/seed_sensitivity/README.md` are packed in `task_outputs/seed_sensitivity_rawY.zip` (run `unzip task_outputs/seed_sensitivity_rawY.zip` from the repository root).
- The original full-14 Sobol sample (`gm2_analysis/drivers/task1_full14.py`) was drawn with SALib's default seed=None and its X was not saved, so it cannot be reproduced. The reproducible reference sample is the one from `task_outputs/task7_percentile_cis.py` (sample seed 20260816).
- Matched-control external benchmark (v2): `task_outputs/task9b_matched_benchmark.py`; output `task_outputs/external_benchmark_matched.json`.

## Earlier versions

- v1.0.0, v1.0.1 (both tags on commit b16ef9d): the combined repository with `task_outputs/`, an exploratory LIFU subproject (`lifu_simulation/`) and a simulations poster.
- v1.0.2 (tag on commit e6ed379): adds `gm2_analysis/` and the root README; removes the poster and `lifu_simulation/`.
- v1.0.3 and v1.1.0: documentation and figure-script updates (see CHANGELOG.md).
- `lifu_simulation/` was removed because no result in the paper depends on it; it remains in v1.0.0 / v1.0.1 and in git history.

Zenodo holds more than one record titled v1.0.2, so cite the concept DOI rather than a single v1.0.2 record.
