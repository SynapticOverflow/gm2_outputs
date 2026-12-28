## v2.0.0

### Changed
- Removed the hard-coded first-order GM2 loss terms (0.01 per day on brain GM2, 0.05 per day on liver GM2) from the simulator. New file `gm2_analysis/gm2_model_v3.py`; both coefficients default to zero (`gm2_loss_brain`, `gm2_loss_liver`).
- Added `gm2_analysis/gm2_model_v3_m3.py`, the primary model for the manuscript (v3 with multiplicative noise scale sigma_g = 0.01, variant M3). SHA-256 `81c2ce15c561e0865cc65e0162f8068178d2bb1a45d93698d7dad81ed4ea6553`.
- Manuscript results (Sobol, cross-disease, factorial and Shapley, response-curve, benchmark) were recomputed with M3.
- `gm2_model_v2.py` is unchanged (SHA-256 begins `6693427fa909a0a9`) and is kept for provenance only.

### Added
- Six noise variants (M1-M3, L1-L3) and the pre-fixed rule that selects M3.
- Sobol rigor checks: 40-seed adequacy analysis, ten sample-seed replicates, Morris screening, dummy parameters, multiple estimators.
- Rebound-cause counterfactual test.
- Release test suite `gm2_analysis/tests/test_release_suite.py` with SLURM job `gm2_analysis/tests/jobs/job_full_tests.slurm` (18 tests passing).
- `RELEASE_READINESS.md`: file inventory, run order and hashes.

### Notes
- The committed drivers under `gm2_analysis/drivers/` still import `gm2_model_v2`. Run them through the staging script `stage_rundir_primary.py`, which repoints the import to M3.
- `lifu_simulation/` is no longer part of the repository (removed on main in v1.1.0 and dropped by this merge).
