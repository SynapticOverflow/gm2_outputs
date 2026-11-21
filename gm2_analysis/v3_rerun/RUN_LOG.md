# GM2 loss-term fix (v3) — running log

Branch `fix-gm2-loss-terms` (from `seed-sensitivity` @ 57f7837). Large outputs:
`/scratch/11502/kartheek_nekkanti/gm2_v3_outputs/` (not in git).
Allocation IRI23021, Lonestar6.

## 2026-11-12

- `gm2_model_v2.py` sha256 checked: `6693427fa909a0a9…` ✔ (checked again in every job, before and after).

### Step 1 — verify the finding (`v3_rerun/step1_verify_loss_terms.py`, login node, 80 runs, 19 s)

Tay-Sachs, dt 0.2, 365 d, seeds 0–19. Mean brain GM2 (nmol/g):

| model | arm | d0 | d30 | d100 | d200 | d365 |
|---|---|---|---|---|---|---|
| v2 as coded | untreated | 890.0 | 732.3 | 380.1 | 339.0 | 247.2 |
| v2 as coded | tri-modal | 890.0 | 729.4 | 3.0 | 5.8 | 24.7 |
| loss terms removed | untreated | 890.0 | 978.0 | 902.0 | 1420.6 | 1707.7 |
| loss terms removed | tri-modal | 890.0 | 974.8 | 3.0 | 6.0 | 29.6 |

Confirmed: the untreated arm declines as coded and accumulates with the terms removed.
The d30→d100 dip with terms removed is 20-seed noise (multiplicative σ_g = 0.06);
at 200 seeds the mean rises at every 30-day checkpoint (Step 2 test b).

grep for the terms across the repo (`0.01 * G_B`, `0.05 * G_L`, …):
- `gm2_analysis/gm2_model_v2.py:265-266` (archived model)
- `gm2_analysis/drivers/gm2_solver.py:170-171` (recovered raw-units original; used only by task3's PRIMARY raw-units sweep)
- `gm2_analysis/acoustic_robustness_check/gm2_model_v2_acoustic_fus.py:290-291`
- comments only: `task_outputs/task9_external_benchmark.py:186` and `task_outputs/task9b_matched_benchmark.py:9`
  (both had already noticed the "flat -0.01*G_B decay term")
- no hits in `lsd_disease_params.py`, `archive/trajectory_driver.py`, `lifu_simulation/`, other drivers.

### Step 2 — `gm2_model_v3.py`

Copy of v2; only change: `params['gm2_loss_brain']`/`['gm2_loss_liver']` (default 0.0) replace the
hard-coded 0.01/0.05. sha256 `d4e571684faf0568…`. `acoustic_robustness_check/gm2_model_v3_acoustic_fus.py`
generated from v3 with exactly the v2→acoustic edit.

Quick tests (login, `--quick`, 52 s): 5/5 pass.
- a: 40 trajectory cases (tay-sachs + sandhoff, 4 arms, 5 seeds), run_single, LSD path, acoustic k2: all bit-identical to v2 with loss=0.01/0.05.
- b (200 seeds): untreated mean G_B d365 = 1864.9; no decrease in the mean at any 30-day checkpoint; σ=0 path 890 → 1685.5, strictly increasing. Only 66.5% of individual paths end above 890 (wide multiplicative noise).
- c (20 reps): all in bounds. v3 untreated: inflammation now activates (final mean 6.79, max 48.7; v2 0.004), damage D 249 (v2 10.9), G_B above inf_threshold 82% of steps (v2 17%, the initial decline only). Bayley motor 54.2 (v2 81.4 — v2 untreated *improved*).
- d: verification test_a (zero SRT) and test_b (monotone SRT dose) pass on v3.

### Run layout

Archived drivers ran from one flat directory on $WORK. `v3_rerun/stage_rundir.py` rebuilds that layout in
`$SCRATCH/gm2_v3_outputs/rundir_{v2,v3}`: drivers copied verbatim, for v3 only the model import/filename
substitutions (listed + diffs in each rundir's `STAGING_MANIFEST.json`). Drivers that only existed on $WORK
(dt0.05 factorial/contrasts, diag dt convergence, task3b) copied verbatim to `v3_rerun/drivers_from_work/`.

- job0 (3578692, development): timing test, Step 3 v2 baseline reproduction, full v3 tests.
- jobs 1-3 submitted (3578694/5/6) afterok:3578692, each gated on: Step 3 bit-for-bit reproduction, timing < 0.55 s/run effective serial, all v3 tests passed. Worst-case node-hours at walltime limits: 1+2+3+2 = 8.

### job0 (3578692, c302-005, 2026-11-13 03:34–03:40 UTC, ~6 min)
- Timing test: 1000 v3 runs in 3.25 s on 128 workers = 0.416 s/run effective serial (pool start-up dominates at this size);
  single process 0.222 s/run. Earlier 7,680-row task10 batches measured 0.275 s/run. Estimate stands; within gate (<0.55).
- **Step 3: v2 pipeline reproduces the archive bit-for-bit** (all 4 days, raw per-seed burdens max |Δ| = 0; shapley_with_ci.json
  and paired_contrasts.json identical). Untreated d365 = 250.763; Shapley shares 5.125 / 94.881 / −0.0055 %.
- Full v3 tests (1000 reps for c): 5/5 pass. b: mean d365 1864.9, median 1241.2 (right-skewed), 66.5% of paths > 890.
  c: v3 untreated inflammation final mean 6.69, max 165.0 (v2: 0.024 / 13.3); damage 264.6 (v2 14.2); G_B > inf_threshold
  77.8% of steps (v2 16.7%). Tri-modal: v3 I max 17.0 (v2 5.7), damage 16.6 (v2 6.9). No state outside bounds, all finite.

---

## Prompt #3: primary noise model, paper inputs (started 2026-11-19)

- Pre-check: the Krabbe/cleanup/Sobol-rigor prompt had NOT run (no commits after 57f7837, no rigor outputs,
  Krabbe still in drivers). User said "go ahead" anyway, so sobol_rigor_summary.csv (item 18) cannot be produced.
- Claude Code session itself is not inside tmux; long-running processes are run in tmux session `gm2p3` or via sbatch.
- v2 sha256 at start: 6693427fa909a0a95093cf6797890c6c4004912fd2a54b7c9e9966e77fa8a4a6 (OK).
- Variant naming: the six variants run (job 3580555) are M1, M2, M3, L1, L2, L3; M1 IS the v3 default
  (sigma_g 0.06; reproduces v3 to 1.9e-4 nmol/g). The prompt's list (M1, M2, L1, L2, L3, v3 default) omitted M3.

### Step 1 — primary noise model by rule (job 3596114, development, c306-006, 34 s)
`primary_model/step1_untreated_paths.py` re-simulated untreated G_B paths for all six variants with the sweep's
own module (seeds 0-199; day-365 values identical to the sweep factorial, max |Δ| = 0) plus seeds 0-999 as an extra.
`primary_model/step1_variants_table.py` (closeness order fixed in its docstring before reading results) ->
results/paper_inputs/variants_table.csv, $SCRATCH/gm2_v3_outputs/primary_select/selection.json.

| variant | d365 >890 (200) | all t>0 >890 (200) | d365 >890 (1000) | all t (1000) |
|---|---|---|---|---|
| M1 (v3 default) | 0.665 | 0.015 | 0.627 | 0.015 |
| M2 | 0.895 | 0.035 | 0.908 | 0.035 |
| **M3** | **1.000** | 0.135 | 1.000 | 0.137 |
| L1/L2/L3 | 1.000 | 1.000 | 1.000 | 1.000 |

**Rule selects M3** (sigma_g 0.06 -> 0.01, nothing else changed). Rejected closer variants: M1 0.665, M2 0.895.
Note (not part of the rule): M3 paths are not monotone; 86.5% dip to <=890 at some time, all early (median last
crossing day 7.1, max day 128.6, lowest value 781.5; fraction >890 at d30/60/90 = 0.91/0.96/0.98).

### Step 1c — primary model M3 and full-suite rerun
- `gm2_analysis/gm2_model_v3_m3.py` (sha256 81c2ce15c561e086…) and `acoustic_robustness_check/gm2_model_v3_m3_acoustic_fus.py`
  (5b46c9cd0f77ecad…) generated by `primary_model/make_primary_model.py`: v3 with `'sigma_g': 0.06,` -> `0.01,` only
  (verified: make_base_params differs from v3 in sigma_g only). First attempt put an inline comment that swallowed
  sigma_i/sigma_cl on the same line; caught by diff before any run, fixed, regenerated.
- `primary_model/stage_rundir_primary.py` -> $SCRATCH/gm2_m3_outputs/rundir_m3 (stage_rundir.py v3 + module rename
  in 19 drivers; PRIMARY_STAGING_MANIFEST.json). No configuration value changed.
- `primary_model/extras_paper.py` (new): per-day untreated/tri-modal/AAV-alone summaries, structural-zero test,
  nine-disease mean±SD trajectories (50 seeds), convergence grid with all 14 params (fixed sample seed 20260816;
  task2/2c archived runs were unseeded), 15-seed robustness + half-split. Login smoke test of structzero on v3: OK.
- Submitted 2026-11-19: job 3596127 (M3 suite + extras, normal, 1 node, 3 h limit) and 3596128 (v3-default
  extras, 1 h limit). Expected ~1.5-2 node-hours total (v3 suite took 1.2).
- Krabbe: cross-disease reruns for M3 use the nine diseases only; exports drop Krabbe for both models.

### Prompt #3 — results (2026-11-19)
- Jobs 3596127 (M3 suite, 01:16:54, COMPLETED) and 3596128 (v3 extras, 00:11:41, COMPLETED). Total ~1.5 node-hours.
- M3 verification tests 5/5 PASS. M3 factorial vs sweep M3: max |diff| day-365 brain over 1600 runs = 9.1e-5 nmol/g (the sweep used its own noise-wrapper simulate; float-order level difference).
- seed-7 check: run A vs run-C column 7 max |dY| = 0.0 (both models, all priors).
- export_paper_inputs.py: fixed SALib version lookup (importlib.metadata); exported results/paper_inputs (M3) and results/paper_inputs_v3default (M1), 37 entries each, all <1 MB, no Krabbe rows. File 18 (sobol_rigor_summary) NOT PRODUCED.
- Headlines, M3 (M1): untreated d365 1707.9 (1864.9); Shapley d365 shares SRT 2.29% (2.18), AAV 97.71% (97.82), FUS 0.00097% (0.00107); all FUS contrasts "equivalent" at delta = 1% untreated; Sobol run-C as_documented top: gm2_synth ST 0.407 (0.405), vmax_brain 0.240 (0.240); AAV matched-control reduction 99.6% (99.4%) vs Eichler 9-53% CSF.
- v2 sha 6693427fa909a0a9... unchanged at end.

### 2026-11-19 — follow-up (user: commit v3 + v3_rerun; dominance recount; Bayley diagnosis; Sobol rigor)
- Committed gm2_model_v3.py, the v3 acoustic copy and v3_rerun/ (code, jobs, RUN_LOG, small summaries; all < 1 MB) as 9f564a3. Not pushed.
- crossdisease_dominant_summary.csv now counts the paper's enzyme-kinetics class {gm2_synth, k_T4_decay, vmax_brain, km_brain, k_T4_payload}. M3: as_documented 8/9, equal_width 9/9, tier1_promotion 8/9; only exception is Pompe (t4_dose_total). M1 is the same. Narrow-set counts were kept. Tay-Sachs, Sandhoff and GM1 dominants are not separated from the second parameter (ST_dom - conf <= ST_second).
- Bayley motor (report only, primary_model/bayley_motor_untreated.py, 200 seeds, untreated):
  - M3: target = 100*(1-G_B/2500)*(1-0.8 I)*(1+0.4(res_hexa+E)) is below the 46 clip from day ~5 in 100% of paths (inflammation I grows 0.3 -> 6.1, so its factor hits the 0.01 clip). The mean declines 65 -> 50.6 (min at day 269) -> 51.8 at day 365; it plateaus about 6 above 46 because of multiplicative sigma_cl = 0.03 noise plus the [46, 154] clamp.
  - M1: the mean declines 65 -> 53.7 (day 94) and then rises to 57.2, because the sigma_g = 0.06 GBM drives ~25% of paths to low G_B/I, where the target lifts off the floor.
  - In neither model does the mean return to baseline. The task9 "recovers above baseline / -0.01*G_B decay term" sentence is hard-coded v2 prose and is stale.
- Step 3 (Sobol-rigor Parts B/C) is BLOCKED: the earlier prompt's text is not in this session or on disk.

---

## 2026-11-20 — Sobol rigor, Parts B and C (M3 default; Krabbe already removed)
- Code: `gm2_analysis/sobol_rigor/`. Raw outputs: `$SCRATCH/gm2_m3_outputs/sobol_rigor/` (analysis CSVs in `analysis3/`;
  `analysis/` and `analysis2/` are partial outputs of two failed analysis attempts, left in place, not used).
- Estimate given before submitting: ~2.4 node-h compute (4-5 worst case at walltime limits). Actual: 2.42 node-h total
  (C1 3598900 1:17:23; Part B + C3/4/7/8/9 3598904 0:59:44; smoke 3598897 (failed on a T3 dt-ladder bug) + 3598902;
  analysis 3599130 / 3599155 failed (S1 estimator on unstandardized Y; np.isclose call), 3599219 OK).
- v2 sha 6693427f... and M3 sha 81c2ce15... checked at the start and end of every job.
- C1 replicate sample seeds 1001-1010 chosen before any run. Run C's ST reproduced from saved Y (atol 1e-12) at the start of analysis.
- B2 T4 (2% criterion, fixed before running) FAILS for tri-modal (-2.41% brain): the dt 0.2 drift step, not the Milstein term
  (Euler dt 0.2 -2.46%, Milstein dt 0.0125 +0.008%). Criterion left unchanged.
- task9_external_benchmark.py: prose now generated from the numbers; $GM2_MODEL selects the model; refuses to overwrite output.
- Headlines in results/paper_inputs/SOBOL_RIGOR.md and sobol_rigor_summary.csv. Key: top-2 (gm2_synth, vmax_brain) and the top-5
  set are robust; ranks 3-5 are not (k_T4_decay ST 0.116 at 10 seeds -> 0.158 at 40, outside run C's CI); run C's gm2_synth ST
  is above all 10 sample-seed replicates.
- New tarball results_paper_inputs_rigor.tar.gz (the earlier results_paper_inputs.tar.gz is untouched; neither is in git).

---

## 2026-11-21 — Prompt #4 (Sobol rigor C1-C9 + Part D), M3
- C1-C9 had already run on 2026-11-20 (commit 8a074c1, 2.42 node-h) under exactly the prompt's design. Not rerun.
  This session fills the gaps: C2 rank 6 / P(rank 1..6), C6 S2 artifact for the structural-zero pairs, D1, D2.
- Code: gm2_analysis/sobol_rigor/part4_gapfill.py (+ part4_export.py); job script jobs/jobD_part4.slurm; outputs
  $SCRATCH/gm2_m3_outputs/sobol_rigor/part4/ (new dir). Smoke tests (S2 only, login node, <5 s) in sobol_rigor_smoke/part4_s2{,b};
  the first smoke compared against unstandardized Y (SALib 1.5 standardizes Y), fixed before submitting.
- Estimate before submitting: < 0.5 node-h (development queue). Job 3602205 submitted from tmux session gm2p4.
- Job 3602205 COMPLETED in 0:01:09 (0.02 node-h); v2/v3/M3 hashes OK at start and end.
- D2 in-job consistency check was wrong (it compared grid index 182 = day 364 with day 365). Re-checked on the login node
  (10 runs): 730-day run at day 365 == run_single exactly for seeds 0-4 -> d2_day365_consistency_check_v2.csv. The first file is kept, not used.
- New finding: t4_dose_total ST 0.071 (10 noise seeds) -> 0.029 [0.023, 0.036] (40 seeds), as_documented; rank 6 stable (P>=0.997).
- C6 S2 for structural-zero pairs = S1_mirror(j) - S1_SALib(j) exactly (1e-16): estimator artifact, true value 0.
- Renamed rigor_c3/c5/c7/c8/c9 CSVs to the prompt-#4 names; old item-level summary -> sobol_rigor_items.csv; new
  sobol_rigor_summary.csv is per parameter x prior. Tarball results_paper_inputs_rigor2.tar.gz (earlier tarballs untouched).

### 2026-11-21 — D2 follow-up: rebound-cause counterfactual (PRE-SPECIFIED before any run)
- Design: Tay-Sachs tri-modal, nominal M3 params, seeds 0-49 matched across arms, dt 0.2, 730 days.
  Arms: BASE (nominal); NOWANE (k_T4_decay = 0 and k_ctl_clear_expr = 0, so E_expr cannot decline except via its noise);
  NODECAY (k_T4_decay = 0 only); NOCTL (k_ctl_clear_expr = 0 only). Parameter overrides only; model file untouched.
- Rebound per seed = G_B(730) - min_{t in [60, 730]} G_B(t). Primary endpoint: mean rebound in NOWANE / mean rebound in BASE.
- Decision rule (fixed now): ratio <= 0.10 -> "waning expression causes the rebound (in the model)";
  0.10-0.50 -> "main but not sole cause"; > 0.50 -> "waning is not the main cause". Paired 95% bootstrap CI on the ratio (B=2000, seed 20261121).
- Secondary (descriptive only): NODECAY and NOCTL ratios split the two waning routes.
- Decision from user (same day): 10-seed Sobol tables stay primary; 40-seed results reported as a caveat. Renames approved.
- Job 3602469 COMPLETED 0:00:08 (0.002 node-h); hashes OK; BASE == D2 export (assert passed).
  Result: NOWANE/BASE rebound ratio 0.015 [0.011, 0.020] -> pre-specified verdict "waning expression causes the rebound (in the model)".
  NODECAY 0.18 [0.10, 0.28]; NOCTL 0.33 [0.26, 0.40]. Residual E_expr drift in NOWANE (5.5 -> 3.4) not isolated.
- SOBOL_RIGOR.md claims reworded to the decision: 10-seed tables primary, 40-seed values as a caveat.
- Tarball results_paper_inputs_rigor3.tar.gz (rigor2 left as built).
