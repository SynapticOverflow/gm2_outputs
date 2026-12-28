# Sobol rigor checks (Parts B and C), model M3

> **Decision 2026-11-21 (user):** the 10-noise-seed run-C tables (all three priors, design fixed in advance) stay the primary Sobol result. The 40-seed values are reported as a stated caveat. Only ranks 1-2 are firm; ranks 3-6 are unresolved. The lists below follow this decision.
>
> **Update 2026-11-21 (prompt #4).** C1-C9 were not rerun: the 2026-11-20 runs already used the requested design (D=14, three priors, M3, N=256, noise seeds 0-9, 10 sample seeds, N=2048/4096 single path, 2 dummies, Morris r=50, untreated/AAV arms). This update adds rank 6 and P(rank 1..6) to C2, answers the S2 question in C6, adds the 40-noise-seed ST for every parameter, and adds Part D (D1, D2). New job: 3602205 (1 node, 0:01:09 = **0.02 node-h**), plus 10 login-node runs for the D2 check. Running total: 2.44 node-h (plus 0.002 for the D2 counterfactual, job 3602469). Some CSVs were renamed (see README).

> **Update 2026-11-24 (prompt #5).** Full 40-noise-seed tables for all three priors are now exported in the 10-seed schema (`sobol_gm2_40seed_*.csv`, no new runs) with a per-parameter comparison (`sobol_40seed_vs_10seed.csv`). They are an adequacy check; the 10-seed tables stay primary. Pre-specified stability (same rank at 10 and 40 seeds and bootstrap P(rank) >= 0.95): ranks 1, 2 and 6 are stable in every prior; rank 3 (k_T4_decay at 40 seeds, P 0.98-0.99, but rank 4 at 10 seeds) and ranks 4-5 (km_brain vs k_T4_payload, P 0.52-0.83) are not. The rebound-cause test (`rebound_cause_test.csv`) is summarised in `gm2_analysis/v3_rerun/RUN_LOG.md`.

Date: 2026-11-20. Default model M3 = `gm2_model_v3_m3.py` (v3 with sigma_g 0.01, sha256 81c2ce15c561e086...).
`gm2_model_v2.py` was not modified (sha256 6693427f... checked at the start and end of every job).
Code: `gm2_analysis/sobol_rigor/`. Raw outputs (X, Y, per-seed Y): `$SCRATCH/gm2_m3_outputs/sobol_rigor/` (not in git).
Slurm jobs (Lonestar6, 1 node each): 3598900 C1 (1:17:23), 3598904 Part B + C3/C4/C7/C8/C9 (0:59:44),
smoke tests 3598897/3598902, analysis 3599130/3599155 (failed on two analysis-script bugs, fixed), 3599219.
**Total 2.42 node-hours** (estimate given before submission: ~2.4 compute, worst case 4-5).

Main Sobol design, which everything below is compared to ("run C"): 14 parameters, three priors (as_documented,
equal_width, tier1_promotion), Saltelli N=256 with calc_second_order=True (7,680 rows), sample seed 20260816,
Y = Tay-Sachs day-365 brain GM2 under the tri-modal protocol averaged over noise seeds 0-9, SALib 1.5.2
(S1 Saltelli 2010, ST Jansen), 95% percentile bootstrap CIs (B=1000, seed 8162026). Node-hours below are
wall-clock on one 128-core node, taken from each step's own timing.

---

## Part B

### B1. Liver GM2 noise (`rigor_b1_liver_noise.csv`, 800 runs, <0.01 node-h)
Liver's diffusion term is `sigma_g * G_L`, with the same `sigma_g` as brain, so M3 already applies brain's noise
treatment to liver. No code change was needed. Untreated day-365 liver GM2 went from 744.5 +- 783.7 nmol/g
(CV 1.05) under M1 (sigma_g 0.06) to 695.0 +- 85.9 (CV 0.12) under M3, and every M3 path is above the initial
156 at days 30-365. Tri-modal liver is essentially unchanged (day 365: 8.94 vs 9.02).
*Supports* using M3 for liver as well; it removes the liver runaway noted under v3/M1.

### B2. Milstein correction (`rigor_b2_milstein.csv`, test `sobol_rigor/test_milstein_m3.py`, 820 runs, 0.01 node-h)
For M3's diagonal, linear-in-state noise the correct Milstein term is 0.5*s^2*x*(dW^2-dt). The code's term
matches it to 5.8e-16 relative error (T2). A re-implemented stepper reproduces `simulate_milstein` bit-for-bit
(T1), and on scalar GBM the code's scheme has strong order 1.00 (Euler 0.51-0.54; T3). The full-model test
(T4, criterion fixed in advance) **fails for the tri-modal arm**: Milstein at dt 0.2 is 2.41% (brain) and
2.11% (liver) below Euler at dt 0.0125 on the same Brownian paths, against a 2% threshold. That gap comes from
the dt 0.2 drift step, not the correction: Euler at dt 0.2 is off by 2.46%, while Milstein at dt 0.0125 is
within 0.008%. Untreated agrees to 2e-5.
*Supports* the correction. It *slightly weakens* absolute tri-modal endpoints: about 0.7 nmol/g low at dt 0.2,
which is about 0.04% of the untreated-minus-treated difference.

### B3. Stale benchmark prose (`rigor_b3_task9_prose.csv`, 40 runs, <0.01 node-h)
`task_outputs/task9_external_benchmark.py` now builds every verdict sentence from its computed numbers
(`assess_untreated`, `assess_aav`, `assess_srt`). Its model is chosen with `$GM2_MODEL`, and it refuses to
overwrite its output. Under M3 the generated verdicts are:
- **untreated vs Bley:** PARTIAL. The motor score falls to 48.7 at day 207, never returns to baseline 65, and rises 5.3 points by day 730.
- **AAV vs Eichler:** the model over-predicts (99.5% reduction vs the trial's 9.1-52.5%).
- **SRT vs Sandhoff mouse:** disagrees in direction (97.4-98.7% of untreated vs the mouse's 120-150%).

None of the old v2 phrases remain ("recovers above baseline", "-0.01*G_B" root cause, "high-variance SRT arm").
*Removes* false claims.

### B4. Skipped, as instructed (scale source done earlier).

### B5. Saturation table (`rigor_b5_saturation_verify.csv`, no runs)
`saturation_sweep_redesigned.csv` has the requested columns (k, mean, SD, pct change vs k=0.06, CI), 44 unique
k values, and the k=0.06 row is 0 with CI [0, 0]. Every column equals an independent recompute from the raw
sweep JSON (max abs diff 9e-13). *Supports*: the file is correct as exported.

### B6. Five structural-zero parameters at +-50% (`rigor_b6_structzero_pm50.csv`, 960 runs, <0.01 node-h)
inf_threshold, k_inf, k_res, rho_g and rho_i were set to x0.5 and x1.5, singly and all five together, in
4 arms with 10 seeds each. Brain GM2 is **bit-identical** along the whole path in all 48 setting x arm
combinations, and liver GM2 is too.

These parameters do change inflammation, damage, Bayley motor, Bayley cognitive and QOL; rho_g and rho_i change
only damage and Bayley cognitive. Seizures and respiratory are unchanged. Examples:
- untreated day-365 damage moves by up to +-140 (nominal 235);
- tri-modal day-365 Bayley cognitive moves from -20.8 to +8.4 (nominal 114);
- Bayley motor paths differ by up to 38 points.

*Supports* "exactly zero for the GM2 endpoint". It *contradicts* any wording that calls these parameters
uninfluential for the model as a whole.

---

## Part C (D=14, three priors, M3; seed-averaged over noise seeds 0-9 unless stated)

### C1. Sample-seed replicates (`rigor_c1_sample_seed_replicates.csv`, 2.30 M runs, 1.28 node-h)
Run C was repeated with 10 independent Saltelli sample seeds (1001-1010). Across replicates, the SD of ST is
0.2-0.45 times run C's bootstrap SE. All 10 replicates fall inside run C's 95% CI for every non-zero parameter,
except fus_entry_gain_scale (7/10; ST about 1.5e-6). So for design (sample) variation the bootstrap CIs are
honest, in fact conservative.

However, run C's gm2_synth ST (0.407 / 0.435 / 0.408) is **higher than all 10 replicates** in every prior. The
replicate mean is 0.383 / 0.410 / 0.383 (SD 0.016-0.017).
*Supports* the CIs. *Softens* the gm2_synth magnitude.

### C2. Rank stability (`rigor_c2_rank_stability.csv`, no runs)
Rank probabilities were computed from three sources: the run C bootstrap (1000 draws), the 10 replicate point
estimates, and the 10 x 1000 replicate bootstraps. In every source and prior, P(gm2_synth rank 1) = 1 and
P(vmax_brain rank 2) = 1. The set {gm2_synth, vmax_brain, k_T4_payload, km_brain, k_T4_decay} is the top 5
with P >= 0.999. Ranks 3-5 are not resolved: in run C's bootstrap, each of the three parameters takes rank 3,
4 or 5 with probability 0.17-0.51.
*Supports* the top-2 ranks and the top-5 set. *Drops* any ordering within ranks 3-5.

**Addendum 2026-11-21: rank 6 and the 40-seed design** (`rigor_c2_rank_probabilities_1to6.csv`, no runs).
t4_dose_total is rank 6 with P = 0.997-1.000 in every source and prior. Its magnitude is not stable, though. The
as_documented ST is 0.071 [0.056, 0.089] at 10 noise seeds but **0.029 [0.023, 0.036] at 40**, outside run C's
CI (tier1_promotion: 0.077 -> 0.027; equal_width: 0.018 -> 0.007). With 40 noise seeds, k_T4_decay is rank 3 with
P = 0.984-0.987 in all priors. km_brain vs k_T4_payload (ranks 4/5) is still a coin toss (P 0.47-0.83).
*Supports* rank 6 as a rank. *Weakens* the 0.071 dose magnitude and any ordering within ranks 3-6; report both as a caveat on the primary 10-seed table.

### C3. Larger N, single path (`sobol_rigor_convergence.csv`, 295 k runs, 0.17 node-h)
N=2048 and 4096 were run with second order off, noise path seed 42 and sample seed 20260816. This extends the
N=64-1024 convergence grid exactly. In this single-path design, km_brain (rank 4) and k_T4_payload (rank 5) hold
their ranks at every N from 64 to 4096 in all priors, so ranks 4-5 settle.

Ranks 1-3 do **not** separate. At N=4096 (as_documented): gm2_synth 0.227 [0.215, 0.239], k_T4_decay 0.227,
vmax_brain 0.221. S1 behaves the same way. This single-path ordering differs from the seed-averaged one, so
seed-42 tables are a sensitivity check, not the main result.
*Softens* the single-path tables.

### C4. Dummy parameters (`rigor_c4_dummy.csv`, 261 k runs, 0.15 node-h)
Two dummies that the model never sees were added (D=16). Both come out exactly 0 for ST and S1, with CI [0, 0]:
with common random numbers, Y is a deterministic function of X, so an ignored column adds exactly nothing.
Only the five structural-zero parameters overlap that floor (they are also exactly 0). fus_entry_gain_scale
(ST about 1.5e-6) sits above it but is negligible. Real-parameter ST values are within 0.025 of run C.
*Supports* the findings, but the dummy floor is uninformative under CRN.

### C5. Estimators (`sobol_rigor_estimators.csv`, no runs)
The run C samples were re-analysed with 5 S1 and 4 ST variance-based estimators, plus delta and PAWN. The
largest disagreement is gm2_synth ST: 0.435 with Jansen (SALib) vs 0.346 with Homma-Saltelli (equal_width;
0.085-0.089 in all priors). For S1 the largest is 0.098 (vmax_brain).

The Homma-Saltelli and f0^2-type S1 estimators give +-0.015-0.019 for parameters that are exactly zero, which
is estimator bias. All 11 measures agree on ranks 1 and 2; ranks 3-5 permute. Delta at 2N=512 has a floor of
about 0.05-0.11 (it puts structurally-zero rho_g at rank 5), so it is not usable at this sample size.
*Supports* the top 2. Magnitudes depend on the estimator at N=256.

### C6. Index sanity (`rigor_c6_index_sanity.csv`, no runs)
Run C sum of S1 is 0.946-0.960 (CI about 0.79-1.12) and sum of ST is 1.066-1.074 (CI about 0.92-1.23), so the
model is close to additive. Negative S1 appears only for k_T4_entry and fus_entry_gain_scale (|S1| <= 0.004),
and never with a CI entirely below 0. No ST is negative. Every per-parameter ST - S1 CI includes 0, so no
single parameter shows a significant interaction.
*Supports* the analysis.

**Addendum 2026-11-21: S2 for the structural-zero pairs** (`rigor_c6_s2_structural_zero_artifact.csv`, no runs).
For each zero parameter k, Y(AB_k) equals Y(A) bit for bit (common random numbers). SALib's Saltelli-2002 S2 estimator
then reduces algebraically to S2(j,k) = S1_mirror(j) - S1_SALib(j), with S1_mirror(j) = mean(A(BA_j - B))/Var. This
term does not depend on k, which is why every zero pair with j shows the same value (vmax_brain: 0.047). The identity
was verified to 1e-16 on all 135 (j, k, prior) cells. The true S2 is exactly 0: it is the gap between two estimators of
the same S1(j). Every such CI includes 0 (vmax_brain 0.047 +- 0.125). This is a known property of this estimator,
not an interaction. These pairs should be reported as structurally zero and dropped from any S2 table or figure.
*Drops* S2 for every pair involving inf_threshold, k_inf, k_res, rho_g or rho_i.

### C7. Seed-averaging adequacy (`sobol_rigor_noiseseeds.csv`, 691 k runs, 0.39 node-h)
Noise seeds 10-39 were added on run C's X. The top-5 set is the same in every disjoint subset for K >= 10 seeds
(87.5% of subsets at K=5).

k_T4_decay is noise-seed sensitive: its ST has SD 0.030 across 10-seed subsets (range 0.116-0.188) and SD 0.006
at 20 seeds. Its 40-seed ST is 0.158, which is **outside run C's 95% CI [0.095, 0.139]**. With 40 seeds,
k_T4_decay is rank 3 in every prior. as_documented at 40 seeds: gm2_synth 0.387, vmax_brain 0.249,
k_T4_decay 0.158, km_brain 0.119, k_T4_payload 0.118.

*Weakens* run C's CIs, because they leave out noise-seed uncertainty, and any rank 3-5 claim. Use 20 or more
noise seeds for magnitudes (decision: kept as a caveat; the 10-seed tables stay primary).

### C8. Morris screening (`morris_screening.csv`, 22.5 k runs, 0.02 node-h)
Morris with r=50 trajectories and 4 levels agrees with Sobol: Spearman(mu*, ST) = 0.986 / 1.000 / 0.986. Ranks
1-2 and the top-5 set are the same, and the five structural zeros have mu* = 0 exactly. No disagreements were
flagged; the only differences are swaps within ranks 3-5.
*Supports* the Sobol results.

### C9. Arm and endpoint (`sobol_arms.csv`, 461 k runs, 0.25 node-h)
From the code (task10 `_eval` -> `run_single`), the main Sobol uses only the tri-modal arm: SRT 3 mg/d, AAV dose
t4_dose_total at day 30, and FUS on days 30/60/90. The endpoint is Tay-Sachs day-365 brain GM2.

AAV monotherapy gives the same ranks 1-2 and top-5 set (gm2_synth 0.417, vmax_brain 0.243). In the untreated
arm, gm2_synth explains nearly everything (ST 0.996); vmax_brain is 0.003, k_T4_decay is 0.001 (through the
initial enzyme level E0 = 0.02), and every other parameter is at most 1e-5. These values are identical across
priors.
*Supports* the result for treated arms; the ranking is specific to treatment.

---

## Part D (exports, M3)

### D1. Per-seed factorial raw values (`factorial_raw_per_seed.csv`, 24 re-runs)
The 8-arm x 200-seed day-365 brain GM2 values were exported from the M3 factorial JSON
(rundir_m3/data/factorial_arms_shapley.json, job 3596127). Seeds 0-199 are matched across arms. The arm means equal
factorial_8arms.csv at day 365. Seeds 0, 1 and 199 of every arm were re-run, and all 24 are bit-identical to the JSON.

### D2. Tri-modal state trajectories to day 730 (`trajectories_tay_sachs_states.csv`, 50 runs, <0.01 node-h)
Mean brain GM2 falls to its minimum at day 100 (3.17 nmol/g; per-seed minimum: median day 100, range 80-252) and then
rises: 24.7 at day 364, 79 at day 500, 289 at day 730. E_expr peaks at the same time (mean 4.28 at day 98; per-seed
peak median day 103) and then declines monotonically: 4.23 (day 100) -> 0.97 (364) -> 0.15 (730). T4_entry is about
0 after day 150, so no new expression is added. The humoral response (Ab) peaks at 0.21 (day 96) and the cellular
response (A_T) peaks at 0.11 (day 118); both then decline. In all 50 seeds, E_expr is lower and GM2 is higher at
day 730 than at that seed's GM2 minimum.

Across seeds, the size of the E_expr drop does not predict the size of the GM2 rise (r = -0.08).
So the rebound starts when expression peaks and tracks its decline over time. In the model equations, E declines
through k_T4_decay = 1/240 per day plus CTL clearance of 0.05 x A_T.

### D2 follow-up: counterfactual test of the rebound cause (`rebound_counterfactual_*.csv`, 200 runs, job 3602469, 0:00:08 = 0.002 node-h)
The design and decision rule were written into RUN_LOG.md before the run. Arms: tri-modal, nominal parameters,
seeds 0-49 matched, 730 days. BASE (nominal); NOWANE (k_T4_decay = 0 and k_ctl_clear_expr = 0); NODECAY; NOCTL.
Rebound = G_B(730) minus the minimum over days 60-730. BASE reproduces the D2 export exactly. Results:

| arm | mean rebound (nmol/g) | ratio to BASE [95% CI] | G_B day 365 | G_B day 730 | E_expr day 730 |
|---|---|---|---|---|---|
| BASE | 286.4 | 1 | 25.0 | 289.1 | 0.15 |
| NOWANE | 4.4 | **0.015 [0.011, 0.020]** | 3.5 | 6.1 | 3.36 |
| NODECAY | 52.2 | 0.18 [0.10, 0.28] | 10.3 | 54.3 | 1.49 |
| NOCTL | 93.8 | 0.33 [0.26, 0.40] | 9.1 | 95.9 | 0.47 |

With both waning routes switched off, 98.5% of the rebound disappears. Under the pre-specified rule (ratio <= 0.10),
**waning transgene expression causes the post-day-100 rebound in the model.** Both routes contribute: removing only
intrinsic decay leaves 18% of the rebound, and removing only CTL clearance leaves 33%.

Even in NOWANE, mean E_expr still drifts down (5.5 at day 100 to 3.4 at day 730), and a 4.4 nmol/g residual rebound
remains. With no decay terms, that drift can come only from E's multiplicative noise (sigma_e 0.04) together with the
state bounds; this source was not isolated.
*Supports* stating the cause as waning expression (intrinsic decay plus CTL clearance) **within the model**. It is a
model mechanism, not an empirical finding.

---

## Claims the paper can make
- gm2_synth is the most influential parameter for day-365 brain GM2 under treatment, and vmax_brain is second.
  This holds with probability 1 across bootstrap, sample-seed replicates, 40 noise seeds, 11 estimators, Morris,
  all three priors, and both tri-modal and AAV monotherapy (C1, C2, C5, C7, C8, C9).
- The top-5 set {gm2_synth, vmax_brain, k_T4_decay, km_brain, k_T4_payload} is robust (P >= 0.999; C2, C3, C7, C8, C9).
- inf_threshold, k_inf, k_res, rho_g and rho_i have exactly zero effect on brain GM2. The path is bit-identical
  under +-50% changes, which is a structural property of the model (B6, C4).
- The GM2 response is close to additive over these ranges (sum S1 about 0.95, no significant ST - S1; C6).
- The Milstein correction is implemented correctly for M3's noise (B2 T1-T3). Liver uses the same noise as
  brain under M3, with untreated CV 0.12 (B1). The saturation table is verified (B5).
- Bootstrap CIs are conservative with respect to the choice of Sobol sample (C1).
- t4_dose_total is rank 6 (P >= 0.997 in every source and prior; C2 addendum).
- In the model, the burden rebound after about day 100 is caused by waning transgene expression. Switching off intrinsic decay and CTL clearance removes 98.5% of it (ratio 0.015 [0.011, 0.020]; pre-specified test). Both routes contribute (D2 follow-up).

## Claims the paper must soften
- **gm2_synth ST magnitude.** Run C's 0.41 is at the top of the range: 10 sample-seed replicates average 0.383
  and 40 noise seeds give 0.387, while Homma-Saltelli gives 0.32-0.35. Quote about 0.38-0.39, with uncertainty
  from both the sample and the noise seeds (C1, C5, C7).
- **Meaning of the CIs.** State that they cover Sobol-sample variation only, not noise-seed variation (C7).
- **Seed-42 (single-path) tables.** Ranks 1-3 are tied even at N=4096. Present them as a sensitivity check (C3).
- **Noise-seed caveat on the primary (10-seed) table (state it in the text).** With 40 noise seeds, t4_dose_total ST falls from 0.071 to 0.029 [0.023, 0.036], and k_T4_decay rises from 0.116 to 0.158 and becomes rank 3 (P >= 0.98). Both 40-seed values are outside the 10-seed CIs. Ranks 1-2 and the top-5 set are unchanged. This is consistent with ranks 3-6 being unresolved (C2 addendum, C7).
- **Magnitudes for ranks 3-6.** Present the 10-seed values as estimates with the caveat above, not as precise values.
- **Scope of the rankings.** They apply to treated arms only; untreated variation is almost entirely gm2_synth (C9).
- **Absolute tri-modal endpoints at dt 0.2.** They are about 2.4% (about 0.7 nmol/g) below a dt 0.0125
  reference. Shapley shares and contrasts are unaffected in practice (B2).
- **The five structural-zero parameters.** They are zero for GM2 only. They do change damage, inflammation and
  the Bayley/QOL outputs (B6).

- **Cause of the burden rebound.** Say "in the model". The waning rate depends on k_T4_decay = 1/240 per day and the CTL parameters, which are assumptions. The timing of the rebound inherits their uncertainty (D2 follow-up).

## Claims the paper must drop
- Any ordering of ranks 3-5 (k_T4_payload / km_brain / k_T4_decay), for example "k_T4_payload ranks third".
  The ordering is unresolved by bootstrap (C2), changes with the noise seeds (C7: k_T4_decay is third at 40
  seeds), and differs between estimators and Morris (C5, C8).
- The old task9 benchmark prose: "untreated recovers above baseline", the "-0.01*G_B" root cause, and
  "SRT high-variance". All three are false under M3 (B3).
- Any statement that the five structural-zero parameters do not matter for the model's clinical outputs (B6).
- Any reading of the 10-seed dose (0.071) or decay (0.116) ST as precise, or any claim built on decay < payload or dose >> 0.03 (C2 addendum, C7).
- S2 values for any pair involving the five structural-zero parameters (the identical 0.047s). They are an estimator artifact; the true value is 0 (C6 addendum).
- Any ordering of km_brain vs k_T4_payload (ranks 4/5), even at 40 seeds.
