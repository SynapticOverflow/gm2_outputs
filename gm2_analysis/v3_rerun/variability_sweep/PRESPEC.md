# Variability sweep on GM2 v3: pre-specification

Written 2026-11-13, before any model run in this sweep. The job scripts record this file's sha256
in every output. This is a sensitivity analysis. No variant is chosen as "best", and no setting
below may be changed after results are seen. If a setting does change, the change goes in a dated
amendment at the bottom and is reported.

## Base model

`gm2_model_v3.py` (sha256 prefix `d4e571684faf0568`) is imported read-only and not modified.
Brain and liver use the same loss-term fix: `gm2_loss_brain = gm2_loss_liver = 0` (v3 default,
asserted at run time). No other v3 parameter changes. All other noise scales stay at v3 defaults.

## Milstein fix (all six variants)

v3's per-state correction is `0.5 * (b/|x|) * b * (dW^2 - dt)`, which is correct only when
b is proportional to x. `gm2_model_v3_noise.py` replaces it with the exact diagonal Milstein term
`0.5 * b_j * (db_j/dx_j) * (dW_j^2 - dt)`, where the derivative is analytic:
- multiplicative term `sigma * max(1e-8, x)`: derivative = sigma if x > 1e-8, else 0;
- additive day-to-day synthesis term (below): it does not depend on G_B or G_L, so the derivative is 0.
Everything else matches v3: bounds and clamping, drift, the order of RNG draws (one
`standard_normal(17)` per step from `default_rng(seed)`), and dt = 0.2.
Expected check: variant M1 reproduces v3 to within float noise (the corrections differ only when a state is ≤ 1e-8).

## Variants

| id | GM2 noise model (brain G_B and liver G_L, same treatment) |
|---|---|
| M1 | multiplicative, sigma_g = 0.06 (v3 default) |
| M2 | multiplicative, sigma_g = 0.03 |
| M3 | multiplicative, sigma_g = 0.01 |
| L1 | per-patient lognormal synthesis, CV 10 % + day-to-day noise |
| L2 | per-patient lognormal synthesis, CV 25 % + day-to-day noise |
| L3 | per-patient lognormal synthesis, CV 50 % + day-to-day noise |

Lognormal variants:
- `sigma_g = 0`, so G_B and G_L have no multiplicative noise.
- Per-patient multiplier: m = exp(mu + s Z), with s^2 = ln(1 + CV^2) and mu = -s^2/2, so E[m] = 1.
  Z = `default_rng([seed, 1]).standard_normal()`. This stream is separate from the dW stream, so
  the dW paths match the M variants and a seed is the same patient in every arm (common random numbers).
- Synthesis is `gm2_synth * m` and applies to brain and to liver (liver = 0.7 × synthesis, as in v3).
  In the Sobol runs it multiplies the sampled gm2_synth, so the Sobol input is the population
  typical value and m is the patient random effect.
- Small day-to-day noise: additive `b_GB = sigma_d * synth_i * (1 - inhib)` and
  `b_GL = sigma_d * 0.7 * synth_i * (1 - inhib)`, with sigma_d = 0.06 (the nominal v3 sigma_g,
  read as a 6 %/sqrt(day) coefficient of variation on the daily synthesis flux). The noise depends
  on brain drug B through inhib, which makes it non-commutative. Diagonal Milstein leaves out the
  Lévy-area terms, so for G_B and G_L the scheme is Euler-Maruyama (weak order 1).
- The initial state x0 (G_B = 890, G_L = 156) is the same for every patient and every variant.

## Outputs (each variant, Tay-Sachs, day 365, dt 0.2)

1. Untreated arm, seeds 0-199: mean, median, SD (ddof 1) of brain GM2, and the fraction of paths
   with GM2 > 890. Liver G_L mean and SD are also reported, as a check on runaway.
2. 8-arm factorial (seeds 0-199, CRN across arms, protocol as in `factorial_arms_shapley.py`:
   SRT 3 mg/day, AAV dose 1.0 at day 30 with 1-day pulse, `DEFAULT_FUS_EVENTS`). Exact Shapley over
   {SRT, AAV, FUS} on v(S) = E[untreated] - E[arm S]. 95 % CIs: joint percentile bootstrap of the
   200 seed indices across all 8 arms, B = 1000, `default_rng(42)`, as in `task5_paired_contrasts.py`.
   Shares are percent of total benefit. A share's CI is the percentile CI of the bootstrapped share
   (each bootstrap's Shapley divided by its own total), not the point-total convention used in
   RESULTS_V3.
3. 14-parameter Sobol, run C design from `task10_seed_sensitivity.py`. Each row is the mean of
   seeds 0-9 (CRN). N = 256, calc_second_order = True, 7,680 rows per scenario, three scenarios
   (as_documented, equal_width, tier1_promotion), sample seed 20260816, SALib bootstrap B = 1000
   with seed 8162026, 95 % percentile CIs. Reported: the top-5 set by S_T with S_T and CI, and
   whether it equals the v3 run-C top-5 set.

Nothing is ranked, selected or recommended across variants.

## Amendments

(none)
