# GM2 model v3 results (first-order GM2 loss terms removed)

Generated 2026-11-13 from SLURM jobs 3578692 (job0), 3578694 (job1), 3578695 (job2), 3578696 (job3),
Lonestar6, allocation IRI23021. All four jobs COMPLETED with empty stderr; `gm2_model_v2.py`
sha256 `6693427fa909a0a9…` unchanged before and after every job; v3 model sha256 `d4e571684faf0568…`.

- Raw outputs: `/scratch/11502/kartheek_nekkanti/gm2_v3_outputs/rundir_v3/data/` (and `seedsens_N256/`)
- Logs: `/scratch/11502/kartheek_nekkanti/gm2_v3_outputs/logs/`
- Full v2-vs-v3 table (1,195 rows, every quantity below plus CIs):
  `gm2_analysis/v3_rerun/results/v2_vs_v3_comparison.csv`
- Sections 1–12 below are the output of `v3_rerun/build_comparison.py` (reads output files only; no model runs).

## Gates (job0)

- v2 pipeline reproduces the archive bit-for-bit (all 4 days; max |Δ| = 0; Shapley and contrasts JSON identical).
- v3 test suite 5/5 pass. Untreated Tay-Sachs mean brain GM2 d365 = 1864.9 (median 1241.2; 66.5 % of 200 paths end > 890).
- Timing 0.416 s/run effective serial (< 0.55 gate).

## Headline findings

1. **Untreated arm now accumulates.** Tay-Sachs untreated mean brain GM2 (200 seeds, dt 0.2):
   661 → 1012 (d45), 493 → 1093 (d90), 350 → 1386 (d180), **251 → 1865 (d365)** (v2 → v3).
2. **Day-365 Shapley (tri-modal benefit, 95 % bootstrap CI, B = 1000):**

   | player | v2 | v3 | v3 share |
   |---|---|---|---|
   | SRT | 11.70 [11.01, 12.37] (5.12 %) | **40.10 [35.92, 44.93]** | 2.18 % |
   | AAV | 216.66 [199.66, 235.67] (94.88 %) | **1797.84 [1478.07, 2195.00]** | 97.82 % |
   | FUS | −0.0126 [−0.02, −0.0068] (−0.006 %) | **0.0197 [0.0078, 0.0327]** | 0.001 % |
   | total benefit | 228.4 | 1837.96 | |

   At dt 0.05 v3 FUS = 0.0009 [−0.0062, 0.0069] (CI spans 0). Acoustic k1/k2 gain: total benefit
   1837.963 vs 1837.959; FUS share ≤ 0.001 % at both. **The paper's FUS conclusion (negligible
   contribution) is unchanged in v3.** AAV dominance strengthens; SRT share halves (5.1 % → 2.2 %).
3. **14-parameter Sobol (seed-averaged run C):** same top-5 set as v2 in all three priors;
   gm2_synth stays rank 1 (0.44 → 0.41), vmax_brain rank 2 (0.22 → 0.24). k_T4_payload and km_brain
   swap places 4/5 in as_documented and tier1_promotion. Changes are all within the bootstrap CIs.
   Seed 42 single-path rankings are identical to v2 in all three priors.
4. **The five formerly-zero parameters (inf_threshold, k_inf, k_res, rho_g, rho_i) are still exactly
   zero** in every prior, in run A, run C, and all 15 fixed-seed replicates. This is structural,
   not a loss-term effect: `dG_B` (gm2_model_v3.py:300) depends only on synthesis, SRT inhibition and
   MM clearance; these five parameters enter only the inflammation/damage equations (lines 304–307),
   which do not feed back into G_B. Inflammation does now activate in the untreated arm (test c),
   but it cannot change the Sobol output (day-365 G_B).
5. **Saturation sweep (redesigned, k = 1e-6 … 1e2, tri-modal, 50 CRN seeds):** not flat above the
   calibrated k = 0.06 in either model: max relative change 31.2 % (v3) vs 25.1 % (v2), almost all
   from k ≥ 10. Within 0.06 ≤ k ≤ 0.1 the change is ≤ 2.2 % (v3). Elasticity at 0.06 is 0.033 (v3)
   vs 0.027 (v2). The archived sweep range (1e-18 … 1e-6) is flat in both because it lies 5+ decades
   below the calibrated value.
6. **Cross-disease:** the long-horizon diseases shift toward k_T4_decay dominance. MPS I, MLD,
   CLN2 S_T(k_T4_decay) rises to 0.61–0.80 (v2 0.58–0.68). **Niemann-Pick C flips** from
   gm2_synth ≈ 0.95 (v2) to k_T4_decay ≈ 0.60–0.63 (v3), in all three priors. Fabry stays
   gm2_synth ≈ 0.99. Pompe keeps the same dominant parameter (t4_dose_total; vmax_brain under equal_width) but larger (0.40–0.43 → 0.48–0.55).
   Tay-Sachs/Sandhoff/Krabbe/GM1: dominant parameter changes between k_T4_decay, vmax_brain and
   gm2_synth, but these three are within each other's CIs in both versions (sampling noise; the
   cross-disease Sobol X is unseeded, so v2 and v3 use different samples).
   FUS gain S_T ≤ 1.2e-5 in every disease and prior.
7. **Matched-control benchmark (task9b):** AAV-only 99.4 % / 99.4 % reduction vs matched untreated
   (v2 99.2 / 98.3); SRT-only **1.5 % [1.3, 1.8] / 3.1 % [2.7, 3.6]** (v2 2.3 / 5.5). Versus own
   baseline 890, SRT-only is now −4.2 % / −33.0 % (burden rises).

## Caveats

- **Equivalence verdicts use δ = 1 % of each model's own untreated d365 mean** (v2 2.51, v3 18.65).
  The v2 "different" → v3 "equivalent" flips at day 45 (AAV vs AAV+FUS: 5.07 → 5.63 nmol/g) come
  from δ growing 7×, not from the FUS effect shrinking.
- **External-benchmark prose in job3's log is stale.** `task9_external_benchmark.py` prints
  hard-coded v2 narrative ("untreated arm RECOVERS", "−227 % … still a clear net reduction")
  that contradicts the v3 numbers printed alongside it. Use the tables in section 11, not that text.
- Untreated 730-day mean is not monotone at 10 seeds (e.g. 1899.6 at d398, 1572.5 at d500) because
  multiplicative noise is wide. At 200 seeds the mean rises at every 30-day checkpoint (job0 test b).
- **krabbe_infantile is identical to tay-sachs** (same Y mean/SD, same trajectory) in both v2 and
  v3. This was already true in the archive and is not caused by v3.
- Run B (fresh noise per Sobol row) is invalid as a Sobol design (ΣS_T = 14–39, rho_i S_T up to 26).
  It is reported in `seedsens_N256/` for completeness only.
- Ranks 1–4 in the seed-42 convergence grid (k_T4_decay, vmax_brain, gm2_synth, km_brain, all
  0.19–0.23) still swap at N = 1024; S_T(k_T4_entry) = 0.038 ± 0.004.

---


v2 = archived `gm2_model_v2.py` outputs (sha256 `6693427fa909a0a9…`); v3 = `gm2_model_v3.py` (`gm2_loss_brain = gm2_loss_liver = 0`), identical drivers, seeds and sample sizes. Generated by `v3_rerun/build_comparison.py` from output files only; full detail in `v2_vs_v3_comparison.csv`.

## 1. Factorial arms: mean brain GM2 (nmol/g), 200 matched seeds, dt 0.2

| arm | day 45 (v2 → v3) | day 90 (v2 → v3) | day 180 (v2 → v3) | day 365 (v2 → v3) |
|---|---|---|---|---|
| untreated | 661.0 → 1011.9 | 492.6 → 1093.5 | 349.8 → 1386.4 | 250.8 → 1864.9 |
| SRT | 655.8 → 1005.7 | 481.8 → 1078.1 | 332.5 → 1350.7 | 230.1 → 1788.3 |
| AAV | 551.5 → 892.9 | 4.0 → 35.1 | 5.3 → 5.5 | 25.1 → 30.4 |
| FUS | 661.0 → 1011.9 | 492.6 → 1093.5 | 349.8 → 1386.4 | 250.8 → 1864.9 |
| SRT+AAV | 546.3 → 886.8 | 3.6 → 33.4 | 4.8 → 4.9 | 22.4 → 26.9 |
| SRT+FUS | 655.7 → 1005.6 | 481.7 → 1077.9 | 332.4 → 1350.5 | 230.1 → 1788.0 |
| AAV+FUS | 546.4 → 887.3 | 3.9 → 33.0 | 5.3 → 5.4 | 25.2 → 30.4 |
| tri-modal | 541.2 → 881.1 | 3.5 → 31.4 | 4.8 → 4.9 | 22.4 → 26.9 |

Practical-equivalence margin δ = 1% of the untreated day-365 mean: **v2 δ = 2.508**, **v3 δ = 18.649 nmol/g**.

## 2. Shapley decomposition of tri-modal benefit (bootstrap B=1000, seed 42)

| day | player | v2 Shapley [95% CI] | v2 share | v3 Shapley [95% CI] | v3 share |
|---|---|---|---|---|---|
| 45 | SRT | 5.25 [5.06, 5.45] | 4.38% | 6.19 [5.96, 6.43] | 4.73% |
| 45 | AAV | 112.01 [109.76, 114.14] | 93.48% | 121.79 [119.42, 124.01] | 93.09% |
| 45 | FUS | 2.56 [2.50, 2.63] | 2.14% | 2.85 [2.78, 2.92] | 2.18% |
| 90 | SRT | 5.60 [5.37, 5.84] | 1.14% | 8.55 [8.01, 9.05] | 0.80% |
| 90 | AAV | 483.47 [451.31, 516.51] | 98.84% | 1052.52 [984.49, 1124.69] | 99.10% |
| 90 | FUS | 0.07 [0.03, 0.15] | 0.01% | 1.03 [0.60, 1.49] | 0.10% |
| 180 | SRT | 8.91 [8.41, 9.47] | 2.58% | 18.15 [16.88, 19.59] | 1.31% |
| 180 | AAV | 336.08 [306.76, 369.66] | 97.41% | 1363.28 [1213.57, 1532.71] | 98.68% |
| 180 | FUS | 0.02 [0.02, 0.02] | 5.22e-03% | 0.04 [0.04, 0.05] | 3.23e-03% |
| 365 | SRT | 11.70 [11.01, 12.37] | 5.12% | 40.10 [35.92, 44.93] | 2.18% |
| 365 | AAV | 216.66 [199.66, 235.67] | 94.88% | 1797.84 [1478.07, 2195.00] | 97.82% |
| 365 | FUS | -0.01 [-0.02, -6.79e-03] | -5.53e-03% | 0.02 [7.82e-03, 0.03] | 1.07e-03% |

## 3. Paired matched-seed contrasts (mean burden(A) − burden(B); positive = added intervention lowers GM2)

Equivalence rule: 95% bootstrap CI inside ±δ → *equivalent*; entirely outside ±δ → *different*; otherwise *inconclusive*. v2 uses its own δ, v3 its own δ (1% of each model's untreated day-365 mean).

| day | contrast | v2 mean [95% CI] | v2 (δ v2) | v3 mean [95% CI] | v3 (δ v3) |
|---|---|---|---|---|---|
| 45 | untreated_vs_FUS_alone | 2.11e-08 [1.84e-08, 2.41e-08] | equivalent | 2.30e-08 [2.01e-08, 2.63e-08] | equivalent |
| 45 | AAV_vs_AAV_FUS | 5.070 [4.940, 5.203] | different | 5.630 [5.487, 5.766] | equivalent |
| 45 | SRT_vs_SRT_FUS | 0.062 [0.059, 0.064] | equivalent | 0.068 [0.065, 0.071] | equivalent |
| 45 | SRT_AAV_vs_tri_modal | 5.124 [4.989, 5.248] | different | 5.693 [5.552, 5.828] | equivalent |
| 90 | untreated_vs_FUS_alone | 2.19e-07 [1.96e-07, 2.45e-07] | equivalent | 2.83e-07 [2.53e-07, 3.18e-07] | equivalent |
| 90 | AAV_vs_AAV_FUS | 0.106 [0.024, 0.267] | equivalent | 2.058 [1.238, 3.043] | equivalent |
| 90 | SRT_vs_SRT_FUS | 0.104 [0.099, 0.109] | equivalent | 0.150 [0.143, 0.158] | equivalent |
| 90 | SRT_AAV_vs_tri_modal | 0.100 [0.022, 0.254] | equivalent | 2.001 [1.166, 3.053] | equivalent |
| 180 | untreated_vs_FUS_alone | 8.58e-07 [7.54e-07, 9.68e-07] | equivalent | 1.62e-06 [1.41e-06, 1.84e-06] | equivalent |
| 180 | AAV_vs_AAV_FUS | 0.011 [0.009, 0.012] | equivalent | 0.012 [0.010, 0.013] | equivalent |
| 180 | SRT_vs_SRT_FUS | 0.077 [0.070, 0.087] | equivalent | 0.235 [0.211, 0.264] | equivalent |
| 180 | SRT_AAV_vs_tri_modal | 0.010 [0.008, 0.011] | equivalent | 0.010 [0.009, 0.012] | equivalent |
| 365 | untreated_vs_FUS_alone | 7.33e-07 [6.44e-07, 8.28e-07] | equivalent | 3.39e-06 [2.95e-06, 3.89e-06] | equivalent |
| 365 | AAV_vs_AAV_FUS | -0.032 [-0.045, -0.019] | equivalent | -0.048 [-0.068, -0.029] | equivalent |
| 365 | SRT_vs_SRT_FUS | 0.013 [0.010, 0.016] | equivalent | 0.250 [0.202, 0.307] | equivalent |
| 365 | SRT_AAV_vs_tri_modal | -0.028 [-0.041, -0.017] | equivalent | -0.042 [-0.061, -0.025] | equivalent |

## 4. 14-parameter Sobol S_T (N=256, D=14, 7,680 rows/scenario, sample seed 20260816)

Seed-averaged = run C (each row the mean over noise seeds 0–9, 76,800 sims/scenario). Single path = run A seed 42. 95% interval = percentile bootstrap (B=1000, seed 8162026), as in task10. v2 values are the archived task10 outputs on the identical X.

### S_T, seed-averaged (C): v2 → v3 (95% interval for v3)

| parameter | as_documented | equal_width | tier1_promotion |
|---|---|---|---|
| k_T4_entry | 0.007 → **0.008** [0.006, 0.010] | 0.001 → **0.002** [0.001, 0.002] | 0.001 → **0.001** [9.88e-04, 0.002] |
| t4_dose_total | 0.065 → **0.074** [0.059, 0.093] | 0.016 → **0.019** [0.015, 0.024] | 0.071 → **0.081** [0.066, 0.099] |
| fus_entry_gain_scale | 1.75e-06 → **2.06e-06** [1.63e-06, 2.57e-06] | 1.91e-06 → **2.17e-06** [1.76e-06, 2.65e-06] | 1.85e-06 → **2.15e-06** [1.72e-06, 2.65e-06] |
| gm2_synth | 0.442 → **0.405** [0.330, 0.499] | 0.470 → **0.434** [0.355, 0.533] | 0.442 → **0.406** [0.331, 0.498] |
| k_T4_payload | 0.103 → **0.117** [0.095, 0.141] | 0.103 → **0.116** [0.095, 0.142] | 0.101 → **0.114** [0.093, 0.139] |
| km_brain | 0.109 → **0.108** [0.089, 0.130] | 0.115 → **0.116** [0.095, 0.140] | 0.108 → **0.108** [0.089, 0.131] |
| vmax_brain | 0.216 → **0.240** [0.195, 0.288] | 0.228 → **0.255** [0.207, 0.308] | 0.215 → **0.239** [0.195, 0.287] |
| k_T4_decay | 0.111 → **0.117** [0.096, 0.141] | 0.112 → **0.120** [0.099, 0.144] | 0.109 → **0.115** [0.094, 0.138] |
| IC50 | 0.005 → **0.005** [0.004, 0.006] | 0.005 → **0.005** [0.004, 0.006] | 0.005 → **0.005** [0.004, 0.006] |
| inf_threshold | 0.000 → **0.000** [0.000, 0.000] | 0.000 → **0.000** [0.000, 0.000] | 0.000 → **0.000** [0.000, 0.000] |
| k_inf | 0.000 → **0.000** [0.000, 0.000] | 0.000 → **0.000** [0.000, 0.000] | 0.000 → **0.000** [0.000, 0.000] |
| k_res | 0.000 → **0.000** [0.000, 0.000] | 0.000 → **0.000** [0.000, 0.000] | 0.000 → **0.000** [0.000, 0.000] |
| rho_g | 0.000 → **0.000** [0.000, 0.000] | 0.000 → **0.000** [0.000, 0.000] | 0.000 → **0.000** [0.000, 0.000] |
| rho_i | 0.000 → **0.000** [0.000, 0.000] | 0.000 → **0.000** [0.000, 0.000] | 0.000 → **0.000** [0.000, 0.000] |

| scenario | v2 top-5 | v3 top-5 | same set |
|---|---|---|---|
| as_documented | gm2_synth > vmax_brain > k_T4_decay > km_brain > k_T4_payload | gm2_synth > vmax_brain > k_T4_decay > k_T4_payload > km_brain | yes |
| equal_width | gm2_synth > vmax_brain > km_brain > k_T4_decay > k_T4_payload | gm2_synth > vmax_brain > k_T4_decay > km_brain > k_T4_payload | yes |
| tier1_promotion | gm2_synth > vmax_brain > k_T4_decay > km_brain > k_T4_payload | gm2_synth > vmax_brain > k_T4_decay > k_T4_payload > km_brain | yes |

### S_T, single path seed 42 (A): v2 → v3 (95% interval for v3)

| parameter | as_documented | equal_width | tier1_promotion |
|---|---|---|---|
| k_T4_entry | 0.039 → **0.040** [0.026, 0.059] | 0.001 → **0.001** [0.001, 0.002] | 0.004 → **0.004** [0.002, 0.005] |
| t4_dose_total | 0.058 → **0.059** [0.041, 0.082] | 0.001 → **0.002** [0.001, 0.002] | 0.038 → **0.039** [0.027, 0.050] |
| fus_entry_gain_scale | 1.89e-06 → **1.95e-06** [1.23e-06, 2.86e-06] | 4.01e-07 → **4.09e-07** [2.90e-07, 5.64e-07] | 1.06e-06 → **1.08e-06** [7.11e-07, 1.53e-06] |
| gm2_synth | 0.237 → **0.230** [0.183, 0.291] | 0.260 → **0.254** [0.203, 0.316] | 0.250 → **0.244** [0.196, 0.303] |
| k_T4_payload | 0.101 → **0.103** [0.081, 0.128] | 0.097 → **0.098** [0.078, 0.121] | 0.102 → **0.103** [0.082, 0.128] |
| km_brain | 0.185 → **0.186** [0.148, 0.233] | 0.206 → **0.208** [0.168, 0.252] | 0.198 → **0.199** [0.161, 0.245] |
| vmax_brain | 0.222 → **0.224** [0.178, 0.277] | 0.245 → **0.248** [0.196, 0.307] | 0.235 → **0.238** [0.189, 0.295] |
| k_T4_decay | 0.221 → **0.223** [0.181, 0.273] | 0.242 → **0.244** [0.202, 0.294] | 0.232 → **0.234** [0.194, 0.283] |
| IC50 | 0.003 → **0.003** [0.002, 0.004] | 0.003 → **0.003** [0.003, 0.004] | 0.003 → **0.003** [0.002, 0.004] |
| inf_threshold | 0.000 → **0.000** [0.000, 0.000] | 0.000 → **0.000** [0.000, 0.000] | 0.000 → **0.000** [0.000, 0.000] |
| k_inf | 0.000 → **0.000** [0.000, 0.000] | 0.000 → **0.000** [0.000, 0.000] | 0.000 → **0.000** [0.000, 0.000] |
| k_res | 0.000 → **0.000** [0.000, 0.000] | 0.000 → **0.000** [0.000, 0.000] | 0.000 → **0.000** [0.000, 0.000] |
| rho_g | 0.000 → **0.000** [0.000, 0.000] | 0.000 → **0.000** [0.000, 0.000] | 0.000 → **0.000** [0.000, 0.000] |
| rho_i | 0.000 → **0.000** [0.000, 0.000] | 0.000 → **0.000** [0.000, 0.000] | 0.000 → **0.000** [0.000, 0.000] |

| scenario | v2 top-5 | v3 top-5 | same set |
|---|---|---|---|
| as_documented | gm2_synth > vmax_brain > k_T4_decay > km_brain > k_T4_payload | gm2_synth > vmax_brain > k_T4_decay > km_brain > k_T4_payload | yes |
| equal_width | gm2_synth > vmax_brain > k_T4_decay > km_brain > k_T4_payload | gm2_synth > vmax_brain > k_T4_decay > km_brain > k_T4_payload | yes |
| tier1_promotion | gm2_synth > vmax_brain > k_T4_decay > km_brain > k_T4_payload | gm2_synth > vmax_brain > k_T4_decay > km_brain > k_T4_payload | yes |

### v2 S_T with its own 95% interval (for reference)

| parameter (v2, seed-averaged) | as_documented | equal_width | tier1_promotion |
|---|---|---|---|
| k_T4_entry | 0.007 [0.005, 0.008] | 0.001 [0.001, 0.002] | 0.001 [8.16e-04, 0.001] |
| t4_dose_total | 0.065 [0.052, 0.081] | 0.016 [0.013, 0.020] | 0.071 [0.057, 0.087] |
| fus_entry_gain_scale | 1.75e-06 [1.40e-06, 2.19e-06] | 1.91e-06 [1.56e-06, 2.34e-06] | 1.85e-06 [1.49e-06, 2.28e-06] |
| gm2_synth | 0.442 [0.366, 0.537] | 0.470 [0.389, 0.572] | 0.442 [0.368, 0.536] |
| k_T4_payload | 0.103 [0.085, 0.124] | 0.103 [0.085, 0.123] | 0.101 [0.084, 0.122] |
| km_brain | 0.109 [0.090, 0.130] | 0.115 [0.095, 0.138] | 0.108 [0.090, 0.130] |
| vmax_brain | 0.216 [0.179, 0.258] | 0.228 [0.187, 0.272] | 0.215 [0.178, 0.257] |
| k_T4_decay | 0.111 [0.091, 0.133] | 0.112 [0.093, 0.134] | 0.109 [0.090, 0.130] |
| IC50 | 0.005 [0.004, 0.006] | 0.005 [0.004, 0.006] | 0.005 [0.004, 0.006] |
| inf_threshold | 0.000 [0.000, 0.000] | 0.000 [0.000, 0.000] | 0.000 [0.000, 0.000] |
| k_inf | 0.000 [0.000, 0.000] | 0.000 [0.000, 0.000] | 0.000 [0.000, 0.000] |
| k_res | 0.000 [0.000, 0.000] | 0.000 [0.000, 0.000] | 0.000 [0.000, 0.000] |
| rho_g | 0.000 [0.000, 0.000] | 0.000 [0.000, 0.000] | 0.000 [0.000, 0.000] |
| rho_i | 0.000 [0.000, 0.000] | 0.000 [0.000, 0.000] | 0.000 [0.000, 0.000] |

### Previously zero-S_T parameters (inf_threshold, k_inf, k_res, rho_g, rho_i)

| parameter | as_documented | equal_width | tier1_promotion |
|---|---|---|---|
| inf_threshold | 0.000 → 0.000 [0.000, 0.000] | 0.000 → 0.000 [0.000, 0.000] | 0.000 → 0.000 [0.000, 0.000] |
| k_inf | 0.000 → 0.000 [0.000, 0.000] | 0.000 → 0.000 [0.000, 0.000] | 0.000 → 0.000 [0.000, 0.000] |
| k_res | 0.000 → 0.000 [0.000, 0.000] | 0.000 → 0.000 [0.000, 0.000] | 0.000 → 0.000 [0.000, 0.000] |
| rho_g | 0.000 → 0.000 [0.000, 0.000] | 0.000 → 0.000 [0.000, 0.000] | 0.000 → 0.000 [0.000, 0.000] |
| rho_i | 0.000 → 0.000 [0.000, 0.000] | 0.000 → 0.000 [0.000, 0.000] | 0.000 → 0.000 [0.000, 0.000] |

Rule: *non-zero* = seed-averaged S_T > 0.0001 (the task10/11 negligibility threshold) and percentile-CI lower bound > 0.

### 15 distinct fixed-seed replicates (noise-path study): S_T min / median / max

| scenario | v2 n | v2 rank-1 counts | v3 n | v3 rank-1 counts |
|---|---|---|---|---|
| as_documented | 15 | {"gm2_synth": 14, "vmax_brain": 1} | 15 | {"gm2_synth": 13, "t4_dose_total": 1, "vmax_brain": 1} |
| equal_width | 15 | {"gm2_synth": 14, "vmax_brain": 1} | 15 | {"gm2_synth": 13, "vmax_brain": 2} |
| tier1_promotion | 15 | {"gm2_synth": 14, "vmax_brain": 1} | 15 | {"gm2_synth": 12, "vmax_brain": 2, "t4_dose_total": 1} |

| parameter (min/median/max) | as_documented | equal_width | tier1_promotion |
|---|---|---|---|
| k_T4_entry | 0.003/0.028/0.066 → 0.003/0.035/0.081 | 9.19e-05/0.002/0.009 → 9.70e-05/0.002/0.010 | 2.74e-04/0.003/0.007 → 2.82e-04/0.004/0.008 |
| t4_dose_total | 0.015/0.088/0.368 → 0.015/0.092/0.394 | 6.66e-04/0.010/0.088 → 6.81e-04/0.011/0.099 | 0.013/0.080/0.382 → 0.013/0.085/0.410 |
| fus_entry_gain_scale | 1.92e-07/2.24e-06/1.78e-05 → 2.39e-07/2.73e-06/2.02e-05 | 9.67e-08/1.47e-06/2.27e-05 → 9.96e-08/1.54e-06/2.54e-05 | 1.38e-07/2.34e-06/1.91e-05 → 1.49e-07/2.56e-06/2.17e-05 |
| gm2_synth | 0.237/0.356/0.432 → 0.230/0.310/0.406 | 0.260/0.398/0.650 → 0.254/0.363/0.587 | 0.250/0.360/0.441 → 0.244/0.322/0.406 |
| k_T4_payload | 0.045/0.109/0.134 → 0.052/0.119/0.158 | 0.063/0.109/0.145 → 0.070/0.121/0.170 | 0.045/0.110/0.138 → 0.053/0.121/0.162 |
| km_brain | 0.032/0.124/0.199 → 0.035/0.123/0.202 | 0.046/0.148/0.227 → 0.053/0.154/0.230 | 0.032/0.139/0.208 → 0.035/0.143/0.211 |
| vmax_brain | 0.085/0.222/0.281 → 0.102/0.238/0.290 | 0.124/0.244/0.301 → 0.155/0.271/0.309 | 0.086/0.225/0.282 → 0.103/0.248/0.291 |
| k_T4_decay | 0.026/0.144/0.221 → 0.029/0.149/0.223 | 0.032/0.161/0.242 → 0.039/0.167/0.244 | 0.025/0.142/0.232 → 0.029/0.147/0.234 |
| IC50 | 0.002/0.004/0.006 → 0.002/0.004/0.006 | 0.002/0.005/0.007 → 0.002/0.004/0.007 | 0.002/0.004/0.006 → 0.002/0.004/0.006 |
| inf_threshold | 0.000/0.000/0.000 → 0.000/0.000/0.000 | 0.000/0.000/0.000 → 0.000/0.000/0.000 | 0.000/0.000/0.000 → 0.000/0.000/0.000 |
| k_inf | 0.000/0.000/0.000 → 0.000/0.000/0.000 | 0.000/0.000/0.000 → 0.000/0.000/0.000 | 0.000/0.000/0.000 → 0.000/0.000/0.000 |
| k_res | 0.000/0.000/0.000 → 0.000/0.000/0.000 | 0.000/0.000/0.000 → 0.000/0.000/0.000 | 0.000/0.000/0.000 → 0.000/0.000/0.000 |
| rho_g | 0.000/0.000/0.000 → 0.000/0.000/0.000 | 0.000/0.000/0.000 → 0.000/0.000/0.000 | 0.000/0.000/0.000 → 0.000/0.000/0.000 |
| rho_i | 0.000/0.000/0.000 → 0.000/0.000/0.000 | 0.000/0.000/0.000 → 0.000/0.000/0.000 | 0.000/0.000/0.000 → 0.000/0.000/0.000 |

## 5. Convergence grids (as_documented, seed 42, unseeded Sobol X as archived)

**calc_second_order=False**

| N | v2 S_T(k_entry) ± SE | v2 top-5 | v3 S_T(k_entry) ± SE | v3 top-5 |
|---|---|---|---|---|
| 64 | 0.0284 ± 0.0090 | k_T4_decay > vmax_brain > gm2_synth > km_brain > k_T4_payload | 0.0289 ± 0.0121 | vmax_brain > gm2_synth > k_T4_decay > km_brain > k_T4_payload |
| 128 | 0.0444 ± 0.0127 | gm2_synth > vmax_brain > k_T4_decay > km_brain > k_T4_payload | 0.0415 ± 0.0119 | k_T4_decay > gm2_synth > vmax_brain > km_brain > k_T4_payload |
| 256 | 0.0418 ± 0.0096 | k_T4_decay > gm2_synth > vmax_brain > km_brain > k_T4_payload | 0.0445 ± 0.0107 | k_T4_decay > vmax_brain > gm2_synth > km_brain > k_T4_payload |
| 512 | 0.0394 ± 0.0060 | k_T4_decay > gm2_synth > vmax_brain > km_brain > k_T4_payload | 0.0368 ± 0.0052 | k_T4_decay > gm2_synth > vmax_brain > km_brain > k_T4_payload |
| 1024 | 0.0418 ± 0.0043 | k_T4_decay > gm2_synth > vmax_brain > km_brain > k_T4_payload | 0.0384 ± 0.0037 | vmax_brain > k_T4_decay > gm2_synth > km_brain > k_T4_payload |

**calc_second_order=True**

| N | v2 S_T(k_entry) ± SE | v2 top-5 | v3 S_T(k_entry) ± SE | v3 top-5 |
|---|---|---|---|---|
| 64 | 0.0304 ± 0.0076 | k_T4_decay > vmax_brain > km_brain > gm2_synth > k_T4_payload | 0.0428 ± 0.0173 | gm2_synth > k_T4_decay > vmax_brain > km_brain > k_T4_payload |
| 128 | 0.0313 ± 0.0066 | vmax_brain > k_T4_decay > gm2_synth > km_brain > k_T4_payload | 0.0399 ± 0.0113 | vmax_brain > k_T4_decay > gm2_synth > km_brain > k_T4_payload |
| 256 | 0.0411 ± 0.0078 | vmax_brain > gm2_synth > k_T4_decay > km_brain > k_T4_payload | 0.0438 ± 0.0101 | k_T4_decay > gm2_synth > vmax_brain > km_brain > k_T4_payload |
| 512 | 0.0402 ± 0.0057 | k_T4_decay > vmax_brain > gm2_synth > km_brain > k_T4_payload | 0.0401 ± 0.0054 | k_T4_decay > vmax_brain > gm2_synth > km_brain > k_T4_payload |
| 1024 | 0.0413 ± 0.0042 | k_T4_decay > gm2_synth > vmax_brain > km_brain > k_T4_payload | 0.0390 ± 0.0042 | k_T4_decay > vmax_brain > gm2_synth > km_brain > k_T4_payload |

## 6. Cross-disease Sobol (ten diseases × three scenarios, seed 42, archived per-disease N and t_max)

95% intervals: percentile bootstrap on saved Y_raw (task7 method, B=1000, seed 8162026), v2 from `task_outputs/percentile_cis.json`. Sobol X is unseeded in these drivers (as archived), so v2 and v3 use different X; differences of the order of the CI width are sampling noise.

| disease | scenario | v2 dominant S_T [95%] | v3 dominant S_T [95%] | S_T k_T4_entry v2→v3 | S_T FUS gain v2→v3 |
|---|---|---|---|---|---|
| tay-sachs | as_documented | k_T4_decay 0.241 [0.201, 0.279] | k_T4_decay 0.230 [0.188, 0.280] | 0.047 → 0.048 | 3.18e-06 → 3.62e-06 |
| tay-sachs | equal_width | gm2_synth 0.259 [0.214, 0.311] | vmax_brain 0.241 [0.203, 0.288] | 0.001 → 0.001 | 5.09e-07 → 4.77e-07 |
| tay-sachs | tier1_promotion | k_T4_decay 0.232 [0.195, 0.276] | k_T4_decay 0.238 [0.201, 0.282] | 0.003 → 0.004 | 1.87e-06 → 2.32e-06 |
| sandhoff | as_documented | gm2_synth 0.241 [0.207, 0.283] | k_T4_decay 0.232 [0.194, 0.279] | 0.040 → 0.044 | 3.48e-06 → 2.90e-06 |
| sandhoff | equal_width | vmax_brain 0.257 [0.223, 0.297] | k_T4_decay 0.249 [0.211, 0.296] | 0.001 → 0.002 | 5.12e-07 → 5.12e-07 |
| sandhoff | tier1_promotion | k_T4_decay 0.228 [0.187, 0.278] | vmax_brain 0.251 [0.210, 0.303] | 0.004 → 0.004 | 1.75e-06 → 2.30e-06 |
| pompe | as_documented | t4_dose_total 0.417 [0.352, 0.494] | t4_dose_total 0.484 [0.431, 0.541] | 0.170 → 0.179 | 5.56e-06 → 4.83e-06 |
| pompe | equal_width | vmax_brain 0.399 [0.349, 0.449] | vmax_brain 0.551 [0.486, 0.623] | 0.016 → 0.035 | 3.31e-06 → 5.86e-06 |
| pompe | tier1_promotion | t4_dose_total 0.432 [0.365, 0.506] | t4_dose_total 0.542 [0.485, 0.606] | 0.017 → 0.024 | 3.59e-06 → 3.80e-06 |
| krabbe_infantile | as_documented | k_T4_decay 0.225 [0.198, 0.255] | k_T4_decay 0.225 [0.198, 0.253] | 0.038 → 0.043 | 3.05e-06 → 3.49e-06 |
| krabbe_infantile | equal_width | gm2_synth 0.251 [0.227, 0.277] | k_T4_decay 0.251 [0.227, 0.276] | 0.001 → 0.002 | 5.44e-07 → 5.55e-07 |
| krabbe_infantile | tier1_promotion | gm2_synth 0.234 [0.209, 0.259] | k_T4_decay 0.241 [0.216, 0.268] | 0.004 → 0.004 | 1.93e-06 → 1.82e-06 |
| gm1_infantile | as_documented | gm2_synth 0.231 [0.205, 0.260] | gm2_synth 0.238 [0.211, 0.265] | 0.063 → 0.064 | 1.10e-05 → 1.21e-05 |
| gm1_infantile | equal_width | gm2_synth 0.294 [0.266, 0.325] | vmax_brain 0.269 [0.245, 0.297] | 0.003 → 0.003 | 4.15e-06 → 4.33e-06 |
| gm1_infantile | tier1_promotion | gm2_synth 0.260 [0.232, 0.288] | gm2_synth 0.258 [0.230, 0.287] | 0.006 → 0.006 | 8.04e-06 → 9.45e-06 |
| mps1_hurler | as_documented | k_T4_decay 0.597 [0.478, 0.728] | k_T4_decay 0.750 [0.604, 0.915] | 0.009 → 0.013 | 1.19e-06 → 1.98e-06 |
| mps1_hurler | equal_width | k_T4_decay 0.623 [0.506, 0.760] | k_T4_decay 0.803 [0.645, 0.964] | 0.002 → 0.002 | 1.48e-06 → 1.97e-06 |
| mps1_hurler | tier1_promotion | k_T4_decay 0.597 [0.467, 0.740] | k_T4_decay 0.705 [0.578, 0.856] | 0.002 → 0.002 | 1.16e-06 → 2.24e-06 |
| mld_late_infantile | as_documented | k_T4_decay 0.597 [0.500, 0.707] | k_T4_decay 0.613 [0.512, 0.728] | 0.023 → 0.027 | 2.93e-06 → 3.67e-06 |
| mld_late_infantile | equal_width | k_T4_decay 0.684 [0.566, 0.804] | k_T4_decay 0.704 [0.592, 0.833] | 0.004 → 0.004 | 3.42e-06 → 3.82e-06 |
| mld_late_infantile | tier1_promotion | k_T4_decay 0.584 [0.490, 0.685] | k_T4_decay 0.626 [0.518, 0.752] | 0.004 → 0.005 | 2.40e-06 → 3.79e-06 |
| cln2 | as_documented | k_T4_decay 0.598 [0.533, 0.677] | k_T4_decay 0.745 [0.668, 0.829] | 0.009 → 0.013 | 1.11e-06 → 1.61e-06 |
| cln2 | equal_width | k_T4_decay 0.620 [0.550, 0.696] | k_T4_decay 0.800 [0.714, 0.880] | 0.002 → 0.002 | 1.45e-06 → 1.85e-06 |
| cln2 | tier1_promotion | k_T4_decay 0.592 [0.524, 0.662] | k_T4_decay 0.753 [0.683, 0.833] | 0.001 → 0.002 | 1.25e-06 → 1.76e-06 |
| niemann_pick_c | as_documented | gm2_synth 0.959 [0.840, 1.088] | k_T4_decay 0.600 [0.485, 0.758] | 3.92e-04 → 0.009 | 4.75e-08 → 1.12e-06 |
| niemann_pick_c | equal_width | gm2_synth 0.951 [0.789, 1.120] | k_T4_decay 0.632 [0.497, 0.795] | 8.03e-05 → 0.002 | 1.11e-07 → 1.13e-06 |
| niemann_pick_c | tier1_promotion | gm2_synth 0.956 [0.787, 1.126] | k_T4_decay 0.602 [0.470, 0.740] | 7.11e-05 → 0.001 | 4.65e-08 → 8.44e-07 |
| fabry | as_documented | gm2_synth 0.991 [0.877, 1.110] | gm2_synth 0.985 [0.863, 1.109] | 3.05e-08 → 2.76e-07 | 9.55e-28 → 3.00e-17 |
| fabry | equal_width | gm2_synth 0.991 [0.870, 1.109] | gm2_synth 0.985 [0.852, 1.116] | 4.91e-09 → 4.76e-08 | 1.61e-27 → 3.07e-17 |
| fabry | tier1_promotion | gm2_synth 0.991 [0.860, 1.117] | gm2_synth 0.993 [0.877, 1.117] | 4.88e-09 → 4.78e-08 | 1.10e-27 → 4.30e-17 |

## 7. k_T4_entry saturation sweep (tri-modal protocol, 50 realizations, CRN seeds 0–49)

| sweep | mean G_B(365) range | mean at 0.06 | max |Δ|/Y(0.06), k≥0.06 | elasticity at 0.06 | verdict |
|---|---|---|---|---|---|
| archived v2 sweep, logspace(-18,-6,25) | 226.63–226.83 | – | – | – | range lies 5+ decades below calibrated 0.06 |
| v2, redesigned (1e-6..1e2, 44 pts) | 226.63 (k=1e-6) … 26.33 (k=1e2) | 21.04 | 0.2514 | 0.0265 | flat above 0.06: no |
| v2, archived range rerun (1e-18..1e-6) | 226.63–226.83 | – | – | – |  |
| v3, redesigned (1e-6..1e2, 44 pts) | 1768.22 (k=1e-6) … 32.51 (k=1e2) | 24.79 | 0.3116 | 0.0332 | flat above 0.06: no |
| v3, archived range rerun (1e-18..1e-6) | 1768.22–1769.21 | – | – | – |  |

**v2 paired difference vs k = 0.06 (k ≥ 0.06)**

| k | mean G_B | Y(k) − Y(0.06) ± SE | rel. change |
|---|---|---|---|
| 0.06 | 21.04 | 0.000 ± 0.000 | 0.00% |
| 0.0605 | 21.04 | 0.005 ± 0.003 | 0.02% |
| 0.0705 | 21.15 | 0.108 ± 0.055 | 0.51% |
| 0.0823 | 21.27 | 0.226 ± 0.103 | 1.08% |
| 0.096 | 21.39 | 0.351 ± 0.145 | 1.67% |
| 0.1 | 21.42 | 0.384 ± 0.155 | 1.83% |
| 0.178 | 21.85 | 0.809 ± 0.268 | 3.85% |
| 0.316 | 22.14 | 1.102 ± 0.336 | 5.24% |
| 0.562 | 22.32 | 1.279 ± 0.382 | 6.08% |
| 1 | 22.43 | 1.390 ± 0.417 | 6.61% |
| 1.78 | 22.52 | 1.476 ± 0.442 | 7.01% |
| 3.16 | 22.86 | 1.815 ± 0.508 | 8.63% |
| 5.62 | 23.11 | 2.069 ± 0.559 | 9.83% |
| 10 | 23.40 | 2.359 ± 0.618 | 11.21% |
| 17.8 | 25.08 | 4.041 ± 0.886 | 19.21% |
| 31.6 | 25.87 | 4.834 ± 1.016 | 22.98% |
| 56.2 | 26.14 | 5.100 ± 1.045 | 24.24% |
| 100 | 26.33 | 5.290 ± 1.066 | 25.14% |

**v2 below the calibrated value (k < 0.06)**

| k | mean G_B | elasticity |
|---|---|---|
| 1e-06 | 226.63 | -0.0012 |
| 1.78e-06 | 226.47 | -0.0017 |
| 3.16e-06 | 226.19 | -0.0030 |
| 5.62e-06 | 225.69 | -0.0053 |
| 1e-05 | 224.81 | -0.0095 |
| 1.78e-05 | 223.25 | -0.0168 |
| 3.16e-05 | 220.49 | -0.0300 |
| 5.62e-05 | 215.66 | -0.0536 |
| 0.0001 | 207.30 | -0.0956 |
| 0.000178 | 193.19 | -0.1691 |
| 0.000316 | 170.63 | -0.2883 |
| 0.000562 | 138.61 | -0.4529 |
| 0.001 | 101.29 | -0.6124 |
| 0.00178 | 68.49 | -0.6592 |
| 0.00316 | 47.42 | -0.6049 |
| 0.00562 | 34.13 | -0.5098 |
| 0.01 | 26.37 | -0.3632 |
| 0.0178 | 22.47 | -0.2330 |
| 0.024 | 21.50 | -0.1267 |
| 0.028 | 21.21 | -0.0749 |
| 0.0316 | 21.06 | -0.0549 |
| 0.0327 | 21.03 | -0.0299 |
| 0.0381 | 20.95 | -0.0161 |
| 0.0444 | 20.93 | 0.0035 |
| 0.0518 | 20.97 | 0.0153 |
| 0.0562 | 21.00 | 0.0237 |

**v3 paired difference vs k = 0.06 (k ≥ 0.06)**

| k | mean G_B | Y(k) − Y(0.06) ± SE | rel. change |
|---|---|---|---|
| 0.06 | 24.79 | 0.000 ± 0.000 | 0.00% |
| 0.0605 | 24.80 | 0.007 ± 0.004 | 0.03% |
| 0.0705 | 24.95 | 0.157 ± 0.083 | 0.63% |
| 0.0823 | 25.12 | 0.328 ± 0.154 | 1.32% |
| 0.096 | 25.29 | 0.506 ± 0.218 | 2.04% |
| 0.1 | 25.34 | 0.554 ± 0.234 | 2.23% |
| 0.178 | 25.95 | 1.162 ± 0.407 | 4.69% |
| 0.316 | 26.37 | 1.584 ± 0.516 | 6.39% |
| 0.562 | 26.63 | 1.844 ± 0.592 | 7.44% |
| 1 | 26.80 | 2.011 ± 0.650 | 8.11% |
| 1.78 | 26.93 | 2.138 ± 0.690 | 8.62% |
| 3.16 | 27.42 | 2.628 ± 0.801 | 10.60% |
| 5.62 | 27.79 | 2.996 ± 0.887 | 12.09% |
| 10 | 28.21 | 3.421 ± 0.986 | 13.80% |
| 17.8 | 30.69 | 5.906 ± 1.450 | 23.82% |
| 31.6 | 31.85 | 7.057 ± 1.679 | 28.47% |
| 56.2 | 32.23 | 7.443 ± 1.729 | 30.03% |
| 100 | 32.51 | 7.724 ± 1.767 | 31.16% |

**v3 below the calibrated value (k < 0.06)**

| k | mean G_B | elasticity |
|---|---|---|
| 1e-06 | 1768.22 | -0.0008 |
| 1.78e-06 | 1767.45 | -0.0011 |
| 3.16e-06 | 1766.07 | -0.0019 |
| 5.62e-06 | 1763.63 | -0.0033 |
| 1e-05 | 1759.29 | -0.0060 |
| 1.78e-05 | 1751.59 | -0.0106 |
| 3.16e-05 | 1737.92 | -0.0190 |
| 5.62e-05 | 1713.73 | -0.0341 |
| 0.0001 | 1671.04 | -0.0617 |
| 0.000178 | 1596.23 | -0.1132 |
| 0.000316 | 1466.89 | -0.2122 |
| 0.000562 | 1250.28 | -0.4043 |
| 0.001 | 921.01 | -0.7259 |
| 0.00178 | 542.07 | -1.2789 |
| 0.00316 | 211.26 | -1.8840 |
| 0.00562 | 61.95 | -1.6168 |
| 0.01 | 32.84 | -0.7305 |
| 0.0178 | 26.72 | -0.2946 |
| 0.024 | 25.38 | -0.1482 |
| 0.028 | 24.98 | -0.0859 |
| 0.0316 | 24.78 | -0.0622 |
| 0.0327 | 24.74 | -0.0327 |
| 0.0381 | 24.63 | -0.0164 |
| 0.0444 | 24.62 | 0.0065 |
| 0.0518 | 24.68 | 0.0202 |
| 0.0562 | 24.74 | 0.0300 |

## 8. dt refinement

### Factorial at dt 0.05 (200 seeds): Shapley share % and untreated mean

| day | v2 untreated | v3 untreated | v2 share SRT/AAV/FUS % | v3 share SRT/AAV/FUS % |
|---|---|---|---|---|
| 45 | 667.19 | 1021.08 | 3.62 / 95.29 / 1.10 | 3.91 / 94.97 / 1.12 |
| 90 | 502.93 | 1116.79 | 0.95 / 99.04 / 0.01 | 0.68 / 99.25 / 0.06 |
| 180 | 328.79 | 1288.63 | 2.17 / 97.82 / 2.32e-03 | 1.11 / 98.89 / 1.37e-03 |
| 365 | 233.56 | 1566.87 | 4.29 / 95.71 / -3.50e-03 | 1.92 / 98.08 / 5.85e-05 |

### Ensemble means across dt (200 seeds; dt 0.2 → 0.0125)

| day | arm | v2 mean at dt 0.2/0.1/0.05/0.025/0.0125 | v3 mean at dt 0.2/0.1/0.05/0.025/0.0125 |
|---|---|---|---|
| day45 | none | 661.0 / 651.2 / 667.2 / 659.5 / 647.6 | 1011.9 / 996.5 / 1021.1 / 1009.1 / 990.8 |
| day45 | SRT | 655.8 / 646.5 / 662.8 / 655.2 / 643.5 | 1005.7 / 991.0 / 1015.9 / 1004.2 / 986.1 |
| day45 | AAV | 551.5 / 538.0 / 554.3 / 544.2 / 532.6 | 892.9 / 873.4 / 898.2 / 883.6 / 865.4 |
| day45 | AAV+FUS | 546.4 / 535.1 / 551.7 / 541.6 / 530.0 | 887.3 / 870.2 / 895.3 / 880.6 / 862.5 |
| day45 | SRT+AAV | 546.3 / 533.4 / 550.0 / 540.1 / 528.6 | 886.8 / 867.9 / 893.1 / 878.7 / 860.7 |
| day45 | tri | 541.2 / 530.5 / 547.4 / 537.4 / 526.0 | 881.1 / 864.7 / 890.2 / 875.7 / 857.7 |
| day365 | none | 250.8 / 241.0 / 233.6 / 244.4 / 244.9 | 1864.9 / 1692.3 / 1566.9 / 1605.1 / 1653.6 |
| day365 | SRT | 230.1 / 223.0 / 217.4 / 228.2 / 228.9 | 1788.3 / 1628.0 / 1510.5 / 1547.2 / 1596.8 |
| day365 | AAV | 25.1 / 24.4 / 23.1 / 22.3 / 24.3 | 30.4 / 29.3 / 27.9 / 26.1 / 29.0 |
| day365 | AAV+FUS | 25.2 / 24.5 / 23.2 / 22.3 / 24.4 | 30.4 / 29.4 / 28.0 / 26.2 / 29.1 |
| day365 | SRT+AAV | 22.4 / 22.1 / 21.1 / 20.4 / 22.2 | 26.9 / 26.3 / 25.3 / 23.8 / 26.4 |
| day365 | tri | 22.4 / 22.1 / 21.1 / 20.4 / 22.3 | 26.9 / 26.4 / 25.3 / 23.8 / 26.4 |

### Fixed-matrix Sobol (sample seed 42), dt 0.2 vs 0.05: top-3 S_T

| scenario | model | dt 0.2 top-3 | dt 0.05 top-3 |
|---|---|---|---|
| as_documented | v2 | gm2_synth=0.227, k_T4_decay=0.219, vmax_brain=0.213 | t4_dose_total=0.476, gm2_synth=0.257, vmax_brain=0.100 |
| as_documented | v3 | gm2_synth=0.221, k_T4_decay=0.221, vmax_brain=0.215 | t4_dose_total=0.494, gm2_synth=0.233, vmax_brain=0.110 |
| equal_width | v2 | gm2_synth=0.249, k_T4_decay=0.237, vmax_brain=0.232 | gm2_synth=0.410, vmax_brain=0.172, t4_dose_total=0.156 |
| equal_width | v3 | gm2_synth=0.243, k_T4_decay=0.239, vmax_brain=0.234 | gm2_synth=0.371, vmax_brain=0.192, t4_dose_total=0.168 |
| tier1_promotion | v2 | gm2_synth=0.234, k_T4_decay=0.228, vmax_brain=0.222 | t4_dose_total=0.501, gm2_synth=0.264, vmax_brain=0.102 |
| tier1_promotion | v3 | k_T4_decay=0.229, gm2_synth=0.228, vmax_brain=0.224 | t4_dose_total=0.519, gm2_synth=0.240, vmax_brain=0.113 |

## 9. Acoustic FUS robustness (fus_entry_gain_scale k1 = 1.5, k2 = 1.665961)

### k1: Shapley

| day | player | v2 Shapley [95% CI] | v2 share | v3 Shapley [95% CI] | v3 share |
|---|---|---|---|---|---|
| 45 | SRT | 5.25 [5.06, 5.44] | 4.38% | 6.19 [5.96, 6.42] | 4.73% |
| 45 | AAV | 112.01 [109.49, 114.36] | 93.48% | 121.79 [119.17, 124.22] | 93.09% |
| 45 | FUS | 2.56 [2.50, 2.63] | 2.14% | 2.85 [2.78, 2.92] | 2.18% |
| 90 | SRT | 5.60 [5.38, 5.83] | 1.14% | 8.55 [8.07, 9.07] | 0.80% |
| 90 | AAV | 483.47 [450.63, 518.29] | 98.84% | 1052.52 [982.65, 1124.49] | 99.10% |
| 90 | FUS | 0.07 [0.03, 0.15] | 0.01% | 1.03 [0.60, 1.49] | 0.10% |
| 180 | SRT | 8.91 [8.41, 9.44] | 2.58% | 18.15 [16.89, 19.55] | 1.31% |
| 180 | AAV | 336.08 [307.40, 367.90] | 97.41% | 1363.28 [1215.71, 1524.74] | 98.68% |
| 180 | FUS | 0.02 [0.02, 0.02] | 5.22e-03% | 0.04 [0.04, 0.05] | 3.23e-03% |
| 365 | SRT | 11.70 [11.01, 12.37] | 5.12% | 40.10 [35.92, 44.93] | 2.18% |
| 365 | AAV | 216.66 [199.66, 235.67] | 94.88% | 1797.84 [1478.07, 2195.00] | 97.82% |
| 365 | FUS | -0.01 [-0.02, -6.79e-03] | -5.53e-03% | 0.02 [7.82e-03, 0.03] | 1.07e-03% |

### k1: paired contrasts (δ v2 = 2.508, δ v3 = 18.649)

| day | contrast | v2 mean [95% CI] | v2 (δ v2) | v3 mean [95% CI] | v3 (δ v3) |
|---|---|---|---|---|---|
| 45 | untreated_vs_FUS_alone | 2.11e-08 [1.84e-08, 2.41e-08] | equivalent | 2.30e-08 [2.01e-08, 2.63e-08] | equivalent |
| 45 | AAV_vs_AAV_FUS | 5.070 [4.940, 5.203] | different | 5.630 [5.487, 5.766] | equivalent |
| 45 | SRT_vs_SRT_FUS | 0.062 [0.059, 0.064] | equivalent | 0.068 [0.065, 0.071] | equivalent |
| 45 | SRT_AAV_vs_tri_modal | 5.124 [4.989, 5.248] | different | 5.693 [5.552, 5.828] | equivalent |
| 90 | untreated_vs_FUS_alone | 2.19e-07 [1.93e-07, 2.45e-07] | equivalent | 2.83e-07 [2.50e-07, 3.18e-07] | equivalent |
| 90 | AAV_vs_AAV_FUS | 0.106 [0.024, 0.268] | equivalent | 2.058 [1.192, 3.158] | equivalent |
| 90 | SRT_vs_SRT_FUS | 0.104 [0.099, 0.108] | equivalent | 0.150 [0.143, 0.157] | equivalent |
| 90 | SRT_AAV_vs_tri_modal | 0.100 [0.022, 0.253] | equivalent | 2.001 [1.159, 2.991] | equivalent |
| 180 | untreated_vs_FUS_alone | 8.58e-07 [7.53e-07, 9.75e-07] | equivalent | 1.62e-06 [1.42e-06, 1.85e-06] | equivalent |
| 180 | AAV_vs_AAV_FUS | 0.011 [0.009, 0.013] | equivalent | 0.012 [0.010, 0.013] | equivalent |
| 180 | SRT_vs_SRT_FUS | 0.077 [0.069, 0.086] | equivalent | 0.235 [0.210, 0.262] | equivalent |
| 180 | SRT_AAV_vs_tri_modal | 0.010 [0.008, 0.011] | equivalent | 0.010 [0.009, 0.012] | equivalent |
| 365 | untreated_vs_FUS_alone | 7.33e-07 [6.42e-07, 8.33e-07] | equivalent | 3.39e-06 [2.91e-06, 3.92e-06] | equivalent |
| 365 | AAV_vs_AAV_FUS | -0.032 [-0.047, -0.020] | equivalent | -0.048 [-0.070, -0.029] | equivalent |
| 365 | SRT_vs_SRT_FUS | 0.013 [0.010, 0.016] | equivalent | 0.250 [0.203, 0.308] | equivalent |
| 365 | SRT_AAV_vs_tri_modal | -0.028 [-0.041, -0.018] | equivalent | -0.042 [-0.060, -0.026] | equivalent |

### k2: Shapley

| day | player | v2 Shapley [95% CI] | v2 share | v3 Shapley [95% CI] | v3 share |
|---|---|---|---|---|---|
| 45 | SRT | 5.25 [5.06, 5.44] | 4.36% | 6.19 [5.96, 6.42] | 4.71% |
| 45 | AAV | 112.29 [109.76, 114.64] | 93.28% | 122.10 [119.47, 124.54] | 92.89% |
| 45 | FUS | 2.84 [2.77, 2.92] | 2.36% | 3.16 [3.08, 3.24] | 2.40% |
| 90 | SRT | 5.60 [5.38, 5.83] | 1.14% | 8.54 [8.06, 9.07] | 0.80% |
| 90 | AAV | 483.47 [450.64, 518.29] | 98.84% | 1052.63 [982.72, 1124.61] | 99.09% |
| 90 | FUS | 0.07 [0.03, 0.16] | 0.02% | 1.14 [0.66, 1.65] | 0.11% |
| 180 | SRT | 8.91 [8.41, 9.44] | 2.58% | 18.15 [16.89, 19.55] | 1.31% |
| 180 | AAV | 336.08 [307.40, 367.90] | 97.41% | 1363.28 [1215.71, 1524.74] | 98.68% |
| 180 | FUS | 0.02 [0.02, 0.02] | 5.38e-03% | 0.05 [0.04, 0.05] | 3.27e-03% |
| 365 | SRT | 11.70 [11.01, 12.37] | 5.13% | 40.10 [35.92, 44.93] | 2.18% |
| 365 | AAV | 216.66 [199.66, 235.66] | 94.88% | 1797.84 [1478.07, 2194.99] | 97.82% |
| 365 | FUS | -0.01 [-0.02, -7.86e-03] | -6.27e-03% | 0.02 [4.57e-03, 0.03] | 9.37e-04% |

### k2: paired contrasts (δ v2 = 2.508, δ v3 = 18.649)

| day | contrast | v2 mean [95% CI] | v2 (δ v2) | v3 mean [95% CI] | v3 (δ v3) |
|---|---|---|---|---|---|
| 45 | untreated_vs_FUS_alone | 2.34e-08 [2.04e-08, 2.68e-08] | equivalent | 2.55e-08 [2.23e-08, 2.92e-08] | equivalent |
| 45 | AAV_vs_AAV_FUS | 5.630 [5.486, 5.778] | different | 6.252 [6.094, 6.403] | equivalent |
| 45 | SRT_vs_SRT_FUS | 0.062 [0.059, 0.064] | equivalent | 0.068 [0.065, 0.071] | equivalent |
| 45 | SRT_AAV_vs_tri_modal | 5.683 [5.534, 5.821] | different | 6.316 [6.158, 6.465] | equivalent |
| 90 | untreated_vs_FUS_alone | 2.43e-07 [2.15e-07, 2.72e-07] | equivalent | 3.14e-07 [2.78e-07, 3.53e-07] | equivalent |
| 90 | AAV_vs_AAV_FUS | 0.117 [0.026, 0.296] | equivalent | 2.279 [1.319, 3.498] | equivalent |
| 90 | SRT_vs_SRT_FUS | 0.104 [0.099, 0.108] | equivalent | 0.150 [0.143, 0.157] | equivalent |
| 90 | SRT_AAV_vs_tri_modal | 0.110 [0.024, 0.280] | equivalent | 2.214 [1.281, 3.312] | equivalent |
| 180 | untreated_vs_FUS_alone | 9.54e-07 [8.37e-07, 1.08e-06] | equivalent | 1.80e-06 [1.58e-06, 2.05e-06] | equivalent |
| 180 | AAV_vs_AAV_FUS | 0.012 [0.010, 0.014] | equivalent | 0.013 [0.011, 0.015] | equivalent |
| 180 | SRT_vs_SRT_FUS | 0.077 [0.069, 0.086] | equivalent | 0.235 [0.210, 0.262] | equivalent |
| 180 | SRT_AAV_vs_tri_modal | 0.011 [0.009, 0.012] | equivalent | 0.012 [0.010, 0.013] | equivalent |
| 365 | untreated_vs_FUS_alone | 8.15e-07 [7.14e-07, 9.26e-07] | equivalent | 3.76e-06 [3.23e-06, 4.36e-06] | equivalent |
| 365 | AAV_vs_AAV_FUS | -0.035 [-0.052, -0.022] | equivalent | -0.053 [-0.078, -0.032] | equivalent |
| 365 | SRT_vs_SRT_FUS | 0.013 [0.010, 0.016] | equivalent | 0.250 [0.203, 0.308] | equivalent |
| 365 | SRT_AAV_vs_tri_modal | -0.032 [-0.045, -0.020] | equivalent | -0.047 [-0.067, -0.029] | equivalent |

fus_gain_mapping rerun (acoustic model only, no GM2 dependence): k2 gain 1.665961 → 1.665961; identical: True.

## 10. Model verification tests (task_outputs/verification_tests.py, unchanged)

| test | v2 passed | v3 passed |
|---|---|---|
| a_zero_srt_dose_baseline_synthesis | yes | yes |
| b_high_srt_dose_monotonic_decrease | yes | yes |
| c_milstein_matches_gbm_moments | yes | yes |
| d_fus_off_equals_fus_disabled_when_aav_srt_inactive | yes | yes |
| e_all_states_nonnegative_1000_reps | yes | yes |

Clamp events (lower, upper) over 1000 tri-modal realizations, test e:

| state | v2 | v3 |
|---|---|---|
| E_expr | (0, 77) | (0, 77) |
| T4_entry | (9717, 0) | (9717, 0) |
| T4_sys | (108234, 0) | (108234, 0) |
| anti_capsid_cellular | (11813, 2) | (11813, 2) |
| anti_capsid_humoral | (11797, 0) | (11797, 0) |
| bayley_cognitive_composite | (4075, 26897) | (7734, 19337) |
| bayley_motor_composite | (1791, 45727) | (3656, 43638) |
| brain_drug | (994, 0) | (994, 0) |
| inflammation | (1607966, 0) | (1558128, 0) |
| plasma | (621, 0) | (621, 0) |
| quality_of_life | (0, 21) | (0, 19) |
| respiratory | (0, 80133) | (0, 75803) |

## 11. External validation (task9 / task9b, Tay-Sachs, 10 seeds)

### Untreated natural history (730 d)

| day | v2 G_B | v3 G_B | v2 Bayley motor | v3 Bayley motor |
|---|---|---|---|---|
| 0 | 890.0 | 890.0 | 65.0 | 65.0 |
| 5 | 856.3 | 900.0 | 60.3 | 60.3 |
| 10 | 798.7 | 881.7 | 59.0 | 58.9 |
| 20 | 738.1 | 897.3 | 57.8 | 57.5 |
| 30 | 686.8 | 916.7 | 54.1 | 53.2 |
| 50 | 655.6 | 1048.0 | 55.8 | 52.6 |
| 75 | 465.1 | 914.5 | 58.9 | 52.6 |
| 100 | 382.1 | 900.1 | 67.4 | 53.6 |
| 150 | 301.2 | 960.7 | 73.8 | 53.8 |
| 200 | 314.7 | 1322.6 | 80.4 | 56.4 |
| 207 | 291.8 | 1240.7 | 78.8 | 55.7 |
| 300 | 244.6 | 1395.8 | 85.2 | 54.7 |
| 398 | 244.5 | 1899.6 | 79.2 | 51.6 |
| 500 | 221.2 | 1572.5 | 87.0 | 53.8 |
| 600 | 226.5 | 1815.8 | 90.6 | 52.0 |
| 730 | 243.2 | 2566.2 | 95.6 | 59.0 |

v3 untreated mean G_B non-decreasing over all 16 checkpoints to day 730: **no** (v2: no).

### AAV-only and SRT-only arms (G_B mean; % reduction vs own baseline 890; vs matched untreated, same seed/day)

| arm | day | v2 G_B | v2 % vs 890 | v2 % vs matched | v3 G_B | v3 % vs 890 | v3 % vs matched |
|---|---|---|---|---|---|---|---|
| aav_only | day84 | 3.4 | 99.6 | 99.2 | 6.0 | 99.3 | 99.4 |
| aav_only | day168 | 4.4 | 99.5 | 98.3 | 4.5 | 99.5 | 99.4 |
| srt_only | day84 | 438.5 | 50.7 | 2.3 | 927.7 | -4.2 | 1.5 |
| srt_only | day168 | 325.8 | 63.4 | 5.5 | 1183.4 | -33.0 | 3.1 |

Literature anchors (from task9): Eichler 2025 AAV trial CSF GM2 −9 % to −52 % at nadir; GCS-inhibitor SRT in Sandhoff mice brain GM2 120–150 % of untreated (no brain reduction).

## 12. Ten-disease trajectories (seed 42, tri-modal protocol, t_ref days)

| disease | t_ref | v2 max G_B | v2 G_B(t_ref/2) | v2 G_B(t_ref) | v3 max G_B | v3 G_B(t_ref/2) | v3 G_B(t_ref) |
|---|---|---|---|---|---|---|---|
| tay-sachs | 730 | 1151.3 | 3.44 | 36.24 | 1251.8 | 3.50 | 42.40 |
| sandhoff | 730 | 1871.2 | 4.76 | 47.73 | 2010.9 | 4.85 | 56.84 |
| pompe | 300 | 1167.1 | 40.68 | 17.51 | 1353.5 | 128.73 | 18.35 |
| krabbe_infantile | 730 | 1151.3 | 3.44 | 36.24 | 1251.8 | 3.50 | 42.40 |
| gm1_infantile | 575 | 1154.3 | 4.24 | 20.88 | 1271.6 | 4.31 | 23.59 |
| mps1_hurler | 3285 | 1139.6 | 37.59 | 41.75 | 16654.8 | 143.41 | 8979.79 |
| mld_late_infantile | 1825 | 1143.6 | 29.79 | 156.20 | 1222.7 | 43.74 | 904.20 |
| cln2 | 3300 | 1139.6 | 28.64 | 55.28 | 16565.0 | 109.71 | 11931.48 |
| niemann_pick_c | 4380 | 1137.5 | 44.60 | 30.65 | 11812.8 | 431.50 | 186.43 |
| fabry | 16425 | 1119.0 | 8.41 | 21.57 | 2515.7 | 39.46 | 803.47 |

