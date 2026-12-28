#!/bin/bash
#SBATCH -J gm2_fact_dt005
#SBATCH -o logs/factorial_dt005_%j.out
#SBATCH -e logs/factorial_dt005_%j.err
#SBATCH -p normal
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 128
#SBATCH -A IRI23021
#SBATCH -t 02:00:00

cd "$SLURM_SUBMIT_DIR"
set -euo pipefail
START=$(date -u +%Y-%m-%dT%H:%M:%SZ)
H0=$(sha256sum gm2_model_v2.py | cut -d" " -f1); echo "gm2_model_v2.py sha256 before: $H0"
O=data/refined_dt0.05
# Task 1: the four tmax runs are independent processes; run them concurrently
for T in 45 90 180 365; do python3 factorial_arms_shapley_dt005.py $T > logs/factorial_dt005_day${T}_${SLURM_JOB_ID}.log 2>&1 & done
wait
for T in 45 90 180 365; do echo "=== day $T"; cat logs/factorial_dt005_day${T}_${SLURM_JOB_ID}.log; done
# Task 2
python3 task5_paired_contrasts_dt005.py
H1=$(sha256sum gm2_model_v2.py | cut -d" " -f1); echo "gm2_model_v2.py sha256 after:  $H1"
python3 add_run_meta_dt005.py --task factorial_arms_shapley_dt005 --dt 0.05 --seeds "0-199 (range(200)), matched across all 8 arms" --hash-before $H0 --hash-after $H1 --job-start-utc $START $O/factorial_arms_shapley_dt0.05_day45.json $O/factorial_arms_shapley_dt0.05_day90.json $O/factorial_arms_shapley_dt0.05_day180.json $O/factorial_arms_shapley_dt0.05.json
python3 add_run_meta_dt005.py --task task5_paired_contrasts_dt005 --dt 0.05 --seeds "SDE seeds 0-199 (from inputs); bootstrap B=1000, numpy default_rng(42)" --hash-before $H0 --hash-after $H1 --job-start-utc $START $O/paired_contrasts_dt0.05.json $O/shapley_with_ci_dt0.05.json
