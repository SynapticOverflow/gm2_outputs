#!/bin/bash
#SBATCH -p normal
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 128
#SBATCH -A IRI23021
#SBATCH -J gm2v3_job1
#SBATCH -o /scratch/11502/kartheek_nekkanti/gm2_v3_outputs/logs/job1.%j.out
#SBATCH -e /scratch/11502/kartheek_nekkanti/gm2_v3_outputs/logs/job1.%j.err
#SBATCH -t 02:00:00
# 5b/5c: task10 A (fixed seeds 42,7,101,2024,31337,90210) + B (per-row) + C (mean of seeds 0-9),
#        N=256, D=14, 7680 rows/scenario, sample seed 20260816, 3 scenarios.
# 5a:    convergence grids, N=64..1024, seed 42, calc_second_order False then True.
source /home1/11502/kartheek_nekkanti/gm2_outputs/gm2_analysis/v3_rerun/jobs/common.sh
check_v2; gate
cd $OUT/rundir_v3
stamp "task10 all"; python3 task10_seed_sensitivity.py all 256 seedsens_N256
stamp "task2 convergence (calc_second_order=False)"; python3 task2_convergence_grid.py
stamp "task2c convergence (calc_second_order=True)"; python3 task2c_convergence_grid_second_order_true.py
check_v2; stamp done
