#!/bin/bash
#SBATCH -J sr_rest
#SBATCH -p normal
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 128
#SBATCH -t 02:00:00
#SBATCH -A IRI23021
#SBATCH -o /scratch/11502/kartheek_nekkanti/gm2_m3_outputs/logs/sr_rest.%j.out
#SBATCH -e /scratch/11502/kartheek_nekkanti/gm2_m3_outputs/logs/sr_rest.%j.err
# Part B checks (B1 liver, B2 Milstein test, B3 task9 under M3, B6 +-50%) and C3, C4, C7, C8, C9 runs. ~1.7M evals.
source /home1/11502/kartheek_nekkanti/gm2_outputs/gm2_analysis/sobol_rigor/jobs/header.sh
check_m3; cd $SR
stamp b2; python3 test_milstein_m3.py
stamp b1; python3 b_checks.py b1 200
stamp b6; python3 b_checks.py b6 10
stamp b3; mkdir -p $MO/sobol_rigor/b3_task9
GM2_MODEL=gm2_model_v3_m3 GM2_MODEL_DIR=$RD TASK9_OUT=$MO/sobol_rigor/b3_task9/external_benchmark_m3_generated.json \
  python3 $REPO/task_outputs/task9_external_benchmark.py
stamp c8; python3 rigor_runs.py c8 50
stamp c3; python3 rigor_runs.py c3 2048; python3 rigor_runs.py c3 4096
stamp c4; python3 rigor_runs.py c4
stamp c9; python3 rigor_runs.py c9 untreated; python3 rigor_runs.py c9 aav_mono
stamp c7; python3 rigor_runs.py c7
check_m3; stamp done
