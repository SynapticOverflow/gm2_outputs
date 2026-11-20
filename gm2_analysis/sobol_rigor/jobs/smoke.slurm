#!/bin/bash
#SBATCH -J sr_smoke
#SBATCH -p development
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 128
#SBATCH -t 00:30:00
#SBATCH -A IRI23021
#SBATCH -o /scratch/11502/kartheek_nekkanti/gm2_m3_outputs/logs/sr_smoke.%j.out
#SBATCH -e /scratch/11502/kartheek_nekkanti/gm2_m3_outputs/logs/sr_smoke.%j.err
# Smoke test of every Sobol-rigor step at tiny sizes; output to sobol_rigor_smoke (not used for results).
source /home1/11502/kartheek_nekkanti/gm2_outputs/gm2_analysis/sobol_rigor/jobs/header.sh
check_m3
O=--out=$MO/sobol_rigor_smoke
cd $SR
stamp c1; python3 rigor_runs.py c1 1001 4 $O
stamp c3; python3 rigor_runs.py c3 8 $O
stamp c4; python3 rigor_runs.py c4 4 $O
stamp c7; python3 rigor_runs.py c7 4 $O
stamp c8; python3 rigor_runs.py c8 2 $O
stamp c9; python3 rigor_runs.py c9 untreated 4 $O; python3 rigor_runs.py c9 aav_mono 4 $O
stamp b1; python3 b_checks.py b1 4 $O
stamp b6; python3 b_checks.py b6 1 $O
stamp b2; python3 test_milstein_m3.py --quick --out=$MO/sobol_rigor_smoke/b2_milstein_quick.json
stamp b3; mkdir -p $MO/sobol_rigor_smoke/b3; GM2_MODEL=gm2_model_v3_m3 GM2_MODEL_DIR=$RD TASK9_OUT=$MO/sobol_rigor_smoke/b3/external_benchmark_m3.json python3 $REPO/task_outputs/task9_external_benchmark.py
check_m3; stamp done
