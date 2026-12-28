#!/bin/bash
#SBATCH -J sr_smoke2
#SBATCH -p development
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 128
#SBATCH -t 00:20:00
#SBATCH -A IRI23021
#SBATCH -o /scratch/11502/kartheek_nekkanti/gm2_m3_outputs/logs/sr_smoke2.%j.out
#SBATCH -e /scratch/11502/kartheek_nekkanti/gm2_m3_outputs/logs/sr_smoke2.%j.err
# Smoke test of every Sobol-rigor step at tiny sizes; output to sobol_rigor_smoke (not used for results).
source /home1/11502/kartheek_nekkanti/gm2_outputs/gm2_analysis/sobol_rigor/jobs/header.sh
check_m3
O=--out=$MO/sobol_rigor_smoke
cd $SR
stamp b2; python3 test_milstein_m3.py --quick --out=$MO/sobol_rigor_smoke/b2_milstein_quick2.json
stamp b3; mkdir -p $MO/sobol_rigor_smoke/b3; GM2_MODEL=gm2_model_v3_m3 GM2_MODEL_DIR=$RD TASK9_OUT=$MO/sobol_rigor_smoke/b3/v2_external_benchmark_m3.json python3 $REPO/task_outputs/task9_external_benchmark.py
check_m3; stamp done
