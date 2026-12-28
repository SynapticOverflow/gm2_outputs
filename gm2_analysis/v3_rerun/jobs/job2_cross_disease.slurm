#!/bin/bash
#SBATCH -p normal
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 128
#SBATCH -A IRI23021
#SBATCH -J gm2v3_job2
#SBATCH -o /scratch/11502/kartheek_nekkanti/gm2_v3_outputs/logs/job2.%j.out
#SBATCH -e /scratch/11502/kartheek_nekkanti/gm2_v3_outputs/logs/job2.%j.err
#SBATCH -t 03:00:00
# 5d: ten diseases x three scenarios, seed 42, archived per-disease N and t_max.
source /home1/11502/kartheek_nekkanti/gm2_outputs/gm2_analysis/v3_rerun/jobs/common.sh
check_v2; gate
cd $OUT/rundir_v3
stamp "as_documented (sobol_driver_lsd.run_disease, per-disease archived N)"
python3 $REPO/gm2_analysis/v3_rerun/run_lsd_as_documented.py
stamp "task6 equal_width + tier1_promotion"; python3 task6_cross_disease.py
check_v2; stamp done
