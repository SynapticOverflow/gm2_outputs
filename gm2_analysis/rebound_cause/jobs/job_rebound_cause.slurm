#!/bin/bash
#SBATCH -J rebound_cause
#SBATCH -p development
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 128
#SBATCH -t 00:20:00
#SBATCH -A IRI23021
#SBATCH -o /scratch/11502/kartheek_nekkanti/gm2_m3_outputs/logs/rebound_cause.%j.out
#SBATCH -e /scratch/11502/kartheek_nekkanti/gm2_m3_outputs/logs/rebound_cause.%j.err
# Prompt #5 Task 1: rebound-cause test, 7 arms x 50 seeds x 730 d + 50 reference runs. Estimate < 0.02 node-h.
source /home1/11502/kartheek_nekkanti/gm2_outputs/gm2_analysis/sobol_rigor/jobs/header.sh
check_m3; cd $REPO/gm2_analysis/rebound_cause
stamp rebound_cause; RC_OUT=$MO/sobol_rigor/rebound_cause python3 run_rebound_cause.py
check_m3; stamp done
