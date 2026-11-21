#!/bin/bash
#SBATCH -J sr_rebound
#SBATCH -p development
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 128
#SBATCH -t 00:20:00
#SBATCH -A IRI23021
#SBATCH -o /scratch/11502/kartheek_nekkanti/gm2_m3_outputs/logs/sr_rebound.%j.out
#SBATCH -e /scratch/11502/kartheek_nekkanti/gm2_m3_outputs/logs/sr_rebound.%j.err
# D2 follow-up: rebound-cause counterfactual (200 runs x 730 d). Estimate < 0.01 node-h.
source /home1/11502/kartheek_nekkanti/gm2_outputs/gm2_analysis/sobol_rigor/jobs/header.sh
check_m3; cd $SR
stamp part4; P4_OUT=$MO/sobol_rigor/part4_rebound python3 part4_rebound.py
check_m3; stamp done
