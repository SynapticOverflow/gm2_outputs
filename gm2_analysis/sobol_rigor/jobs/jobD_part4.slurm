#!/bin/bash
#SBATCH -J sr_part4
#SBATCH -p development
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 128
#SBATCH -t 01:00:00
#SBATCH -A IRI23021
#SBATCH -o /scratch/11502/kartheek_nekkanti/gm2_m3_outputs/logs/sr_part4.%j.out
#SBATCH -e /scratch/11502/kartheek_nekkanti/gm2_m3_outputs/logs/sr_part4.%j.err
# Prompt #4 gap-fill (C2 rank 1-6, C6 S2 artifact) + Part D1/D2. Estimate < 0.5 node-h.
source /home1/11502/kartheek_nekkanti/gm2_outputs/gm2_analysis/sobol_rigor/jobs/header.sh
check_m3; cd $SR
stamp part4; P4_OUT=$MO/sobol_rigor/part4 python3 part4_gapfill.py s2 rank6 d1 d2
check_m3; stamp done
