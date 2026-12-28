#!/bin/bash
#SBATCH -J sr_c1
#SBATCH -p normal
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 128
#SBATCH -t 02:30:00
#SBATCH -A IRI23021
#SBATCH -o /scratch/11502/kartheek_nekkanti/gm2_m3_outputs/logs/sr_c1.%j.out
#SBATCH -e /scratch/11502/kartheek_nekkanti/gm2_m3_outputs/logs/sr_c1.%j.err
# C1: 10 Saltelli sample-seed replicates (1001-1010), N=256, D=14, SO=True, 3 priors, noise seeds 0-9. ~2.30M evals.
source /home1/11502/kartheek_nekkanti/gm2_outputs/gm2_analysis/sobol_rigor/jobs/header.sh
check_m3; cd $SR
for S in 1001 1002 1003 1004 1005 1006 1007 1008 1009 1010; do stamp "c1 seed $S"; python3 rigor_runs.py c1 $S; done
check_m3; stamp done
