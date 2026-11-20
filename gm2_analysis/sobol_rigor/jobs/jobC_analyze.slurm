#!/bin/bash
#SBATCH -J sr_analyze
#SBATCH -p development
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 128
#SBATCH -t 00:30:00
#SBATCH -A IRI23021
#SBATCH -o /scratch/11502/kartheek_nekkanti/gm2_m3_outputs/logs/sr_analyze.%j.out
#SBATCH -e /scratch/11502/kartheek_nekkanti/gm2_m3_outputs/logs/sr_analyze.%j.err
# Analysis of all Sobol-rigor outputs (no model runs except none); writes $MO/sobol_rigor/analysis/*.csv|json
source /home1/11502/kartheek_nekkanti/gm2_outputs/gm2_analysis/sobol_rigor/jobs/header.sh
check_m3; cd $SR
stamp analyze; RIGOR_AN=${RIGOR_AN:-$MO/sobol_rigor/analysis} python3 rigor_analyze.py
stamp done
