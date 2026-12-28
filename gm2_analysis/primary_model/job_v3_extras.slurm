#!/bin/bash
#SBATCH -J gm2p3_v3extras
#SBATCH -p normal
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 128
#SBATCH -t 01:00:00
#SBATCH -A IRI23021
#SBATCH -o /scratch/11502/kartheek_nekkanti/gm2_v3_outputs/logs/p3_v3extras.%j.out
#SBATCH -e /scratch/11502/kartheek_nekkanti/gm2_v3_outputs/logs/p3_v3extras.%j.err
# extras_paper.py for the v3 default (M1) in the existing rundir_v3 (reads its data/ and seedsens_N256; writes only to paper_extras).
source /home1/11502/kartheek_nekkanti/gm2_outputs/gm2_analysis/v3_rerun/jobs/common.sh
check_v2
cd $OUT/rundir_v3
python3 $REPO/gm2_analysis/primary_model/extras_paper.py gm2_model_v3 $OUT/paper_extras
check_v2; stamp done
