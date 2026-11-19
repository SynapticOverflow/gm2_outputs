#!/bin/bash
#SBATCH -J gm2p3_step1
#SBATCH -p development
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 128
#SBATCH -t 00:20:00
#SBATCH -A IRI23021
#SBATCH -o /scratch/11502/kartheek_nekkanti/gm2_v3_outputs/logs/p3_step1.%j.out
#SBATCH -e /scratch/11502/kartheek_nekkanti/gm2_v3_outputs/logs/p3_step1.%j.err
# Step 1: untreated paths for the six noise variants (200 sweep seeds; and 1000 seeds as an extra check).
source /home1/11502/kartheek_nekkanti/gm2_outputs/gm2_analysis/v3_rerun/jobs/common.sh
check_v2
D=$REPO/gm2_analysis/primary_model
stamp "200 seeds"; python3 $D/step1_untreated_paths.py $OUT/primary_select 200
stamp "1000 seeds (extra)"; python3 $D/step1_untreated_paths.py $OUT/primary_select 1000
check_v2; stamp done
