#!/bin/bash
#SBATCH -J gm2v3_job0
#SBATCH -o /scratch/11502/kartheek_nekkanti/gm2_v3_outputs/logs/job0.%j.out
#SBATCH -e /scratch/11502/kartheek_nekkanti/gm2_v3_outputs/logs/job0.%j.err
#SBATCH -p development
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 128
#SBATCH -t 01:00:00
#SBATCH -A IRI23021
# Step 5 timing test + Step 3 v2 baseline reproduction + Step 2 full tests.
source /home1/11502/kartheek_nekkanti/gm2_outputs/gm2_analysis/v3_rerun/jobs/common.sh
check_v2
stamp "timing test (v3, 1000 runs)"
(cd $OUT/rundir_v3 && python3 timing_test.py)
stamp "Step 3: v2 factorial x4 days (concurrent, as submit_factorial_dt005.slurm does)"
cd $OUT/rundir_v2
for T in 45 90 180 365; do python3 factorial_arms_shapley.py $T > logs/factorial_day${T}.log 2>&1 & done
stamp "Step 2: full v3 test suite (concurrently)"
python3 $REPO/gm2_analysis/v3_rerun/test_gm2_model_v3.py $OUT/test_v3_full.json > $OUT/logs/test_v3_full.log 2>&1 && echo "tests: all passed" || echo "tests: SOME FAILED (see log)"
wait
for T in 45 90 180 365; do echo "=== day $T"; tail -16 logs/factorial_day${T}.log; done
python3 task5_paired_contrasts.py > logs/task5.log 2>&1; tail -30 logs/task5.log
python3 $REPO/gm2_analysis/v3_rerun/compare_v2_baseline.py $OUT/rundir_v2 $OUT/step3_v2_baseline_check.json || echo "STEP 3: DOES NOT REPRODUCE"
tail -30 $OUT/logs/test_v3_full.log
check_v2
stamp done
