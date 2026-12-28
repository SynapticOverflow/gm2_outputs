#!/bin/bash
#SBATCH -J gm2_tests
#SBATCH -p development
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 128
#SBATCH -t 01:00:00
#SBATCH -A IRI23021
#SBATCH -o /scratch/11502/kartheek_nekkanti/gm2_m3_outputs/logs/gm2_tests.%j.out
#SBATCH -e /scratch/11502/kartheek_nekkanti/gm2_m3_outputs/logs/gm2_tests.%j.err
# Prompt #5 Task 3: full test suite, once, at the end. Estimate < 0.3 node-h.
source /home1/11502/kartheek_nekkanti/gm2_outputs/gm2_analysis/sobol_rigor/jobs/header.sh
check_m3; cd $REPO
T=$MO/tests_${SLURM_JOB_ID}; mkdir -p $T
stamp pytest
python3 -m pytest -v -p no:cacheprovider --junitxml=$T/pytest_junit.xml \
  gm2_analysis/tests/test_release_suite.py gm2_analysis/rebound_cause/test_m3_counterfactual.py \
  gm2_analysis/sobol_rigor/test_milstein_m3.py 2>&1 | tee $T/pytest.log
stamp v3_suite
python3 gm2_analysis/v3_rerun/test_gm2_model_v3.py $T/test_gm2_model_v3_full.json 2>&1 | tail -30 | tee $T/test_gm2_model_v3.log
check_m3; stamp done
