#!/bin/bash
#SBATCH -p normal
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 128
#SBATCH -A IRI23021
#SBATCH -J gm2v3_job3
#SBATCH -o /scratch/11502/kartheek_nekkanti/gm2_v3_outputs/logs/job3.%j.out
#SBATCH -e /scratch/11502/kartheek_nekkanti/gm2_v3_outputs/logs/job3.%j.err
#SBATCH -t 02:00:00
# 5f factorial + Shapley/contrasts, 5g dt refinement, 5h acoustic k1/k2 + gain mapping,
# 5e redesigned saturation sweep (v3 and v2), 5i trajectories, 5j verification + external benchmarks.
source /home1/11502/kartheek_nekkanti/gm2_outputs/gm2_analysis/v3_rerun/jobs/common.sh
check_v2; gate
cd $OUT/rundir_v3
stamp "serial drivers in background: factorial (dt .2 and .05) x4 days, acoustic k1/k2"
for T in 45 90 180 365; do
  python3 factorial_arms_shapley.py $T > logs/factorial_day${T}.log 2>&1 &
  python3 factorial_arms_shapley_dt005.py $T > logs/factorial_dt005_day${T}.log 2>&1 &
done
python3 run_acoustic_fus_analysis.py > logs/acoustic.log 2>&1 &
export SLURM_CPUS_ON_NODE=118   # leave cores for the 9 serial drivers above
stamp "diag dt ladder (0.2..0.0125) + fixed-matrix Sobol dt .2 vs .05"; python3 diag_dt_convergence_dt005.py
stamp "saturation sweep v3"; python3 task3v3_saturation_sweep.py v3
stamp "saturation sweep v2 (same grids)"; python3 task3v3_saturation_sweep.py v2
stamp "verification tests"; python3 verification_tests.py
stamp "external benchmark"; python3 task9_external_benchmark.py; python3 task9b_matched_benchmark.py
stamp "trajectories"; python3 trajectory_driver.py
stamp "fus gain mapping (model-independent; rerun to confirm)"; python3 derive_fus_gain_mapping.py
stamp "waiting for serial drivers"; wait
for T in 45 90 180 365; do echo "=== day $T"; tail -14 logs/factorial_day${T}.log; done
python3 task5_paired_contrasts.py; python3 task5_paired_contrasts_dt005.py
tail -40 logs/acoustic.log
check_v2; stamp done
