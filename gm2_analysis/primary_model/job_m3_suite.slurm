#!/bin/bash
#SBATCH -J gm2p3_m3suite
#SBATCH -p normal
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 128
#SBATCH -t 03:00:00
#SBATCH -A IRI23021
#SBATCH -o /scratch/11502/kartheek_nekkanti/gm2_m3_outputs/logs/m3suite.%j.out
#SBATCH -e /scratch/11502/kartheek_nekkanti/gm2_m3_outputs/logs/m3suite.%j.err
# Full v3 suite (jobs 0 timing/verification, 1, 2, 3 of v3_rerun) re-run under the Step-1 primary model M3,
# identical drivers/configs/seeds (staged by stage_rundir_primary.py), Krabbe dropped from the cross-disease Sobol,
# plus extras_paper.py. Output: $SCRATCH/gm2_m3_outputs/{rundir_m3,paper_extras}.
source /home1/11502/kartheek_nekkanti/gm2_outputs/gm2_analysis/v3_rerun/jobs/common.sh
P=$REPO/gm2_analysis/primary_model
MO=/scratch/11502/kartheek_nekkanti/gm2_m3_outputs
RD=$MO/rundir_m3
NINE=tay-sachs,sandhoff,pompe,gm1_infantile,mps1_hurler,mld_late_infantile,cln2,niemann_pick_c,fabry
check_m3() { check_v2; sha256sum $REPO/gm2_analysis/gm2_model_v3_m3.py $RD/gm2_model_v3_m3.py $RD/gm2_model_v3_m3_acoustic_fus.py
  sha256sum $RD/gm2_model_v3_m3.py | grep -q "^81c2ce15c561e086" || { echo "ABORT: m3 hash"; exit 2; }
  sha256sum $REPO/gm2_analysis/gm2_model_v3.py | grep -q "^d4e571684faf0568" || { echo "ABORT: v3 hash"; exit 2; }; }
check_m3
cd $RD
python3 -c "import gm2_model_v3_m3 as m; p=m.make_base_params('tay-sachs'); assert p['sigma_g']==0.01 and p['gm2_loss_brain']==0 and p['gm2_loss_liver']==0; print('m3 params OK')"
stamp "timing test"; python3 timing_test.py | tail -4
stamp "serial drivers in background: factorial (dt .2 and .05) x4 days, acoustic k1/k2"
for T in 45 90 180 365; do
  python3 factorial_arms_shapley.py $T > logs/factorial_day${T}.log 2>&1 &
  python3 factorial_arms_shapley_dt005.py $T > logs/factorial_dt005_day${T}.log 2>&1 &
done
python3 run_acoustic_fus_analysis.py > logs/acoustic.log 2>&1 &
export SLURM_CPUS_ON_NODE=118
stamp "diag dt ladder"; python3 diag_dt_convergence_dt005.py
stamp "saturation sweep (redesigned, M3)"; python3 task3v3_saturation_sweep.py v3
stamp "verification tests"; python3 verification_tests.py
stamp "external benchmark"; python3 task9_external_benchmark.py; python3 task9b_matched_benchmark.py
stamp "trajectories"; python3 trajectory_driver.py
stamp "fus gain mapping"; python3 derive_fus_gain_mapping.py
stamp "waiting for serial drivers"; wait
export SLURM_CPUS_ON_NODE=128
for T in 45 90 180 365; do echo "=== day $T"; tail -14 logs/factorial_day${T}.log; done
python3 task5_paired_contrasts.py; python3 task5_paired_contrasts_dt005.py
tail -40 logs/acoustic.log
stamp "check: M3 factorial vs variability-sweep M3 (exact-Milstein wrapper)"
python3 - <<'PY'
import json, numpy as np
a = json.load(open("data/factorial_arms_shapley.json"))
b = json.load(open("/scratch/11502/kartheek_nekkanti/gm2_v3_outputs/variability_sweep/factorial_M3.json"))
d = max(float(np.max(np.abs(np.array(x["raw_burden"]) - np.array([y for y in b["arms"] if (y["SRT"],y["AAV"],y["FUS"])==(x["SRT"],x["AAV"],x["FUS"])][0]["gm2_brain"])))) for x in a["arms"])
json.dump({"max_abs_diff_d365_brain_all_arms": d}, open("data/check_vs_sweep_M3.json", "w"))
print("max |primary M3 - sweep M3| day-365 brain over 1600 runs:", d)
PY
stamp "task10 all (A fixed seeds, B per-row, C seeds 0-9)"; python3 task10_seed_sensitivity.py all 256 seedsens_N256
stamp "task2 convergence"; python3 task2_convergence_grid.py
stamp "task2c convergence"; python3 task2c_convergence_grid_second_order_true.py
stamp "cross-disease as_documented (nine diseases, Krabbe dropped)"; python3 $REPO/gm2_analysis/v3_rerun/run_lsd_as_documented.py $NINE
stamp "task6 equal_width + tier1_promotion (nine)"; python3 task6_cross_disease.py $NINE
stamp "extras"; python3 $P/extras_paper.py gm2_model_v3_m3 $MO/paper_extras
check_m3; stamp done
