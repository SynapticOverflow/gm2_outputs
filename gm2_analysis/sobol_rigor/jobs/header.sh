# sourced by the sobol_rigor job scripts
source /home1/11502/kartheek_nekkanti/gm2_outputs/gm2_analysis/v3_rerun/jobs/common.sh
SR=$REPO/gm2_analysis/sobol_rigor
MO=/scratch/11502/kartheek_nekkanti/gm2_m3_outputs
RD=$MO/rundir_m3
check_m3() { check_v2
  sha256sum $RD/gm2_model_v3_m3.py | grep -q "^81c2ce15c561e086" || { echo "ABORT: m3 hash"; exit 2; }
  sha256sum $RD/gm2_model_v3.py | grep -q "^d4e571684faf0568" || { echo "ABORT: v3 hash"; exit 2; }
  echo "model hashes OK"; }
