#!/bin/bash
#SBATCH -J gm2v3_varsweep
#SBATCH -p normal
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 128
#SBATCH -t 02:30:00
#SBATCH -A IRI23021
#SBATCH -o /scratch/11502/kartheek_nekkanti/gm2_v3_outputs/logs/varsweep.%j.out
#SBATCH -e /scratch/11502/kartheek_nekkanti/gm2_v3_outputs/logs/varsweep.%j.err
# Pre-specified variability sweep (PRESPEC.md): 6 noise variants x (8-arm factorial 200 seeds + Sobol run C x3 scenarios).
source /home1/11502/kartheek_nekkanti/gm2_outputs/gm2_analysis/v3_rerun/jobs/common.sh
SW=$REPO/gm2_analysis/v3_rerun/variability_sweep
VO=$OUT/variability_sweep
mkdir -p $VO
check_v2
sha256sum $SW/PRESPEC.md $SW/*.py | tee $VO/sha256_at_start.txt
stamp "equivalence test"
python3 $SW/test_equivalence.py $VO/test_equivalence.json > $VO/test_equivalence.log 2>&1 || { echo "ABORT: equivalence test failed"; tail $VO/test_equivalence.log; exit 3; }
for V in M1 M2 M3 L1 L2 L3; do
  stamp "variant $V"; python3 $SW/run_variant.py $V $VO 2>&1 | grep -v "evals, .*ETA" 
done
stamp "analysis"; python3 $SW/analyze.py $VO
sha256sum $SW/PRESPEC.md $SW/*.py | diff - $VO/sha256_at_start.txt && echo "sources unchanged during run"
check_v2; stamp done
