# sourced by every v3-rerun job script
set -euo pipefail
REPO=/home1/11502/kartheek_nekkanti/gm2_outputs
OUT=/scratch/11502/kartheek_nekkanti/gm2_v3_outputs
V2PFX=6693427fa909a0a9
check_v2() {  # archived model (repo) and the staged copies must be unchanged
  for f in $REPO/gm2_analysis/gm2_model_v2.py $OUT/rundir_v2/gm2_model_v2.py $OUT/rundir_v3/gm2_model_v2.py; do
    sha256sum "$f"; sha256sum "$f" | grep -q "^$V2PFX" || { echo "ABORT: $f hash mismatch"; exit 2; }
  done
  sha256sum $REPO/gm2_analysis/gm2_model_v3.py $OUT/rundir_v3/gm2_model_v3.py
}
stamp() { echo "[$(date -u +%FT%TZ)] $*"; }
echo "host=$(hostname) job=${SLURM_JOB_ID:-none} name=${SLURM_JOB_NAME:-none} cpus=${SLURM_CPUS_ON_NODE:-?}"
python3 -c "import numpy,scipy,pandas,sys;from importlib.metadata import version as v;print('python',sys.version.split()[0],'numpy',numpy.__version__,'scipy',scipy.__version__,'pandas',pandas.__version__,'SALib',v('SALib'))"
gate() {  # jobs 1-3: stop unless Step 3 reproduced the archive and the timing test is in budget
  python3 - <<'PY' || { echo "ABORT: gate failed (Step 3 not reproduced or timing out of budget)"; exit 4; }
import json, sys
s3 = json.load(open("/scratch/11502/kartheek_nekkanti/gm2_v3_outputs/step3_v2_baseline_check.json"))
t = json.load(open("/scratch/11502/kartheek_nekkanti/gm2_v3_outputs/rundir_v3/data/timing_test.json"))
print("gate: step3 reproduces_archive =", s3["reproduces_archive"], "| effective serial s/run =", round(t["effective_serial_s_per_run"], 3))
tv = json.load(open("/scratch/11502/kartheek_nekkanti/gm2_v3_outputs/test_v3_full.json"))["results"]
print("gate: v3 tests passed:", {k: v["passed"] for k, v in tv.items()})
sys.exit(0 if s3["reproduces_archive"] and t["effective_serial_s_per_run"] < 0.55 and all(v["passed"] for v in tv.values()) else 1)
PY
}
