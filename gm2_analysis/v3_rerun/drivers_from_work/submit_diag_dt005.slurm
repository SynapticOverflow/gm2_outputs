#!/bin/bash
#SBATCH -J gm2_diag_dt005
#SBATCH -o logs/diag_dt005_%j.out
#SBATCH -e logs/diag_dt005_%j.err
#SBATCH -p normal
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 128
#SBATCH -A IRI23021
#SBATCH -t 01:00:00

cd "$SLURM_SUBMIT_DIR"
set -euo pipefail
START=$(date -u +%Y-%m-%dT%H:%M:%SZ)
H0=$(sha256sum gm2_model_v2.py | cut -d" " -f1); echo "gm2_model_v2.py sha256 before: $H0"
O=data/refined_dt0.05
python3 diag_dt_convergence_dt005.py
H1=$(sha256sum gm2_model_v2.py | cut -d" " -f1); echo "gm2_model_v2.py sha256 after:  $H1"
python3 - "$H0" "$H1" "$START" <<'PY'
import sys,json,numpy,scipy,os
from datetime import datetime,timezone
for f in ["data/refined_dt0.05/diagnostic_dt_convergence_ensemble.json","data/refined_dt0.05/diagnostic_sobol_fixed_matrix_dt0.2_vs_dt0.05.json"]:
    d=json.load(open(f)); d["run_meta"].update(model_sha256_before_job=sys.argv[1],model_sha256_after_job=sys.argv[2],job_start_utc=sys.argv[3],
      numpy_version=numpy.__version__,scipy_version=scipy.__version__,slurm_job_id=os.environ.get("SLURM_JOB_ID"),
      timestamp_utc=datetime.now(timezone.utc).isoformat(),note="EXTRA diagnostic, not a requested task")
    assert sys.argv[1]==sys.argv[2]; json.dump(d,open(f,"w"),indent=2); print("run_meta added:",f)
PY
