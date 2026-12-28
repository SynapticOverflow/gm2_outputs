"""
add_run_meta_dt005.py

Adds a provenance block to run_meta in the NEW dt=0.05 outputs under
data/refined_dt0.05/ (the *_dt005.py driver copies are kept as exact
copies of the originals apart from DT / file names, so run_meta
provenance is attached here instead of being added to the copies).
Never touches anything outside data/refined_dt0.05/. Existing run_meta
keys are never overwritten; a conflicting value is a hard error.

usage: add_run_meta_dt005.py --task NAME --dt 0.05 --seeds TEXT --hash-before H --hash-after H FILE...
"""
import argparse, hashlib, json, os, sys
from datetime import datetime, timezone
import importlib.metadata as md
import numpy, scipy

ap = argparse.ArgumentParser()
ap.add_argument("--task", required=True)
ap.add_argument("--dt", type=float, required=True)
ap.add_argument("--seeds", required=True)
ap.add_argument("--hash-before", required=True)
ap.add_argument("--hash-after", required=True)
ap.add_argument("--job-start-utc", default=None)
ap.add_argument("files", nargs="+")
a = ap.parse_args()

HERE = os.path.dirname(os.path.abspath(__file__))
OUTDIR = os.path.realpath(os.path.join(HERE, "data/refined_dt0.05"))
cur = hashlib.sha256(open(os.path.join(HERE, "gm2_model_v2.py"), "rb").read()).hexdigest()
if not (a.hash_before == a.hash_after == cur) or not cur.startswith("6693427fa909a0a9"):
    sys.exit(f"MODEL HASH MISMATCH before={a.hash_before} after={a.hash_after} now={cur}")

for path in a.files:
    rp = os.path.realpath(path)
    if os.path.dirname(rp) != OUTDIR:
        sys.exit(f"refusing to touch file outside {OUTDIR}: {rp}")
    if os.path.getsize(rp) == 0:
        sys.exit(f"EMPTY output: {rp}")
    d = json.load(open(rp))
    file_dt = d.get("dt", d.get("run_meta", {}).get("dt"))
    if file_dt is not None and float(file_dt) != a.dt:
        sys.exit(f"dt mismatch in {rp}: file says {file_dt}, expected {a.dt}")
    meta = d.setdefault("run_meta", {})
    add = {
        "dt": a.dt,
        "seeds": a.seeds,
        "model_file": "gm2_model_v2.py",
        "model_sha256": cur,
        "model_sha256_before_job": a.hash_before,
        "model_sha256_after_job": a.hash_after,
        "numpy_version": numpy.__version__,
        "scipy_version": scipy.__version__,
        "salib_version": md.version("SALib"),
        "pandas_version": md.version("pandas"),
        "python": sys.version.split()[0],
        "slurm_job_id": os.environ.get("SLURM_JOB_ID"),
        "job_start_utc": a.job_start_utc,
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "provenance_task": a.task,
    }
    for k, v in add.items():
        if k in meta and meta[k] != v:
            if k == "timestamp_utc":       # keep the driver's own timestamp, record ours separately
                meta["provenance_timestamp_utc"] = v
                continue
            sys.exit(f"run_meta conflict in {rp}: {k}={meta[k]!r} vs {v!r}")
        meta[k] = v
    with open(rp, "w") as f:
        json.dump(d, f, indent=2)
    print(f"run_meta added: {rp}")
