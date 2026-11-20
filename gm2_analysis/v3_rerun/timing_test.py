"""Timed 1,000-run test (Step 5 cost check): v3 run_single, tay-sachs default
protocol, dt 0.2, 365 d, seeds 0..999, via parallel_eval.evaluate_parallel.
Usage (from a staged rundir): python3 timing_test.py"""
import json, os, sys, time
sys.path.insert(0, os.getcwd())
from gm2_model_v3 import run_single
from parallel_eval import evaluate_parallel, n_workers_from_env

def f(seed):
    return run_single({}, seed=seed)

if __name__ == "__main__":
    t0 = time.time(); [f(s) for s in range(20)]; serial = (time.time() - t0) / 20
    t0 = time.time(); Y = evaluate_parallel(f, list(range(1000)), label="timing "); wall = time.time() - t0
    nw = n_workers_from_env()
    out = {"n_runs": 1000, "workers": nw, "wall_s": wall, "effective_serial_s_per_run": wall * nw / 1000,
           "single_process_s_per_run_20runs": serial, "Y_mean": float(Y.mean()),
           "host": os.uname().nodename, "slurm_job_id": os.environ.get("SLURM_JOB_ID")}
    json.dump(out, open("data/timing_test.json", "w"), indent=1); print(json.dumps(out, indent=1))
