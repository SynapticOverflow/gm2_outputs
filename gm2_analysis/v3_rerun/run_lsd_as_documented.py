"""
run_lsd_as_documented.py

Cross-disease as_documented leg (data/sobol_lsd_<disease>.json) for all ten
diseases, each at the N used for its archived file (n_evals/16, read from
gm2_analysis/sobol_outputs/sobol_lsd_<disease>.json -- the same values as the
archived submit_lsd_<disease>.slurm scripts: `python3 sobol_driver_lsd.py N 0.2 disease`).

sobol_driver_lsd.run_disease() is used UNCHANGED; only its serial
evaluate_batch is replaced by a parallel one that makes the identical per-row
run_single call (same pattern task1_full14.py uses for sobol_driver_v2). Each
row uses the fixed seed 42, so parallelizing changes nothing but wall-clock.
task6_cross_disease.py then reads N/tmax back from these files for the other
two scenarios, exactly as it did for v2.

Usage (from a staged rundir): python3 run_lsd_as_documented.py [disease,...]
"""
import json
import os
import sys

HERE = os.getcwd()
sys.path.insert(0, HERE)
ARCHIVED = "/home1/11502/kartheek_nekkanti/gm2_outputs/gm2_analysis/sobol_outputs"

import sobol_driver_lsd as sdl  # noqa: E402
from parallel_eval import evaluate_parallel  # noqa: E402

_ACCEPTED = set(sdl.make_base_params("tay-sachs").keys())


def _row(args):
    row, disease, tmax_days = args
    overrides = dict(zip(sdl.PARAM_NAMES, row))
    dose_total = overrides.pop("t4_dose_total")
    base = sdl.get_disease_baseline(disease)
    base.update(overrides)
    overrides_full = {k: v for k, v in base.items() if k in _ACCEPTED}
    return sdl.run_single(overrides_full, dt=0.2, tmax_days=tmax_days, seed=42, t4_dose_total=dose_total,
                          t4_admin_day=min(30.0, 0.1 * tmax_days))


def parallel_evaluate_batch(X, disease, tmax_days, seed=42, dt=0.2):
    assert seed == 42 and dt == 0.2
    return evaluate_parallel(_row, [(r, disease, tmax_days) for r in X], label=f"  [{disease}] ")


if __name__ == "__main__":
    sdl.evaluate_batch = parallel_evaluate_batch
    diseases = sys.argv[1].split(",") if len(sys.argv) > 1 else sdl.DISEASES
    for disease in diseases:
        arch = json.load(open(os.path.join(ARCHIVED, f"sobol_lsd_{disease}.json")))
        N = arch["n_evals"] // (len(sdl.PARAM_NAMES) + 2)
        assert N * (len(sdl.PARAM_NAMES) + 2) == arch["n_evals"]
        assert abs(sdl.eval_day_for(disease) - arch["tmax_days"]) < 1e-9
        result = sdl.run_disease(disease, N=N, dt=0.2)
        with open(os.path.join(HERE, f"data/sobol_lsd_{disease}.json"), "w") as f:
            json.dump(result, f, indent=2)
        top = sorted(zip(result["names"], result["ST"]), key=lambda t: -t[1])[:3]
        print(f"[{disease}] N={N} written; top-3 ST: " + ", ".join(f"{n}={v:.3f}" for n, v in top), flush=True)
    print("Done.")
