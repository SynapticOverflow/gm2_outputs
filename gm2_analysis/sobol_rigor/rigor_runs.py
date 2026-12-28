"""
rigor_runs.py -- model evaluations for Part C (Sobol rigor). Analysis is in rigor_analyze.py.

Default model M3. Same 14 parameters, ranges (sobol_driver_v2.make_bounds) and three priors
as the main Sobol (task10 run C). Every step saves X and Y (+ per-noise-seed Y) as .npy under
OUT_ROOT/<step>/ and skips work whose Y file already exists (never overwrites).

  c1 SEED [N]  : sample-seed replicate. Saltelli X from SALib sobol.sample(seed=SEED), N=256,
                 calc_second_order=True, tri-modal, Y = mean over noise seeds 0-9 (CRN).
  c3 N         : single noise path (seed 42), calc_second_order=False, sample seed 20260816.
  c4 [N]       : D=16 = 14 real + dummy_1, dummy_2 (U[0,1], never passed to the model);
                 N=256, calc_second_order=True, sample seed 20260816, noise seeds 0-9.
  c7 [N]       : the ORIGINAL run-C X (loaded and checked against a regenerated sample),
                 noise seeds 10-39 (seeds 0-9 are task10 run C's per-seed Y).
  c8 [R]       : Morris, R=50 trajectories, num_levels=4, sample seed 20260816, noise seeds 0-9.
  c9 ARM [N]   : ARM in {untreated, aav_mono}; original run-C X (N=256), noise seeds 0-9.

Usage: python3 rigor_runs.py STEP [ARG] [--out OUT_ROOT]
"""
import os
import sys
import time

import numpy as np
from SALib.sample.sobol import sample as sobol_sample
from SALib.sample import morris as morris_sample

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rigor_common as rc  # noqa: E402
from parallel_eval import evaluate_parallel  # noqa: E402  (rundir copy)

CHUNK = 16


def run_matrix(outdir, tag, arm, names, X, seeds):
    """Evaluate every row of X for every noise seed; save per-seed and mean Y."""
    ypath = os.path.join(outdir, f"Y_{tag}.npy")
    if os.path.exists(ypath):
        print(f"  skip {tag}: {ypath} exists", flush=True)
        return
    t0 = time.time()
    flat = evaluate_parallel(rc.eval_row, [(arm, names, r, s) for r in X for s in seeds],
                             chunksize=CHUNK, label=f"{tag} ")
    Ymat = flat.reshape(X.shape[0], len(seeds))
    if not np.all(np.isfinite(Ymat)):
        raise RuntimeError(f"{tag}: {np.sum(~np.isfinite(Ymat))} non-finite outputs")
    rc.save_new(os.path.join(outdir, f"Yperseed_{tag}.npy"), Ymat)
    rc.save_new(ypath, Ymat.mean(axis=1))
    rc.save_new(os.path.join(outdir, f"meta_{tag}.json"), {
        "tag": tag, "arm": arm, "names": names, "seeds": list(map(int, seeds)),
        "rows": int(X.shape[0]), "n_evals": int(Ymat.size), "elapsed_s": time.time() - t0,
        "slurm_job_id": os.environ.get("SLURM_JOB_ID"), "host": os.uname().nodename,
        "model_sha256": rc.MODEL_SHA["gm2_model_v3_m3.py"]})
    print(f"  {tag}: {Ymat.size} evals in {time.time()-t0:.0f}s", flush=True)


def save_X(outdir, tag, X):
    xp = os.path.join(outdir, f"X_{tag}.npy")
    if os.path.exists(xp):
        if not np.array_equal(np.load(xp), X):
            sys.exit(f"ABORT: regenerated X differs from saved {xp}")
    else:
        rc.save_new(xp, X)


def original_X(prior, N):
    prob = rc.problem_for(prior)
    X = sobol_sample(prob, N=N, calc_second_order=True, seed=rc.ORIG_SAMPLE_SEED)
    if N != rc.N_MAIN:  # smoke tests only
        return prob, X
    saved = np.load(os.path.join(rc.SEEDSENS, f"X_{prior}.npy"))
    if not np.array_equal(saved, X):
        sys.exit(f"ABORT: run-C X for {prior} not reproduced")
    return prob, X


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--out")]
    out_root = rc.OUT_ROOT
    for a in sys.argv[1:]:
        if a.startswith("--out="):
            out_root = a.split("=", 1)[1]
    step = args[0]
    print(f"step={step} args={args[1:]} out={out_root} m3 sha={rc.MODEL_SHA['gm2_model_v3_m3.py'][:16]}",
          flush=True)

    if step == "c1":
        seed = int(args[1]); N = int(args[2]) if len(args) > 2 else rc.N_MAIN
        od = os.path.join(out_root, "c1_replicates")
        for prior in rc.PRIORS:
            prob = rc.problem_for(prior)
            X = sobol_sample(prob, N=N, calc_second_order=True, seed=seed)
            tag = f"s{seed}_{prior}"
            save_X(od, tag, X)
            run_matrix(od, tag, "tri_modal", prob["names"], X, rc.AVG_SEEDS)

    elif step == "c3":
        N = int(args[1])
        od = os.path.join(out_root, "c3_largeN")
        for prior in rc.PRIORS:
            prob = rc.problem_for(prior)
            X = sobol_sample(prob, N=N, calc_second_order=False, seed=rc.ORIG_SAMPLE_SEED)
            tag = f"N{N}_{prior}"
            save_X(od, tag, X)
            run_matrix(od, tag, "tri_modal", prob["names"], X, [42])

    elif step == "c4":
        N = int(args[1]) if len(args) > 1 else rc.N_MAIN
        od = os.path.join(out_root, "c4_dummy")
        for prior in rc.PRIORS:
            prob = rc.problem_for(prior, dummies=True)
            X = sobol_sample(prob, N=N, calc_second_order=True, seed=rc.ORIG_SAMPLE_SEED)
            tag = f"N{N}_{prior}"
            save_X(od, tag, X)
            run_matrix(od, tag, "tri_modal", prob["names"], X, rc.AVG_SEEDS)

    elif step == "c7":
        N = int(args[1]) if len(args) > 1 else rc.N_MAIN
        od = os.path.join(out_root, "c7_noise_seeds")
        for prior in rc.PRIORS:
            prob, X = original_X(prior, N)
            run_matrix(od, f"seeds10-39_{prior}", "tri_modal", prob["names"], X, list(range(10, 40)))

    elif step == "c8":
        R = int(args[1]) if len(args) > 1 else 50
        od = os.path.join(out_root, "c8_morris")
        for prior in rc.PRIORS:
            prob = rc.problem_for(prior)
            X = morris_sample.sample(prob, N=R, num_levels=4, seed=rc.ORIG_SAMPLE_SEED)
            tag = f"r{R}_{prior}"
            save_X(od, tag, X)
            run_matrix(od, tag, "tri_modal", prob["names"], X, rc.AVG_SEEDS)

    elif step == "c9":
        arm = args[1]; N = int(args[2]) if len(args) > 2 else rc.N_MAIN
        assert arm in ("untreated", "aav_mono")
        od = os.path.join(out_root, "c9_arms")
        for prior in rc.PRIORS:
            prob, X = original_X(prior, N)
            run_matrix(od, f"{arm}_{prior}", arm, prob["names"], X, rc.AVG_SEEDS)
    else:
        sys.exit(f"unknown step {step}")


if __name__ == "__main__":
    main()
