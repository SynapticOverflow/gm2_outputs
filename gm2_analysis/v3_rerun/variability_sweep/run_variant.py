"""
run_variant.py VARIANT OUTDIR -- one variability-sweep variant (see PRESPEC.md).

  1. 8-arm factorial, seeds 0-199, day 365, dt 0.2. Saves brain and liver GM2 per seed and arm.
  2. 14-parameter Sobol, run C (each row = mean over seeds 0-9), N=256, three scenarios, on the
     same X as the v3 seedsens_N256 run (asserted against the saved X_*.npy).
Needs the staged rundir_v3 on sys.path for sobol_driver_v2 / parallel_eval (set RUNDIR_V3).
"""
import hashlib, itertools, json, os, sys, time
import multiprocessing as mp
from datetime import datetime, timezone
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
RUNDIR_V3 = os.environ.get("RUNDIR_V3", "/scratch/11502/kartheek_nekkanti/gm2_v3_outputs/rundir_v3")
sys.path.insert(0, HERE)
sys.path.insert(0, RUNDIR_V3)

from SALib.analyze.sobol import analyze as sobol_analyze
from SALib.sample.sobol import sample as sobol_sample
import gm2_model_v3 as v3
import gm2_model_v3_noise as nz
import sobol_driver_v2 as sdv2
from parallel_eval import evaluate_parallel, n_workers_from_env



def sha(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


V3_SHA = sha(v3.__file__)
if not V3_SHA.startswith("d4e571684faf0568"):
    sys.exit(f"ABORT: gm2_model_v3 sha {V3_SHA}")
META = {"v3_model_file": v3.__file__, "v3_model_sha256": V3_SHA,
        "noise_module_sha256": sha(nz.__file__), "prespec_sha256": sha(os.path.join(HERE, "PRESPEC.md")),
        "driver_sha256": sha(__file__), "dt": 0.2, "tmax_days": 365.0}

N_SEEDS = 200
ARMS = list(itertools.product([0, 1], repeat=3))  # (SRT, AAV, FUS)
SCENARIOS = ["as_documented", "equal_width", "tier1_promotion"]
N_SOBOL, SAMPLE_SEED, BOOT_B, BOOT_SEED = 256, 20260816, 1000, 8162026
AVG_SEEDS = list(range(10))
V3_SEEDSENS = "/scratch/11502/kartheek_nekkanti/gm2_v3_outputs/rundir_v3/seedsens_N256"

VARIANT = None


def _fact(args):
    srt, aav, fus, seed = args
    x = nz.run_final(VARIANT, seed, srt=bool(srt), aav=bool(aav), fus=bool(fus))
    return float(x[6]), float(x[7])


def _sobol(args):
    row, seed = args
    ov = dict(zip(sdv2.PARAM_NAMES, row))
    dose = ov.pop("t4_dose_total")
    return float(nz.run_final(VARIANT, int(seed), overrides=ov, t4_dose_total=dose)[6])


def main():
    global VARIANT
    VARIANT, outdir = sys.argv[1], os.path.abspath(sys.argv[2])
    assert VARIANT in nz.VARIANTS
    os.makedirs(outdir, exist_ok=True)
    nw = n_workers_from_env()
    meta = dict(META, variant=VARIANT, variant_spec=nz.VARIANTS[VARIANT], n_workers=nw,
                slurm_job_id=os.environ.get("SLURM_JOB_ID"), host=os.uname().nodename,
                timestamp_utc=datetime.now(timezone.utc).isoformat())
    print(json.dumps(meta), flush=True)

    # 1. factorial
    t0 = time.time()
    rows = [(s, a, f, seed) for (s, a, f) in ARMS for seed in range(N_SEEDS)]
    with mp.Pool(nw) as pool:
        Z = np.array(pool.map(_fact, rows, chunksize=4))  # (n_rows, 2): G_B, G_L
    fact = {"meta": meta, "n_seeds": N_SEEDS, "arms": []}
    for k, (s, a, f) in enumerate(ARMS):
        z = Z[k * N_SEEDS:(k + 1) * N_SEEDS]
        fact["arms"].append({"SRT": s, "AAV": a, "FUS": f, "gm2_brain": z[:, 0].tolist(), "gm2_liver": z[:, 1].tolist()})
    fact["elapsed_s"] = time.time() - t0
    if VARIANT.startswith("L"):
        fact["patient_multipliers"] = [nz.patient_multiplier(s, nz.VARIANTS[VARIANT]["cv"]) for s in range(N_SEEDS)]
    json.dump(fact, open(os.path.join(outdir, f"factorial_{VARIANT}.json"), "w"))
    u = Z[:N_SEEDS, 0]
    print(f"{VARIANT} untreated d365: mean {u.mean():.1f} median {np.median(u):.1f} sd {u.std(ddof=1):.1f} "
          f">890 {np.mean(u > 890):.3f}  ({fact['elapsed_s']:.0f}s)", flush=True)

    # 2. Sobol run C
    for sc in SCENARIOS:
        problem = {"num_vars": len(sdv2.PARAM_NAMES), "names": sdv2.PARAM_NAMES, "bounds": sdv2.make_bounds(sc)}
        X = sobol_sample(problem, N=N_SOBOL, calc_second_order=True, seed=SAMPLE_SEED)
        if not np.array_equal(X, np.load(os.path.join(V3_SEEDSENS, f"X_{sc}.npy"))):
            sys.exit(f"ABORT: X for {sc} differs from v3 seedsens X")
        t0 = time.time()
        flat = evaluate_parallel(_sobol, [(r, s) for r in X for s in AVG_SEEDS], n_workers=nw,
                                 label=f"{VARIANT} sobol {sc} ")
        Ymat = flat.reshape(X.shape[0], len(AVG_SEEDS))
        Y = Ymat.mean(axis=1)
        np.save(os.path.join(outdir, f"Y_C_{VARIANT}_{sc}_perseed.npy"), Ymat)
        rec = {"meta": dict(meta, scenario=sc, N=N_SOBOL, sample_seed=SAMPLE_SEED, seeds=AVG_SEEDS,
                            bootstrap_B=BOOT_B, bootstrap_seed=BOOT_SEED, elapsed_s=time.time() - t0),
               "names": sdv2.PARAM_NAMES, "n_nonfinite": int(np.sum(~np.isfinite(Y))),
               "Y_mean": float(Y.mean()), "Y_sd": float(Y.std())}
        if rec["n_nonfinite"] == 0:
            Si = sobol_analyze(problem, Y, calc_second_order=True, num_resamples=BOOT_B, conf_level=0.95,
                               print_to_console=False, keep_resamples=True, seed=BOOT_SEED)
            ST_all = np.asarray(Si["ST_conf_all"])
            rec.update({"ST": Si["ST"].tolist(), "S1": Si["S1"].tolist(),
                        "ST_ci_lo_2.5": np.percentile(ST_all, 2.5, axis=0).tolist(),
                        "ST_ci_hi_97.5": np.percentile(ST_all, 97.5, axis=0).tolist(),
                        "sum_ST": float(np.sum(Si["ST"]))})
            top = sorted(zip(sdv2.PARAM_NAMES, rec["ST"]), key=lambda t: -t[1])[:5]
            print(f"  {VARIANT}/{sc}: top5 " + ", ".join(f"{n}={s:.3f}" for n, s in top), flush=True)
        json.dump(rec, open(os.path.join(outdir, f"sobolC_{VARIANT}_{sc}.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
