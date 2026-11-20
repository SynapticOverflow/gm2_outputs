"""
test_gm2_model_v3.py -- tests for gm2_model_v3.py (Step 2 of the loss-term fix).

  a. v3 with gm2_loss_brain=0.01, gm2_loss_liver=0.05 reproduces v2
     bit-for-bit (full 17-state trajectories, several seeds/arms/diseases,
     plus run_single and the acoustic-FUS variants).
  b. v3 default: untreated Tay-Sachs mean G_B(365) well above 890 and
     approximately monotone increasing in the mean (plus an exactly
     deterministic sigma=0 run, which must be strictly increasing).
  c. All 17 states within BOUNDS; per-state clamp counts, pre-clip minima,
     post-clip maxima, for v2 and v3, untreated and tri-modal. Reports
     inflammation and anything that activates because G_B now exceeds
     inf_threshold.
  d. Zero-SRT and monotone-SRT-dose checks from task_outputs/verification_tests.py
     (test_a, test_b) run unchanged against v3.

Usage: python3 test_gm2_model_v3.py OUT_JSON [--quick]
  --quick: test c with 20 realizations per arm (login-node smoke); default 1000.
"""
import hashlib
import json
import os
import sys
import time
import types

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
GA = os.path.dirname(HERE)
REPO = os.path.dirname(GA)
for p in (GA, os.path.join(GA, "drivers"), os.path.join(GA, "acoustic_robustness_check")):
    sys.path.insert(0, p)

import gm2_model_v2 as v2  # noqa: E402
import gm2_model_v3 as v3  # noqa: E402
from parallel_eval import n_workers_from_env  # noqa: E402

V2_SHA = "6693427fa909a0a95093cf6797890c6c4004912fd2a54b7c9e9966e77fa8a4a6"
V2_LOSS = {"gm2_loss_brain": 0.01, "gm2_loss_liver": 0.05}
results = {}


def record(name, passed, **obs):
    results[name] = {"passed": bool(passed), **obs}
    print(f"[{'PASS' if passed else 'FAIL'}] {name}", flush=True)


def sim(mod, disease="tay-sachs", srt=True, aav=True, fus=True, tmax=365.0, seed=0, dt=0.2, extra=None):
    p = mod.make_base_params(disease)
    p.update(extra or {})
    return mod.simulate_milstein(mod.make_x0(p), tmax, dt, p, dose_mg_per_day=3.0 if srt else 0.0,
                                 t4_admin_day=30.0, t4_dose_total=1.0 if aav else 0.0,
                                 t4_pulse_width_days=1.0,
                                 fus_events=mod.DEFAULT_FUS_EVENTS if fus else None, seed=seed)


# ---------------------------------------------------------------- (a)
def test_a():
    cases = []
    for disease, tmax in (("tay-sachs", 365.0), ("sandhoff", 365.0)):
        for srt, aav, fus in ((0, 0, 0), (1, 0, 0), (0, 1, 1), (1, 1, 1)):
            for seed in (0, 1, 7, 42, 199):
                a = sim(v2, disease, srt, aav, fus, tmax, seed)
                b = sim(v3, disease, srt, aav, fus, tmax, seed, extra=V2_LOSS)
                cases.append({"disease": disease, "arm": [srt, aav, fus], "seed": seed,
                              "bit_identical": bool(np.array_equal(a.values, b.values))})
    # run_single (Sobol path) with a perturbed parameter row
    ov = {"k_T4_entry": 0.03, "gm2_synth": 2.9, "vmax_brain": 10.0, "inf_threshold": 500.0}
    rs = [v2.run_single(ov, seed=s) == v3.run_single({**ov, **V2_LOSS}, seed=s) for s in (3, 42)]
    # cross-disease path (lsd params built on top of make_base_params)
    from lsd_disease_params import make_lsd_params
    lsd = []
    for dis in ("pompe", "cln2"):
        p2 = make_lsd_params(dis, v2.make_base_params)
        p3 = make_lsd_params(dis, v3.make_base_params)
        p3.update(V2_LOSS)
        keys2 = set(v2.make_base_params("tay-sachs"))
        o2 = {k: v for k, v in p2.items() if k in keys2}
        o3 = {k: v for k, v in p3.items() if k in keys2 | set(V2_LOSS)}
        lsd.append(v2.run_single(o2, tmax_days=150.0, seed=42, t4_admin_day=15.0)
                   == v3.run_single(o3, tmax_days=150.0, seed=42, t4_admin_day=15.0))
    # acoustic variants at the permissive gain
    os.environ["GM2_ACOUSTIC_FUS_ENTRY_GAIN_SCALE"] = repr(1.665961)
    import gm2_model_v2_acoustic_fus as a2
    import gm2_model_v3_acoustic_fus as a3
    ac = [bool(np.array_equal(sim(a2, seed=s).values, sim(a3, seed=s, extra=V2_LOSS).values)) for s in (0, 42)]
    del os.environ["GM2_ACOUSTIC_FUS_ENTRY_GAIN_SCALE"]
    # and the default really is different (guards against a no-op v3)
    differs = not np.array_equal(sim(v2, srt=0, aav=0, fus=0).values, sim(v3, srt=0, aav=0, fus=0).values)
    passed = all(c["bit_identical"] for c in cases) and all(rs) and all(lsd) and all(ac) and differs
    record("a_v3_with_v2_loss_reproduces_v2_bit_for_bit", passed,
           n_trajectory_cases=len(cases), n_identical=sum(c["bit_identical"] for c in cases),
           run_single_identical=rs, lsd_run_single_identical=lsd, acoustic_k2_identical=ac,
           v3_default_differs_from_v2=differs, cases=cases)


# ---------------------------------------------------------------- (b)
def _untreated_worker(seed):
    df = sim(v3, srt=0, aav=0, fus=0, seed=seed)
    return df["gm2_brain"].values[::150].tolist() + [float(df["gm2_brain"].iloc[-1])]  # every 30 d + d365


def test_b(pool):
    days = list(range(0, 361, 30)) + [365]
    n = 200
    Y = np.array(pool.map(_untreated_worker, range(n)))  # (n, len(days))
    mean = Y.mean(axis=0)
    d = np.diff(Y, axis=1)  # paired per-seed increments between checkpoints
    inc_mean, inc_se = d.mean(axis=0), d.std(axis=0, ddof=1) / np.sqrt(n)
    n_dec = int(np.sum(inc_mean < 0))
    sig_dec = int(np.sum(inc_mean < -3 * inc_se))
    # deterministic: all sigma_* = 0 => G_B has no noise source (D's hard-coded
    # 0.005 noise does not feed back into G_B)
    p = v3.make_base_params("tay-sachs")
    det = {k: 0.0 for k in p if k.startswith("sigma_")}
    g = sim(v3, srt=0, aav=0, fus=0, seed=0, extra=det)["gm2_brain"].values
    det_strict = bool(np.all(np.diff(g) > 0))
    well_above = mean[-1] > 1.25 * 890.0
    passed = well_above and sig_dec == 0 and det_strict
    record("b_untreated_accumulates", passed,
           n_seeds=n, days=days, mean_gm2_brain=mean.tolist(),
           median_gm2_brain=np.median(Y, axis=0).tolist(),
           frac_seeds_above_890_at_d365=float(np.mean(Y[:, -1] > 890.0)),
           increment_mean=inc_mean.tolist(), increment_se=inc_se.tolist(),
           n_checkpoint_decreases_in_mean=n_dec, n_decreases_beyond_3se=sig_dec,
           deterministic_sigma0_gm2_brain_d0_d365=[float(g[0]), float(g[-1])],
           deterministic_strictly_increasing=det_strict,
           criterion="mean(d365) > 1.25*890; no checkpoint-to-checkpoint decrease in the mean "
                     "beyond 3 paired SE; sigma=0 trajectory strictly increasing")


# ---------------------------------------------------------------- (c)
def instrumented(mod, srt, aav, fus, seed, disease="tay-sachs", tmax=365.0, dt=0.2):
    """Faithful copy of simulate_milstein's update loop (identical to
    verification_tests.simulate_milstein_instrumented) with bookkeeping."""
    p = mod.make_base_params(disease)
    x = mod.make_x0(p)
    rng = np.random.default_rng(seed)
    n_steps = int(np.ceil(tmax / dt)) + 1
    times = np.linspace(0, tmax, n_steps)
    dim = len(x)
    pre_min, pre_max = x.copy(), x.copy()
    post_max = x.copy()
    lo_n, hi_n = np.zeros(dim, int), np.zeros(dim, int)
    steps_above_thr = 0
    sqrt_dt = np.sqrt(dt)
    ev = mod.DEFAULT_FUS_EVENTS if fus else None
    for i in range(1, n_steps):
        f = mod.drift_full(x, times[i - 1], 3.0 if srt else 0.0, p, t4_admin_day=30.0,
                           t4_dose_total=1.0 if aav else 0.0, t4_pulse_width_days=1.0, fus_events=ev)
        b = mod.diffusion_full(x, p)
        dW = rng.standard_normal(dim) * sqrt_dt
        xn = np.empty_like(x)
        for j in range(dim):
            local_sigma = b[j] / max(abs(x[j]), 1e-9)
            xn[j] = x[j] + f[j] * dt + b[j] * dW[j] + 0.5 * local_sigma * b[j] * ((dW[j] ** 2) - dt)
            pre_min[j] = min(pre_min[j], xn[j]); pre_max[j] = max(pre_max[j], xn[j])
            lo, hi = mod.BOUNDS[j]
            hv = p[hi] if isinstance(hi, str) else hi
            if lo is not None and xn[j] < lo:
                lo_n[j] += 1; xn[j] = lo
            if hv is not None and xn[j] > hv:
                hi_n[j] += 1; xn[j] = hv
            post_max[j] = max(post_max[j], xn[j])
        x = xn
        steps_above_thr += int(x[6] > p["inf_threshold"])
    return pre_min, pre_max, post_max, lo_n, hi_n, x, steps_above_thr, n_steps - 1


def _c_worker(args):
    model, arm, seed = args
    return instrumented(v2 if model == "v2" else v3, *arm, seed)


def test_c(pool, n_rep):
    arms = {"untreated": (0, 0, 0), "tri_modal": (1, 1, 1)}
    out, all_ok = {}, True
    for model in ("v2", "v3"):
        for arm_name, arm in arms.items():
            res = pool.map(_c_worker, [(model, arm, s) for s in range(n_rep)], chunksize=4)
            pre_min = np.min([r[0] for r in res], axis=0)
            pre_max = np.max([r[1] for r in res], axis=0)
            post_max = np.max([r[2] for r in res], axis=0)
            lo_n = np.sum([r[3] for r in res], axis=0)
            hi_n = np.sum([r[4] for r in res], axis=0)
            finals = np.array([r[5] for r in res])
            above = np.array([r[6] / r[7] for r in res])
            finite = bool(np.all(np.isfinite(finals)))
            in_bounds = True
            for j in range(17):
                lo, hi = v3.BOUNDS[j]
                hv = 8.0 if hi == "expr_cap" else hi
                if lo is not None and finals[:, j].min() < lo:
                    in_bounds = False
                if hv is not None and post_max[j] > hv + 1e-12:
                    in_bounds = False
            all_ok &= finite and in_bounds
            out[f"{model}/{arm_name}"] = {
                "n_realizations": n_rep, "all_finite": finite, "post_clip_within_bounds": in_bounds,
                "frac_steps_gm2_brain_above_inf_threshold_mean": float(above.mean()),
                "frac_realizations_ever_above_inf_threshold": float(np.mean(above > 0)),
                "per_state": {name: {
                    "preclip_min": float(pre_min[j]), "preclip_max": float(pre_max[j]),
                    "postclip_max": float(post_max[j]),
                    "n_lower_clamps": int(lo_n[j]), "n_upper_clamps": int(hi_n[j]),
                    "final_mean": float(finals[:, j].mean()), "final_sd": float(finals[:, j].std(ddof=1)),
                } for j, name in enumerate(v3.STATE_NAMES)},
            }
            s = out[f"{model}/{arm_name}"]["per_state"]
            print(f"  {model}/{arm_name}: G_B final mean {s['gm2_brain']['final_mean']:.1f}, "
                  f"I final mean {s['inflammation']['final_mean']:.3f} (max {s['inflammation']['postclip_max']:.3f}), "
                  f"D final mean {s['damage']['final_mean']:.3f}, frac steps G_B>thr "
                  f"{out[f'{model}/{arm_name}']['frac_steps_gm2_brain_above_inf_threshold_mean']:.3f}", flush=True)
            for name, v in s.items():
                if v["n_lower_clamps"] or v["n_upper_clamps"]:
                    print(f"     clamp {name:28s} lo={v['n_lower_clamps']:9d} hi={v['n_upper_clamps']:9d} "
                          f"preclip[min,max]=[{v['preclip_min']:.4g}, {v['preclip_max']:.4g}]", flush=True)
    record("c_states_within_bounds_and_clamping_report", all_ok, **out)


# ---------------------------------------------------------------- (d)
def test_d():
    path = os.path.join(REPO, "task_outputs", "verification_tests.py")
    src = open(path).read()
    for old, new in (("from gm2_model_v2 import", "from gm2_model_v3 import"),
                     ('"gm2_model_v2.py"', '"gm2_model_v3.py"')):
        assert src.count(old) >= 1, old  # import once; "gm2_model_v2.py" twice (MODEL_FILE, run_meta)
        src = src.replace(old, new)
    mod = types.ModuleType("verification_tests_v3")
    mod.__file__ = os.path.join(GA, "verification_tests_v3.py")  # ROOT -> gm2_analysis (has gm2_model_v3.py)
    sys.modules[mod.__name__] = mod
    exec(compile(src, path + " [v3 import]", "exec"), mod.__dict__)
    mod.test_a()
    mod.test_b()
    for r in mod.results:
        record("d_" + r["test_name"], r["passed"], observed=r["observed_values"], tolerance=r["tolerance_used"])


if __name__ == "__main__":
    import multiprocessing as mp
    out_json = sys.argv[1]
    quick = "--quick" in sys.argv
    sha = lambda f: hashlib.sha256(open(f, "rb").read()).hexdigest()
    assert sha(v2.__file__) == V2_SHA, "gm2_model_v2.py hash mismatch"
    t0 = time.time()
    test_a()
    test_d()
    with mp.Pool(max(1, min(n_workers_from_env(4), 128))) as pool:
        test_b(pool)
        test_c(pool, 20 if quick else 1000)
    meta = {"gm2_model_v2_sha256": sha(v2.__file__), "gm2_model_v3_sha256": sha(v3.__file__),
            "quick": quick, "elapsed_s": time.time() - t0, "slurm_job_id": os.environ.get("SLURM_JOB_ID"),
            "host": os.uname().nodename}
    json.dump({"meta": meta, "results": results}, open(out_json, "w"), indent=1)
    n_pass = sum(r["passed"] for r in results.values())
    print(f"\n{n_pass}/{len(results)} passed ({time.time()-t0:.0f}s). Wrote {out_json}")
    assert sha(v2.__file__) == V2_SHA
    sys.exit(0 if n_pass == len(results) else 1)
