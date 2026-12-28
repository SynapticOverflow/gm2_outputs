"""
test_milstein_m3.py -- B2: is simulate_milstein's correction right for M3's noise? (2026-11-20)

M3's diffusion is diagonal and linear in each state: b_j(x) = s_j * max(1e-8, x_j), with
s_j = sigma_* (and 0.005 for damage D). For diagonal noise the Milstein term is
0.5 * b_j * (db_j/dx_j) * (dW_j^2 - dt), and db_j/dx_j = s_j for x_j > 1e-8, so the correct
term is 0.5 * s_j^2 * x_j * (dW_j^2 - dt). The code computes local_sigma = b_j / max(|x_j|, 1e-9)
and corr = 0.5 * local_sigma * b_j * (dW_j^2 - dt), which equals that whenever x_j > 1e-8.
Diagonal noise is commutative, so no Levy-area terms are needed. Below the 1e-8 floor b is
constant (true db/dx = 0) but the code still adds a tiny term; T2 measures its size.

Tests (criteria fixed before any run):
  T1  A re-implemented stepper (same operations, Milstein or Euler, externally supplied dW)
      reproduces m3.simulate_milstein bit-for-bit (seeds 0-2, untreated/AAV-only/tri-modal).
  T2  Along tri-modal and untreated paths, the code's correction equals 0.5*s_j^2*x_j*(dW^2-dt)
      to relative 1e-12 for every state with x_j > 1e-8; max |correction| at the floor < 1e-8.
  T3  Scalar GBM dX = mu X dt + s X dW against the exact solution on the same Brownian path
      (s = 0.01 [M3] and 0.06 [M1], mu = 0.002/day, X0 = 890, T = 365 d, 2000 paths,
      dt in 1.0..0.025): Milstein (code's formula) strong-order slope in [0.8, 1.2] and its strong
      error at dt 0.2 below Euler's.
  T4  Full M3 model, 100 seeds x {untreated, tri-modal}: Milstein dt 0.2 (production) vs
      Euler dt 0.0125 on the SAME Brownian path (fine increments summed 16 -> 1): day-365 brain
      and liver GM2 mean relative difference < 2% in both arms. Also reported: per-path strong
      error, and the same for Euler dt 0.2 and Milstein dt 0.0125.

Usage: python3 test_milstein_m3.py [--quick] [--out=PATH.json]   (pytest also collects test_*)
"""
import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rigor_common as rc  # noqa: E402
import gm2_model_v3_m3 as m3  # noqa: E402

ARMS = {"untreated": (0.0, 0.0, None), "aav_only": (0.0, 1.0, None),
        "tri_modal": (3.0, 1.0, m3.DEFAULT_FUS_EVENTS)}
DT_FINE = 0.0125
RATIO = 16  # 0.2 / 0.0125
NOISE_SCALE_KEYS = ["sigma_Agut", "sigma_p", "sigma_b", "sigma_t4", "sigma_entry", "sigma_e",
                    "sigma_g", "sigma_g", "sigma_i", None, "sigma_cl", "sigma_cl", "sigma_cl",
                    "sigma_cl", "sigma_cl", "sigma_ab", "sigma_ab"]


def scales(params):
    return np.array([0.005 if k is None else params[k] for k in NOISE_SCALE_KEYS])


def simulate_with_dW(params, arm, dt, dW, scheme, tmax=365.0, record_corr=False):
    """Same operations, in the same order, as m3.simulate_milstein, but dW is supplied
    (shape (n_steps-1, 17), already scaled by sqrt(dt)) and scheme in {milstein, euler}."""
    dose, t4, fus = ARMS[arm]
    x0 = m3.make_x0(params)
    n_steps = int(np.ceil(tmax / dt)) + 1
    times = np.linspace(0, tmax, n_steps)
    assert dW.shape == (n_steps - 1, len(x0)), (dW.shape, n_steps)
    X = np.zeros((n_steps, len(x0)))
    X[0] = x0.copy()
    corr_log = [] if record_corr else None
    for i in range(1, n_steps):
        t = times[i - 1]
        x = X[i - 1].copy()
        f = m3.drift_full(x, t, dose, params, t4_admin_day=30.0, t4_dose_total=t4,
                          t4_pulse_width_days=1.0, fus_events=fus)
        b = m3.diffusion_full(x, params)
        dw = dW[i - 1]
        x_new = np.empty_like(x)
        for j in range(len(x)):
            if scheme == "milstein":
                eps = 1e-9
                local_sigma = b[j] / max(abs(x[j]), eps)
                milstein_corr = 0.5 * local_sigma * b[j] * ((dw[j] ** 2) - dt)
                x_new[j] = x[j] + f[j] * dt + b[j] * dw[j] + milstein_corr
                if record_corr:
                    corr_log.append((x[j], j, milstein_corr, dw[j]))
            else:
                x_new[j] = x[j] + f[j] * dt + b[j] * dw[j]
            lo, hi = m3.BOUNDS[j]
            hi_val = params[hi] if isinstance(hi, str) else hi
            if lo is not None:
                x_new[j] = max(x_new[j], lo)
            if hi_val is not None:
                x_new[j] = min(x_new[j], hi_val)
        X[i] = x_new
    return times, X, corr_log


def code_dW(seed, dt, n_steps, dim=17):
    rng = np.random.default_rng(seed)
    return np.array([rng.standard_normal(dim) * np.sqrt(dt) for _ in range(n_steps - 1)])


def t1_bit_identical():
    out = {}
    p = m3.make_base_params("tay-sachs")
    n = int(np.ceil(365.0 / 0.2)) + 1
    for arm, (dose, t4, fus) in ARMS.items():
        for seed in range(3):
            ref = m3.simulate_milstein(m3.make_x0(p), 365.0, 0.2, p, dose_mg_per_day=dose,
                                       t4_admin_day=30.0, t4_dose_total=t4, t4_pulse_width_days=1.0,
                                       fus_events=fus, seed=seed)
            _, X, _ = simulate_with_dW(p, arm, 0.2, code_dW(seed, 0.2, n), "milstein")
            out[f"{arm}_seed{seed}"] = bool(np.array_equal(ref[m3.STATE_NAMES].to_numpy(), X))
    return {"passed": all(out.values()), "per_case": out}


def t2_formula():
    p = m3.make_base_params("tay-sachs")
    s = scales(p)
    n = int(np.ceil(365.0 / 0.2)) + 1
    worst_rel, worst_floor, n_checked, n_floor = 0.0, 0.0, 0, 0
    for arm in ("untreated", "tri_modal"):
        _, _, log = simulate_with_dW(p, arm, 0.2, code_dW(0, 0.2, n), "milstein", record_corr=True)
        for x, j, corr, dw in log:
            if x > 1e-8:
                exact = 0.5 * s[j] ** 2 * x * (dw ** 2 - 0.2)
                if exact != 0.0:
                    worst_rel = max(worst_rel, abs(corr - exact) / abs(exact))
                n_checked += 1
            else:
                worst_floor = max(worst_floor, abs(corr))
                n_floor += 1
    return {"passed": bool(worst_rel < 1e-12 and worst_floor < 1e-8),
            "max_rel_err_vs_0.5_s2_x_(dW2-dt)": worst_rel, "n_state_steps_checked": n_checked,
            "max_abs_corr_at_floor_x<=1e-8": worst_floor, "n_state_steps_at_floor": n_floor}


def t3_gbm(n_paths=2000, T=365.0, mu=0.002, x0=890.0):
    dts = [1.0, 0.5, 0.2, 0.1, 0.05, 0.025]  # all divide 365 exactly
    res = {}
    rng = np.random.default_rng(20261120)
    nf = int(round(T / dts[-1]))
    dWf = rng.standard_normal((n_paths, nf)) * np.sqrt(dts[-1])
    WT = dWf.sum(axis=1)
    ok = True
    for sig in (0.01, 0.06):
        exact = x0 * np.exp((mu - 0.5 * sig ** 2) * T + sig * WT)
        errs = {"milstein": [], "euler": []}
        for dt in dts:
            k = int(round(dt / dts[-1]))
            dW = dWf.reshape(n_paths, nf // k, k).sum(axis=2)
            xm = np.full(n_paths, x0); xe = np.full(n_paths, x0)
            for i in range(dW.shape[1]):
                w = dW[:, i]
                bm = sig * np.maximum(1e-8, xm)
                ls = bm / np.maximum(np.abs(xm), 1e-9)            # code's local_sigma
                xm = xm + mu * xm * dt + bm * w + 0.5 * ls * bm * (w ** 2 - dt)
                be = sig * np.maximum(1e-8, xe)
                xe = xe + mu * xe * dt + be * w
            errs["milstein"].append(float(np.mean(np.abs(xm - exact))))
            errs["euler"].append(float(np.mean(np.abs(xe - exact))))
        slope = {k_: float(np.polyfit(np.log(dts), np.log(v), 1)[0]) for k_, v in errs.items()}
        i02 = dts.index(0.2)
        ok_s = bool((0.8 <= slope["milstein"] <= 1.2) and errs["milstein"][i02] < errs["euler"][i02])
        ok = ok and ok_s
        res[f"sigma_{sig}"] = {"dts": dts, "strong_err_mean_abs": errs, "slope": slope,
                               "exact_mean": float(exact.mean()), "passed": ok_s}
    return {"passed": ok, **res}


def _t4_one(args):
    arm, seed = args
    p = m3.make_base_params("tay-sachs")
    nf = int(np.ceil(365.0 / DT_FINE)) + 1
    nc = int(np.ceil(365.0 / 0.2)) + 1
    assert (nf - 1) == (nc - 1) * RATIO
    rng = np.random.default_rng(100000 + seed)
    dWf = rng.standard_normal((nf - 1, 17)) * np.sqrt(DT_FINE)
    dWc = dWf.reshape(nc - 1, RATIO, 17).sum(axis=1)
    out = {}
    for lab, dt, dW, sch in (("milstein_0.2", 0.2, dWc, "milstein"), ("euler_0.2", 0.2, dWc, "euler"),
                             ("euler_0.0125", DT_FINE, dWf, "euler"),
                             ("milstein_0.0125", DT_FINE, dWf, "milstein")):
        t, X, _ = simulate_with_dW(p, arm, dt, dW, sch)
        for d in (90, 180, 365):
            i = int(np.argmin(np.abs(t - d)))
            out[f"{lab}|gm2_brain|d{d}"] = float(X[i, 6])
            out[f"{lab}|gm2_liver|d{d}"] = float(X[i, 7])
    return out


def t4_full_model(n_seeds=100):
    import multiprocessing as mp
    from parallel_eval import n_workers_from_env
    jobs = [(arm, s) for arm in ("untreated", "tri_modal") for s in range(n_seeds)]
    with mp.Pool(max(1, min(n_workers_from_env(), len(jobs)))) as pool:
        res = pool.map(_t4_one, jobs, chunksize=1)
    summary, ok = {}, True
    rng = np.random.default_rng(42)
    for arm in ("untreated", "tri_modal"):
        rr = [r for (a, _), r in zip(jobs, res) if a == arm]
        for var in ("gm2_brain", "gm2_liver"):
            for d in (90, 180, 365):
                ref = np.array([r[f"euler_0.0125|{var}|d{d}"] for r in rr])
                for lab in ("milstein_0.2", "euler_0.2", "milstein_0.0125"):
                    v = np.array([r[f"{lab}|{var}|d{d}"] for r in rr])
                    diff = v - ref
                    idx = rng.integers(0, len(diff), (5000, len(diff)))
                    bm = diff[idx].mean(1)
                    rel_mean = float(diff.mean() / ref.mean())
                    summary[f"{arm}|{var}|d{d}|{lab}"] = {
                        "ref_mean_euler_0.0125": float(ref.mean()), "mean": float(v.mean()),
                        "mean_diff": float(diff.mean()), "mean_diff_ci95": [float(np.percentile(bm, 2.5)), float(np.percentile(bm, 97.5))],
                        "rel_mean_diff": rel_mean,
                        "strong_mean_abs_rel_err": float(np.mean(np.abs(diff) / np.abs(ref))),
                        "strong_max_abs_rel_err": float(np.max(np.abs(diff) / np.abs(ref))),
                        "n": len(diff)}
                    if lab == "milstein_0.2" and d == 365 and abs(rel_mean) >= 0.02:
                        ok = False
    return {"passed": ok, "n_seeds": n_seeds, "summary": summary}


# pytest entry points (quick sizes)
def test_t1():
    assert t1_bit_identical()["passed"]


def test_t2():
    assert t2_formula()["passed"]


def test_t3():
    assert t3_gbm(n_paths=500)["passed"]


def main():
    quick = "--quick" in sys.argv
    out = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--out=")),
               os.path.join(rc.OUT_ROOT, "b2_milstein", "b2_milstein_test.json"))
    t0 = time.time()
    res = {"T1_bit_identical": t1_bit_identical()}
    print("T1", res["T1_bit_identical"]["passed"], flush=True)
    res["T2_formula"] = t2_formula(); print("T2", res["T2_formula"], flush=True)
    res["T3_gbm"] = t3_gbm(n_paths=300 if quick else 2000)
    print("T3", res["T3_gbm"]["passed"], {k: v["slope"] for k, v in res["T3_gbm"].items() if k != "passed"}, flush=True)
    res["T4_full_model"] = t4_full_model(n_seeds=4 if quick else 100)
    s = res["T4_full_model"]["summary"]
    for k, v in s.items():
        if "|d365|" in k:
            print("T4", k, f"rel_mean_diff={v['rel_mean_diff']:.2e} strong={v['strong_mean_abs_rel_err']:.2e}", flush=True)
    res["all_passed"] = all(v["passed"] for v in res.values() if isinstance(v, dict))
    res["elapsed_s"] = time.time() - t0
    res["model_sha256"] = rc.MODEL_SHA["gm2_model_v3_m3.py"]
    rc.save_new(out, res)
    print("ALL PASSED" if res["all_passed"] else "SOME TEST FAILED", f"({res['elapsed_s']:.0f}s) -> {out}", flush=True)


if __name__ == "__main__":
    main()
