"""
b_checks.py -- Part B model checks under M3 (2026-11-20). Model files are imported read-only.

  b1 [NSEED]  Liver GM2 noise. G_L's diffusion is b[7] = sigma_g * G_L, the SAME sigma_g as
              brain (b[6]), so M3 (sigma_g 0.06 -> 0.01) already applies brain's noise treatment
              to liver; no code change. Reports liver (and brain) day-30/90/180/365 stats under
              M1 = gm2_model_v3.py (sigma_g 0.06, "before") and M3 ("after"), untreated and
              tri-modal arms, seeds 0..NSEED-1 (default 200).
  b6 [NSEED]  +-50% perturbation of inf_threshold, k_inf, k_res, rho_g, rho_i (one at a time and
              all five jointly), 4 arms (untreated, SRT-only, AAV-only, tri-modal; factorial arm
              definitions), seeds 0..NSEED-1 (default 10). Full 17-state trajectories compared to
              nominal with np.array_equal; reports which states change and by how much.

B2 (Milstein) is test_milstein_m3.py. Usage: python3 b_checks.py b1|b6 [NSEED] [--out=DIR]
"""
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rigor_common as rc  # noqa: E402
import gm2_model_v3 as m1  # noqa: E402  (rundir copy; sha checked in rigor_common)
import gm2_model_v3_m3 as m3  # noqa: E402
from parallel_eval import evaluate_parallel  # noqa: E402

MODELS = {"M1_sigma_g_0.06": m1, "M3_sigma_g_0.01": m3}
ARMS = {  # (SRT, AAV, FUS) as in factorial_arms_shapley.run_arm
    "untreated": (False, False, False), "srt_only": (True, False, False),
    "aav_only": (False, True, False), "tri_modal": (True, True, True),
}
DAYS = [30, 90, 180, 365]


def simulate(mod, arm, seed, override=None):
    srt, aav, fus = ARMS[arm]
    base = mod.make_base_params("tay-sachs")
    if override:
        base.update(override)
    x0 = mod.make_x0(base)
    return mod.simulate_milstein(x0, 365.0, 0.2, base, dose_mg_per_day=3.0 if srt else 0.0,
                                 t4_admin_day=30.0, t4_dose_total=1.0 if aav else 0.0,
                                 t4_pulse_width_days=1.0,
                                 fus_events=mod.DEFAULT_FUS_EVENTS if fus else None, seed=seed)


def _b1(args):
    mname, arm, seed = args
    df = simulate(MODELS[mname], arm, seed)
    t = df["time_days"].to_numpy()
    out = {}
    for col in ("gm2_liver", "gm2_brain"):
        v = df[col].to_numpy()
        for d in DAYS:
            out[f"{col}_d{d}"] = float(v[np.argmin(np.abs(t - d))])
        out[f"{col}_min"] = float(v.min())
        out[f"{col}_max"] = float(v.max())
    return out


def _b6(args):
    arm, seed, setting, override = args
    nom = simulate(m3, arm, seed)
    per = simulate(m3, arm, seed, override)
    cols = [c for c in nom.columns if c != "time_days"]
    res = {"arm": arm, "seed": seed, "setting": setting}
    for c in cols:
        a, b = nom[c].to_numpy(), per[c].to_numpy()
        res[f"{c}__identical"] = bool(np.array_equal(a, b))
        res[f"{c}__max_abs_diff"] = float(np.max(np.abs(a - b)))
        res[f"{c}__d365_diff"] = float(b[-1] - a[-1])
        res[f"{c}__d365_nominal"] = float(a[-1])
    return res


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--out=")]
    out_root = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--out=")), rc.OUT_ROOT)
    step = args[0]
    t0 = time.time()
    if step == "b1":
        ns = int(args[1]) if len(args) > 1 else 200
        for mn, mod in MODELS.items():
            p = mod.make_base_params("tay-sachs")
            print(mn, "sigma_g", p["sigma_g"], "loss brain/liver", p["gm2_loss_brain"], p["gm2_loss_liver"],
                  "baseline liver", p["baseline_gm2_liver"], flush=True)
        jobs = [(mn, arm, s) for mn in MODELS for arm in ("untreated", "tri_modal") for s in range(ns)]
        res = evaluate_parallel_dicts(_b1, jobs, "b1")
        rows = [dict(model=j[0], arm=j[1], seed=j[2], **r) for j, r in zip(jobs, res)]
        base = {mn: {k: MODELS[mn].make_base_params("tay-sachs")[k]
                     for k in ("sigma_g", "baseline_gm2_liver", "baseline_gm2_brain",
                               "gm2_loss_brain", "gm2_loss_liver")} for mn in MODELS}
        rc.save_new(os.path.join(out_root, "b1_liver", f"b1_liver_{ns}seeds.json"),
                    {"rows": rows, "params": base, "elapsed_s": time.time() - t0,
                     "model_sha256": rc.MODEL_SHA})
    elif step == "b6":
        ns = int(args[1]) if len(args) > 1 else 10
        nominal = m3.make_base_params("tay-sachs")
        settings = []
        for f, lab in ((0.5, "minus50"), (1.5, "plus50")):
            for p in rc.STRUCT_ZERO:
                settings.append((f"{p}_{lab}", {p: nominal[p] * f}))
            settings.append((f"all5_{lab}", {p: nominal[p] * f for p in rc.STRUCT_ZERO}))
        jobs = [(arm, s, lab, ov) for arm in ARMS for s in range(ns) for lab, ov in settings]
        res = evaluate_parallel_dicts(_b6, jobs, "b6")
        rc.save_new(os.path.join(out_root, "b6_structzero", f"b6_pm50_{ns}seeds.json"),
                    {"rows": res, "nominal": {p: nominal[p] for p in rc.STRUCT_ZERO},
                     "settings": {lab: ov for lab, ov in settings}, "elapsed_s": time.time() - t0,
                     "model_sha256": rc.MODEL_SHA["gm2_model_v3_m3.py"]})
    else:
        sys.exit(f"unknown step {step}")
    print(f"{step} done in {time.time()-t0:.0f}s", flush=True)


def evaluate_parallel_dicts(fn, jobs, label):
    """evaluate_parallel returns floats; for dict results use a Pool directly (same worker count)."""
    import multiprocessing as mp
    from parallel_eval import n_workers_from_env
    with mp.Pool(max(1, min(n_workers_from_env(), len(jobs)))) as pool:
        out = pool.map(fn, jobs, chunksize=1)
    print(f"  {label}: {len(jobs)} runs", flush=True)
    return out


if __name__ == "__main__":
    main()
