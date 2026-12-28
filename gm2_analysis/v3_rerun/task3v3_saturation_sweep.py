"""
task3v3_saturation_sweep.py

Redesigned k_T4_entry saturation sweep for the v2-vs-v3 comparison.

The archived sweep (task3_saturation_sweep.py, logspace(-18,-6,25)) lies
entirely BELOW the calibrated k_T4_entry = 0.06, so it only probes the
no-entry state; its flat ~226.8 nmol/g "plateau" is the v2 first-order-loss
floor, not saturation. task3b (on $WORK) extended v2 to logspace(-6,1,30).
This driver sweeps through and well beyond the calibrated value:

  PRIMARY   logspace(-6, 2, 33) (4 points/decade, 1e-6 .. 1e2)
            + 0.06 exactly + 10 points across the as-documented prior
            interval [0.024, 0.096] (task3b's construction, reused)
  SECONDARY logspace(-18, -6, 25), the archived range, labelled as such

Everything else follows task3/task3b exactly: run_single() defaults
(tay-sachs, tri-modal protocol: SRT 3 mg/day, t4_dose_total=1.0,
DEFAULT_FUS_EVENTS), dt=0.2, tmax=365, N_REALIZATIONS=50, seed =
realization index 0..49 shared across k (common random numbers).

Saturation test above the calibrated value: paired (same-seed) difference
Y(k) - Y(0.06) for every k >= 0.06 with its standard error, the relative
change, and log-log elasticity (task3b's elasticity_finite_diff).

Usage: python3 task3v3_saturation_sweep.py {v2|v3}
Output: data/saturation_sweep_redesigned_{model}.json
"""
import hashlib
import importlib
import json
import os
import sys
import time
from datetime import datetime, timezone

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import numpy as np

from parallel_eval import evaluate_parallel, n_workers_from_env
from task3b_saturation_sweep_extended import determine_calibrated_interval, elasticity_finite_diff

MODEL = sys.argv[1] if len(sys.argv) > 1 else "v3"
MODULE = {"v2": "gm2_model_v2", "v3": "gm2_model_v3"}[MODEL]
CALIBRATED = 0.06
N_REAL = 50
DT = 0.2
TMAX = 365.0
REL_FLAT_TOL = 0.01  # "flat" = |mean change vs k=0.06| < 1% at every k >= 0.06


def _eval(row):
    k, seed = row
    m = importlib.import_module(MODULE)
    return m.run_single({"k_T4_entry": k}, dt=DT, tmax_days=TMAX, seed=seed, t4_dose_total=1.0)


def sweep(k_values, label):
    rows = [(float(k), s) for k in k_values for s in range(N_REAL)]
    t0 = time.time()
    Y = evaluate_parallel(_eval, rows, label=f"  [{MODEL} {label}] ").reshape(len(k_values), N_REAL)
    return Y, time.time() - t0


def main():
    interval, hw = determine_calibrated_interval()
    k_primary = np.concatenate([np.logspace(-6, 2, 33), [CALIBRATED],
                                np.logspace(np.log10(interval[0]), np.log10(interval[1]), 10)])
    k_primary = np.array(sorted(set(np.round(k_primary, 12).tolist())))
    k_secondary = np.logspace(-18, -6, 25)

    Yp, tp = sweep(k_primary, "primary")
    Ys, ts = sweep(k_secondary, "secondary")

    i_cal = int(np.argmin(np.abs(k_primary - CALIBRATED)))
    assert abs(k_primary[i_cal] - CALIBRATED) < 1e-12
    above = [i for i, k in enumerate(k_primary) if k >= CALIBRATED - 1e-12]
    mean_p = Yp.mean(axis=1)
    paired = []
    for i in above:
        d = Yp[i] - Yp[i_cal]
        paired.append({"k": float(k_primary[i]), "mean": float(mean_p[i]),
                       "paired_diff_vs_0.06": float(d.mean()),
                       "paired_diff_se": float(d.std(ddof=1) / np.sqrt(N_REAL)),
                       "rel_change_vs_0.06": float(d.mean() / mean_p[i_cal])})
    max_rel = max(abs(p["rel_change_vs_0.06"]) for p in paired)
    pos = mean_p > 0
    E = np.full(len(k_primary), np.nan)
    E[pos] = elasticity_finite_diff(k_primary[pos], mean_p[pos])

    model_file = os.path.join(HERE, f"{MODULE}.py")
    out = {
        "run_meta": {
            "task": "task3v3_saturation_sweep", "model": MODEL, "model_file": f"{MODULE}.py",
            "model_sha256": hashlib.sha256(open(model_file, "rb").read()).hexdigest(),
            "n_realizations": N_REAL, "dt": DT, "tmax_days": TMAX,
            "seed_scheme": "seed = realization index 0..49, same across k (CRN), as task3/task3b",
            "protocol": "run_single defaults: tay-sachs, SRT 3 mg/day, t4_dose_total=1.0, DEFAULT_FUS_EVENTS",
            "primary_grid": "logspace(-6,2,33) + 0.06 + 10 pts logspace over as_documented interval",
            "secondary_grid": "logspace(-18,-6,25) (archived task3 range)",
            "calibrated_interval": interval, "calibrated_interval_half_width": hw,
            "n_workers": n_workers_from_env(), "elapsed_s_primary": tp, "elapsed_s_secondary": ts,
            "slurm_job_id": os.environ.get("SLURM_JOB_ID"),
            "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        },
        "primary": {"k_values": k_primary.tolist(), "mean_burden": mean_p.tolist(),
                    "std_burden": Yp.std(axis=1, ddof=1).tolist(), "elasticity": E.tolist(),
                    "raw": Yp.tolist()},
        "secondary_archived_range": {"k_values": k_secondary.tolist(), "mean_burden": Ys.mean(axis=1).tolist(),
                                     "std_burden": Ys.std(axis=1, ddof=1).tolist()},
        "above_calibrated": {
            "mean_at_0.06": float(mean_p[i_cal]), "paired": paired,
            "max_abs_rel_change_vs_0.06": max_rel,
            "flat_above_calibrated": bool(max_rel < REL_FLAT_TOL),
            "flatness_criterion": f"max |mean(k)-mean(0.06)|/mean(0.06) over k>=0.06 < {REL_FLAT_TOL}",
            "elasticity_at_0.06": float(E[i_cal]),
        },
    }
    path = os.path.join(HERE, "data", f"saturation_sweep_redesigned_{MODEL}.json")
    json.dump(out, open(path, "w"), indent=1)

    print(f"\n=== {MODEL} primary sweep (k >= 1e-6) ===\n{'k':>12s} {'mean':>10s} {'sd':>9s} {'E':>8s}")
    for k, m, s, e in zip(k_primary, mean_p, Yp.std(axis=1, ddof=1), E):
        print(f"{k:12.4e} {m:10.3f} {s:9.3f} {e:8.4f}{'  <-- calibrated' if abs(k - CALIBRATED) < 1e-12 else ''}")
    print(f"\n=== {MODEL} secondary (archived range) ===")
    for k, m in zip(k_secondary, out["secondary_archived_range"]["mean_burden"]):
        print(f"{k:12.4e} {m:10.3f}")
    print(f"\nmax |rel change| vs k=0.06 over k>=0.06: {max_rel:.4f} -> flat={max_rel < REL_FLAT_TOL}")
    print(f"Written {path}")


if __name__ == "__main__":
    main()
