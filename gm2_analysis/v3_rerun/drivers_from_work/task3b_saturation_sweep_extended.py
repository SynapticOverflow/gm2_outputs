"""
task3b_saturation_sweep_extended.py

Follow-up to task3_saturation_sweep.py: the existing
data/saturation_sweep_gm2_model_v2.json sweeps k_T4_entry over
logspace(-18, -6, 25) against gm2_model_v2 (normalized units). That range
sits entirely BELOW gm2_model_v2's calibrated baseline (k_T4_entry=0.06,
see gm2_model_v2.make_base_params) -- by design (see that script's header),
it shows saturation approaching but never reaching the calibrated point.

This script extends that sweep to bracket 0.06:
  - 30 new points, logspace(-6, 1, 30) -- from where the original sweep
    ends (1e-6) through and beyond the calibrated value, to a
    biologically implausible upper bound of 10.
  - The calibrated value 0.06 itself, added explicitly (log-spacing does
    NOT land on it -- nearest logspace(-6,1,30) grid point is ~0.0464,
    not 0.06 -- so it is inserted directly rather than relying on
    proximity).
  - 10 additional points at higher resolution spanning the "biologically
    plausible interval" around 0.06, defined as the as-documented Sobol
    prior's bound for k_T4_entry (sobol_driver_v2.make_bounds
    ('as_documented') uses TIER2_HALF_WIDTH=0.60 for k_T4_entry, i.e.
    +/-60% of baseline -> [0.024, 0.096]; confirmed by direct call, not
    assumed).

All new points share one N_REALIZATIONS=50 sample of stochastic
realizations (same seed scheme as task3_saturation_sweep.py: seed =
SEED_BASE + realization_index, common random numbers across k). Uses
gm2_model_v2.run_single via the exact same _eval_row_v2-equivalent call
as task3_saturation_sweep.py's SECONDARY variant (dt=0.2, tmax_days=365,
t4_dose_total=1.0, make_base_params('tay-sachs') defaults) -- this is the
model/units regime in which 0.06 is actually the calibrated value.

After running, combines with the original 25-point gm2_model_v2 sweep
(loaded from data/saturation_sweep_gm2_model_v2.json, not recomputed) into
one sorted, deduplicated k-grid, and computes local elasticity
E(k) = d(log Y)/d(log k) by central finite differences (forward/backward
at the two ends), reporting E at k=0.06 and across the as-documented
interval [0.024, 0.096].
"""
import hashlib
import json
import os
import sys
import time
from datetime import datetime, timezone

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import numpy as np

import sobol_driver_v2 as sdv2
from parallel_eval import evaluate_parallel, n_workers_from_env

CALIBRATED_VALUE = 0.06
N_REALIZATIONS = 50
DT = 0.2
TMAX_DAYS = 365.0
SEED_BASE = 0

_HERE = os.path.dirname(os.path.abspath(__file__))
ORIGINAL_SWEEP_PATH = os.path.join(_HERE, "data", "saturation_sweep_gm2_model_v2.json")


def _sha256_16(fname):
    with open(os.path.join(_HERE, fname), "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()[:16]


def _eval_row_v2(row):
    from gm2_model_v2 import run_single
    k_val, seed = row
    return run_single({"k_T4_entry": k_val}, dt=DT, tmax_days=TMAX_DAYS, seed=seed, t4_dose_total=1.0)


def determine_calibrated_interval():
    """Relative uncertainty width actually used for k_T4_entry in the
    as-documented Sobol prior (sobol_driver_v2.make_bounds)."""
    try:
        idx = sdv2.PARAM_NAMES.index("k_T4_entry")
        baseline = sdv2.BASELINES["k_T4_entry"]
        assert abs(baseline - CALIBRATED_VALUE) < 1e-12, (
            f"sobol_driver_v2 BASELINES['k_T4_entry']={baseline} != assumed calibrated value {CALIBRATED_VALUE}"
        )
        bounds = sdv2.make_bounds("as_documented")[idx]
        half_width = sdv2.TIER2_HALF_WIDTH if "k_T4_entry" in sdv2.TIER2_AS_DOCUMENTED else sdv2.TIER1_HALF_WIDTH
        return [float(bounds[0]), float(bounds[1])], float(half_width)
    except Exception as e:
        print(f"WARNING: could not determine calibrated interval from sobol_driver_v2: {e}")
        return None, None


def elasticity_finite_diff(k_sorted, y_sorted):
    """E(k_i) = d(log Y)/d(log k) at each point, central difference in
    interior, forward/backward at the two ends. NaN where y<=0 or k<=0
    would break log (not expected in-range here)."""
    logk = np.log(k_sorted)
    logy = np.log(y_sorted)
    n = len(k_sorted)
    E = np.empty(n)
    E[0] = (logy[1] - logy[0]) / (logk[1] - logk[0])
    E[-1] = (logy[-1] - logy[-2]) / (logk[-1] - logk[-2])
    for i in range(1, n - 1):
        E[i] = (logy[i + 1] - logy[i - 1]) / (logk[i + 1] - logk[i - 1])
    return E.tolist()


if __name__ == "__main__":
    t_all = time.time()

    calibrated_interval, interval_half_width = determine_calibrated_interval()

    k_logspace_30 = np.logspace(-6, 1, 30)
    k_extra = [CALIBRATED_VALUE]
    if calibrated_interval is not None:
        lo, hi = calibrated_interval
        k_interval_10 = np.logspace(np.log10(lo), np.log10(hi), 10)
        k_extra = k_extra + k_interval_10.tolist()
    else:
        k_interval_10 = None

    k_all_candidates = np.concatenate([k_logspace_30, np.array(k_extra)])
    # dedupe (exact float duplicates, e.g. 1e-6 boundary shared with the
    # original sweep is NOT deduped here -- that sweep is a separate file
    # combined later; dedupe here is only within this script's own new points)
    k_values = np.array(sorted(set(np.round(k_all_candidates, 12).tolist())))

    print(f"New sweep: {len(k_logspace_30)} logspace(-6,1,30) points + "
          f"1 explicit calibrated point (0.06) + "
          f"{len(k_interval_10) if k_interval_10 is not None else 0} interval points "
          f"= {len(k_values)} unique k-values")

    MODEL_SHA = _sha256_16("gm2_model_v2.py")
    run_meta = {
        "task": "task3b_saturation_sweep_extended",
        "variant": "gm2_model_v2_normalized",
        "k_values_logspace_new": [-6, 1, 30],
        "calibrated_value": CALIBRATED_VALUE,
        "calibrated_value_explicitly_included": True,
        "calibrated_interval_bounds": calibrated_interval,
        "calibrated_interval_half_width": interval_half_width,
        "calibrated_interval_source": (
            "sobol_driver_v2.make_bounds('as_documented')[k_T4_entry] "
            "(TIER2_HALF_WIDTH=0.60 applied to baseline 0.06)"
            if calibrated_interval is not None else None
        ),
        "n_interval_points": len(k_interval_10) if k_interval_10 is not None else 0,
        "n_points_total_unique": len(k_values),
        "n_realizations": N_REALIZATIONS,
        "dt": DT, "tmax_days": TMAX_DAYS,
        "seed_scheme": f"seed = {SEED_BASE} + realization_index (0..{N_REALIZATIONS-1}), "
                        "same across k-points (common random numbers) -- identical convention "
                        "to task3_saturation_sweep.py",
        "n_workers": n_workers_from_env(),
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "model_file": "gm2_model_v2.py",
        "model_sha256_16": MODEL_SHA,
        "model_commit_hash": MODEL_SHA,
        "note_on_commit_hash": "no git repository found under this project directory "
                                "(checked with git rev-parse); model_sha256_16 of gm2_model_v2.py "
                                "is used as the content-addressed substitute, same convention as "
                                "task3_saturation_sweep.py's model_sha256_16 field",
        "other_params": "gm2_model_v2.make_base_params('tay-sachs') defaults, t4_dose_total=1.0",
        "reused_scripts": ["task3_saturation_sweep.py (grid/eval conventions)",
                            "sobol_driver_v2.py (as-documented prior bounds for interval)",
                            "parallel_eval.py (evaluate_parallel, n_workers_from_env)"],
    }
    print(json.dumps(run_meta, indent=2))

    rows = [(float(k), SEED_BASE + s) for k in k_values for s in range(N_REALIZATIONS)]
    t0 = time.time()
    Y = evaluate_parallel(_eval_row_v2, rows, label="  [extended] ")
    Y = Y.reshape(len(k_values), N_REALIZATIONS)
    mean_burden = Y.mean(axis=1)
    std_burden = Y.std(axis=1, ddof=1)
    elapsed = time.time() - t0

    out = {
        "run_meta": dict(run_meta, elapsed_s=elapsed),
        "k_values": k_values.tolist(),
        "mean_burden": mean_burden.tolist(),
        "std_burden": std_burden.tolist(),
        "n_realizations": N_REALIZATIONS,
        "calibrated_value": CALIBRATED_VALUE,
        "calibrated_interval_bounds": calibrated_interval,
    }

    print(f"\n=== [extended sweep] summary ({elapsed:.0f}s, {len(rows)} evals) ===")
    print(f"{'k_T4_entry':>14s} {'mean_burden':>12s} {'std_burden':>11s}")
    for k, m, s in zip(k_values, mean_burden, std_burden):
        marker = "  <-- calibrated" if abs(k - CALIBRATED_VALUE) < 1e-9 else ""
        print(f"{k:14.6e} {m:12.4f} {s:11.4f}{marker}")

    outpath = os.path.join(_HERE, "data", "saturation_sweep_extended.json")
    with open(outpath, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nWritten to {outpath}")

    # --- combine with original 25-point sweep and compute elasticity ---
    if not os.path.exists(ORIGINAL_SWEEP_PATH):
        print(f"\nERROR: cannot find {ORIGINAL_SWEEP_PATH} to combine with -- "
              "elasticity requires the original sweep. Stopping without fabricating it.")
        sys.exit(1)

    with open(ORIGINAL_SWEEP_PATH) as f:
        orig = json.load(f)
    orig_k = np.array(orig["k_values"])
    orig_y = np.array(orig["mean_burden"])

    combined = {}
    for k, y in zip(orig_k.tolist(), orig_y.tolist()):
        combined[round(k, 12)] = y
    for k, y in zip(k_values.tolist(), mean_burden.tolist()):
        combined[round(k, 12)] = y  # new sweep wins on exact overlap (e.g. 1e-6 boundary)

    combined_k = np.array(sorted(combined.keys()))
    combined_y = np.array([combined[k] for k in combined_k])

    if np.any(combined_y <= 0):
        n_bad = int(np.sum(combined_y <= 0))
        print(f"\nWARNING: {n_bad} combined mean_burden values are <=0 -- elasticity (log-log) "
              "is undefined there; those points are excluded from the elasticity array.")
        mask = combined_y > 0
        combined_k = combined_k[mask]
        combined_y = combined_y[mask]

    elasticity = elasticity_finite_diff(combined_k, combined_y)

    # elasticity at k=0.06 exactly (guaranteed present -- explicitly inserted above)
    idx_cal = int(np.argmin(np.abs(combined_k - CALIBRATED_VALUE)))
    exact_match = bool(abs(combined_k[idx_cal] - CALIBRATED_VALUE) < 1e-9)
    E_at_calibrated = float(elasticity[idx_cal]) if exact_match else None

    E_in_interval = None
    if calibrated_interval is not None:
        lo, hi = calibrated_interval
        in_range_idx = [i for i, k in enumerate(combined_k) if lo - 1e-12 <= k <= hi + 1e-12]
        E_in_interval = {
            "k_values": combined_k[in_range_idx].tolist(),
            "elasticity": [elasticity[i] for i in in_range_idx],
        }

    elasticity_out = {
        "combined_n_points": len(combined_k),
        "combined_k_values": combined_k.tolist(),
        "combined_mean_burden": combined_y.tolist(),
        "elasticity_combined": elasticity,
        "elasticity_at_k_0p06": E_at_calibrated,
        "elasticity_at_k_0p06_exact_grid_match": exact_match,
        "elasticity_across_calibrated_interval": E_in_interval,
        "method": "E(k_i) = d(log Y)/d(log k) by finite differences on the sorted, deduplicated "
                  "union of the original 25-point sweep (data/saturation_sweep_gm2_model_v2.json) "
                  "and this script's new points; central difference in the interior, "
                  "forward/backward difference at the two ends",
    }
    elpath = os.path.join(_HERE, "data", "saturation_sweep_extended_elasticity.json")
    with open(elpath, "w") as f:
        json.dump(elasticity_out, f, indent=2)
    print(f"Written to {elpath}")

    print(f"\n=== ELASTICITY SUMMARY ===")
    print(f"Combined sweep: {len(combined_k)} unique k points "
          f"({len(orig_k)} original + {len(k_values)} new, minus overlap)")
    if exact_match:
        print(f"E(k=0.06) [calibrated value] = {E_at_calibrated:.6f}")
    else:
        print(f"E(k=0.06): could not find exact grid match (unexpected -- check insertion logic)")
    if E_in_interval is not None:
        print(f"E across as-documented interval [{calibrated_interval[0]}, {calibrated_interval[1]}]:")
        for k, e in zip(E_in_interval["k_values"], E_in_interval["elasticity"]):
            print(f"    k={k:.6f}  E={e:.6f}")

    print(f"\nTotal elapsed: {time.time()-t_all:.0f}s")
    print("Done.")
