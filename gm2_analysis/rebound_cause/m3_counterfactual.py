"""
m3_counterfactual.py -- counterfactual-capable copy of the M3 Milstein loop (prompt #5, Task 1, 2026-11-24).

NEW code only. gm2_model_v2.py / gm2_model_v3.py / gm2_model_v3_m3.py are imported read-only (via
sobol_rigor/rigor_common, which checks their hashes) and never modified.

simulate_milstein_cf(..., hold_E_after_day=None) is a line-for-line copy of m3.simulate_milstein with one
optional flag: when hold_E_after_day is set, E_expr is fixed for every step whose end time t_i > hold day at
the path's own value at the grid point t = hold day (drift, noise and Milstein term for E removed). The RNG
draws the full dW vector every step, so the other states see the same noise stream as the baseline.
With hold_E_after_day=None the function is bit-identical to m3.simulate_milstein (tested in run_rebound_cause.py
and test_m3_counterfactual.py).

The other arms are parameter overrides (k_T4_decay, k_ctl_clear_expr, c_hum_suppress, c_cell_suppress)
applied through ARM_OVERRIDES; no model equation is altered.
"""
import os
import sys
from typing import Any, Dict, Optional

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "sobol_rigor"))
import rigor_common as rc  # noqa: E402  (hash-checked import of M3 from the staged rundir)

m3 = rc.m3
E_IDX = m3.STATE_NAMES.index("E_expr")

IMMUNE_OFF = {"k_ctl_clear_expr": 0.0, "c_hum_suppress": 0.0, "c_cell_suppress": 0.0}
# arm -> (parameter overrides, hold_E_after_day)
ARMS = {
    "a_BASE": ({}, None),
    "b_HOLD_E_d100": ({}, 100.0),
    "c_NODECAY": ({"k_T4_decay": 0.0}, None),
    "d_NOIMMUNE": (dict(IMMUNE_OFF), None),
    "e_NODECAY_NOIMMUNE": (dict(IMMUNE_OFF, k_T4_decay=0.0), None),
    # descriptive sub-arms of (d), not used for the verdict
    "d1_AB_ENTRY_OFF": ({"c_hum_suppress": 0.0}, None),
    "d2_CTL_CLEAR_OFF": ({"k_ctl_clear_expr": 0.0}, None),
}
PRIMARY_ARMS = ["a_BASE", "b_HOLD_E_d100", "c_NODECAY", "d_NOIMMUNE", "e_NODECAY_NOIMMUNE"]


def simulate_milstein_cf(x0: np.ndarray, tmax_days: float, dt: float, params: Dict[str, Any],
                         dose_mg_per_day: float = 3.0,
                         t4_admin_day: float = 30.0, t4_dose_total: float = 1.0,
                         t4_pulse_width_days: float = 1.0,
                         fus_events=None, seed: Optional[int] = None,
                         hold_E_after_day: Optional[float] = None) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    n_steps = int(np.ceil(tmax_days / dt)) + 1
    times = np.linspace(0, tmax_days, n_steps)
    dim = len(x0)
    X = np.zeros((n_steps, dim))
    X[0, :] = x0.copy()
    sqrt_dt = np.sqrt(dt)
    i_hold = None
    if hold_E_after_day is not None:
        i_hold = int(np.argmin(np.abs(times - hold_E_after_day)))
        if abs(times[i_hold] - hold_E_after_day) > 1e-9:
            raise ValueError("hold day is not on the time grid")

    for i in range(1, n_steps):
        t = times[i - 1]
        x = X[i - 1, :].copy()
        f = m3.drift_full(x, t, dose_mg_per_day, params,
                          t4_admin_day=t4_admin_day, t4_dose_total=t4_dose_total,
                          t4_pulse_width_days=t4_pulse_width_days, fus_events=fus_events)
        b = m3.diffusion_full(x, params)
        dW = rng.standard_normal(dim) * sqrt_dt
        x_new = np.empty_like(x)
        for j in range(dim):
            eps = 1e-9
            local_sigma = b[j] / max(abs(x[j]), eps)
            milstein_corr = 0.5 * local_sigma * b[j] * ((dW[j] ** 2) - dt)
            x_new[j] = x[j] + f[j] * dt + b[j] * dW[j] + milstein_corr

            lo, hi = m3.BOUNDS[j]
            hi_val = params[hi] if isinstance(hi, str) else hi
            if lo is not None:
                x_new[j] = max(x_new[j], lo)
            if hi_val is not None:
                x_new[j] = min(x_new[j], hi_val)

        if i_hold is not None and i > i_hold:
            x_new[E_IDX] = X[i_hold, E_IDX]
        X[i, :] = x_new

    df = pd.DataFrame(X, columns=m3.STATE_NAMES)
    df["time_days"] = times
    return df


def run_arm(arm: str, seed: int, tmax_days: float = 730.0, dt: float = 0.2) -> pd.DataFrame:
    ov, hold = ARMS[arm]
    base = m3.make_base_params("tay-sachs")
    base.update(ov)
    return simulate_milstein_cf(m3.make_x0(base), tmax_days, dt, base, dose_mg_per_day=3.0, t4_admin_day=30.0,
                                t4_dose_total=1.0, t4_pulse_width_days=1.0, fus_events=m3.DEFAULT_FUS_EVENTS,
                                seed=seed, hold_E_after_day=hold)
