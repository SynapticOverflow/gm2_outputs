"""
gm2_model_v3_noise.py -- variability-sweep wrapper around gm2_model_v3 (see PRESPEC.md).

gm2_model_v3 is imported read-only. Drift, params, x0, bounds and FUS events all come from it.
This module changes only two things:
  1. The Milstein correction uses the exact analytic diagonal derivative db_j/dx_j. v3 uses b/|x|,
     which is valid only when b is proportional to x.
  2. noise_model='lognormal_synth' replaces the multiplicative G_B/G_L noise with a per-patient
     lognormal synthesis multiplier plus small additive day-to-day noise on the synthesis flux.
"""
from __future__ import annotations
import numpy as np
import gm2_model_v3 as v3

N = v3.N_STATES
_LO = np.array([v3.BOUNDS[j][0] for j in range(N)], dtype=float)

# (state index, sigma key) for every multiplicative term in v3.diffusion_full
_MULT = [(0, 'sigma_Agut'), (1, 'sigma_p'), (2, 'sigma_b'), (3, 'sigma_t4'), (4, 'sigma_entry'),
         (5, 'sigma_e'), (6, 'sigma_g'), (7, 'sigma_g'), (8, 'sigma_i'), (9, None),
         (10, 'sigma_cl'), (11, 'sigma_cl'), (12, 'sigma_cl'), (13, 'sigma_cl'), (14, 'sigma_cl'),
         (15, 'sigma_ab'), (16, 'sigma_ab')]


def sigma_vec(params):
    return np.array([0.005 if k is None else params[k] for _, k in _MULT], dtype=float)


def patient_multiplier(seed: int, cv: float) -> float:
    if cv <= 0:
        return 1.0
    s2 = np.log1p(cv * cv)
    z = np.random.default_rng([int(seed), 1]).standard_normal()
    return float(np.exp(-0.5 * s2 + np.sqrt(s2) * z))


def diffusion_and_deriv(x, params, sig, noise_model):
    xm = np.maximum(1e-8, x)
    b = sig * xm                       # identical to v3.diffusion_full
    db = np.where(x > 1e-8, sig, 0.0)  # exact d/dx_j of sigma*max(1e-8, x_j)
    if noise_model == 'lognormal_synth':
        B_free = x[2] * (1.0 - params['protein_binding'])
        inhib = v3.hill(B_free, params['IC50'], params['Emax'], params['hill_n'])
        flux = params['gm2_synth'] * (1.0 - inhib)
        b[6] = params['sigma_d'] * flux
        b[7] = params['sigma_d'] * 0.7 * flux
        db[6] = db[7] = 0.0            # additive in G_B, G_L
    return b, db


def simulate(params, tmax_days=365.0, dt=0.2, dose_mg_per_day=3.0, t4_admin_day=30.0,
             t4_dose_total=1.0, t4_pulse_width_days=1.0, fus_events=None, seed=42,
             noise_model='multiplicative', milstein='exact', record=None):
    """Returns the final state (np.ndarray, 17), or the full path if record='path'.
    milstein='v3' reproduces v3's b/|x| correction (used only by the equivalence test)."""
    assert params['gm2_loss_brain'] == 0.0 and params['gm2_loss_liver'] == 0.0
    rng = np.random.default_rng(seed)
    n_steps = int(np.ceil(tmax_days / dt)) + 1
    times = np.linspace(0, tmax_days, n_steps)
    hi = np.array([params[h] if isinstance(h, str) else (np.inf if h is None else h)
                   for _, h in (v3.BOUNDS[j] for j in range(N))], dtype=float)
    sig = sigma_vec(params)
    x = v3.make_x0(params)
    path = [x.copy()] if record == 'path' else None
    sqrt_dt = np.sqrt(dt)
    for i in range(1, n_steps):
        t = times[i - 1]
        f = v3.drift_full(x, t, dose_mg_per_day, params, t4_admin_day=t4_admin_day,
                          t4_dose_total=t4_dose_total, t4_pulse_width_days=t4_pulse_width_days,
                          fus_events=fus_events)
        b, db = diffusion_and_deriv(x, params, sig, noise_model)
        dW = rng.standard_normal(N) * sqrt_dt
        if milstein == 'v3':
            db = b / np.maximum(np.abs(x), 1e-9)
        x = x + f * dt + b * dW + 0.5 * db * b * (dW ** 2 - dt)
        x = np.minimum(np.maximum(x, _LO), hi)
        if path is not None:
            path.append(x.copy())
    return np.array(path) if path is not None else x


VARIANTS = {
    'M1': {'noise_model': 'multiplicative', 'sigma_g': 0.06, 'cv': 0.0},
    'M2': {'noise_model': 'multiplicative', 'sigma_g': 0.03, 'cv': 0.0},
    'M3': {'noise_model': 'multiplicative', 'sigma_g': 0.01, 'cv': 0.0},
    'L1': {'noise_model': 'lognormal_synth', 'sigma_g': 0.0, 'cv': 0.10, 'sigma_d': 0.06},
    'L2': {'noise_model': 'lognormal_synth', 'sigma_g': 0.0, 'cv': 0.25, 'sigma_d': 0.06},
    'L3': {'noise_model': 'lognormal_synth', 'sigma_g': 0.0, 'cv': 0.50, 'sigma_d': 0.06},
}


def variant_params(variant, overrides=None, seed=0, disease='tay-sachs'):
    """Base v3 params, then the Sobol overrides, then the variant noise settings, then the per-patient
    multiplier (which applies to the possibly-overridden gm2_synth)."""
    v = VARIANTS[variant]
    p = v3.make_base_params(disease)
    if overrides:
        p.update(overrides)
    p['sigma_g'] = v['sigma_g']
    if v['noise_model'] == 'lognormal_synth':
        p['sigma_d'] = v['sigma_d']
        p['gm2_synth'] = p['gm2_synth'] * patient_multiplier(seed, v['cv'])
    return p, v['noise_model']


def run_final(variant, seed, overrides=None, t4_dose_total=1.0, srt=True, aav=True, fus=True,
              tmax_days=365.0, dt=0.2):
    p, nm = variant_params(variant, overrides, seed)
    return simulate(p, tmax_days=tmax_days, dt=dt, dose_mg_per_day=3.0 if srt else 0.0,
                    t4_admin_day=30.0, t4_dose_total=t4_dose_total if aav else 0.0,
                    t4_pulse_width_days=1.0, fus_events=v3.DEFAULT_FUS_EVENTS if fus else None,
                    seed=seed, noise_model=nm)
