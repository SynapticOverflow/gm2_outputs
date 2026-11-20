"""Diagnose the spread of the v3 untreated Tay-Sachs arm (66.5% of paths > 890 at d365).
Usage: python3 untreated_spread.py OUT_JSON
"""
import json, sys, os
from multiprocessing import Pool
import numpy as np
from scipy.stats import norm

sys.path.insert(0, os.path.expanduser("~/gm2_outputs/gm2_analysis"))
import gm2_model_v3 as v3

N = 200
G0 = 890.0
P = v3.make_base_params("tay-sachs")
SIG = [k for k in P if k.startswith("sigma_")]


def run(args):
    seed, extra = args
    p = dict(P); p.update(extra)
    df = v3.simulate_milstein(v3.make_x0(p), 365.0, 0.2, p, dose_mg_per_day=0.0, t4_admin_day=30.0,
                              t4_dose_total=0.0, t4_pulse_width_days=1.0, fus_events=None, seed=seed)
    g = df["gm2_brain"].values
    e = df["E_expr"].values if "E_expr" in df else None
    clear = (P["vmax_brain"] * np.maximum(e, 0) * g / (P["km_brain"] + g)) if e is not None else None
    return float(g[-1]), float(g.min()), (float(clear.sum() * 0.2) if clear is not None else None)


def summarize(Y):
    Y = np.asarray(Y)
    return dict(n=len(Y), mean=float(Y.mean()), median=float(np.median(Y)), sd=float(Y.std(ddof=1)),
                frac_above_890=float(np.mean(Y > G0)), log_sd=float(np.log(Y).std(ddof=1)),
                q05=float(np.quantile(Y, .05)), q95=float(np.quantile(Y, .95)))


configs = {
    "default (all sigma)": {},
    "only sigma_g (others 0)": {k: 0.0 for k in SIG if k != "sigma_g"},
    "sigma_g = 0 (others default)": {"sigma_g": 0.0},
    "all sigma 0": {k: 0.0 for k in SIG},
    "sigma_g = 0.02": {"sigma_g": 0.02},
    "sigma_g = 0.04": {"sigma_g": 0.04},
    "v2 loss 0.01 (default sigma)": {"gm2_loss_brain": 0.01, "gm2_loss_liver": 0.05},
}
out = {"state_names": list(v3.STATE_NAMES)}
with Pool(16) as pool:
    for name, ex in configs.items():
        n = 1 if name == "all sigma 0" else N
        res = pool.map(run, [(s, ex) for s in range(n)])
        Y = [r[0] for r in res]
        out[name] = summarize(Y) if n > 1 else {"d365": Y[0]}
        out[name]["min_path_value_any_seed"] = float(min(r[1] for r in res))
        out[name]["integrated_enzyme_clearance_mean"] = float(np.mean([r[2] for r in res]))
        print(f"{name:32s} {json.dumps({k: round(v, 3) for k, v in out[name].items()})}", flush=True)

# Reduced 1-D SDE: dG = a dt + sigma G dW (Milstein, dt 0.2, same clamp), a = 2.3 - mean clearance rate
c_rate = out["only sigma_g (others 0)"]["integrated_enzyme_clearance_mean"] / 365.0
a, s, dt, T = P["gm2_synth"] - c_rate, P["sigma_g"], 0.2, 365.0
rng = np.random.default_rng(1)
G = np.full(20000, G0)
for _ in range(int(round(T / dt))):
    dW = rng.standard_normal(G.size) * np.sqrt(dt)
    G = np.maximum(G + a * dt + s * G * dW + 0.5 * s * s * G * (dW ** 2 - dt), 0.0)
out["reduced_1D_SDE"] = dict(a=a, sigma=s, **summarize(G))
print(f"{'reduced 1-D SDE (20000 paths)':32s} {json.dumps({k: round(v, 3) for k, v in out['reduced_1D_SDE'].items()})}")

# Closed forms. Pure GBM (a=0): P(G_T > G0) = Phi(-sigma sqrt(T)/2); log-sd = sigma sqrt(T).
out["analytic"] = {
    "pure_GBM_frac_above_G0": float(norm.cdf(-s * np.sqrt(T) / 2)),
    "pure_GBM_log_sd": float(s * np.sqrt(T)),
    "deterministic_log_rise": float(np.log((G0 + a * T) / G0)),
    # stationary law of dG=(a-bG)dt+sGdW is inverse-gamma(alpha=1+2b/s^2, beta=2a/s^2)
    "stationary_alpha_v3_b0": 1.0,
    "stationary_alpha_v2_b0.01": float(1 + 2 * 0.01 / s ** 2),
    "stationary_beta": float(2 * a / s ** 2),
    "stationary_v3_frac_below_890": float(np.exp(-(2 * a / s ** 2) / G0)),
    "stationary_v3_median": float((2 * a / s ** 2) / np.log(2)),
}
print(json.dumps(out["analytic"], indent=1))
json.dump(out, open(sys.argv[1], "w"), indent=1)
