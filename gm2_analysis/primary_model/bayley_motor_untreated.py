"""
bayley_motor_untreated.py MODEL_MODULE RUNDIR OUT_CSV [N_SEEDS]
Report-only diagnostic: untreated Tay-Sachs (no SRT/AAV/FUS) mean trajectory of bayley_motor_composite
and every input to its target function, over seeds 0..N-1 (dt 0.2, 365 d). No model change.
  dBayley_motor = 0.02*(target - Bayley_motor) dt + sigma_cl*Bayley_motor dW_10
  target = clip(100 * clip(1-G_B/2500, .01, 2) * clip(1-0.8 I, .01, 1.5) * clip(1+0.4(residual_hexa+E_expr), .5, 2.5), 46, 154)
"""
import importlib, os, sys
import multiprocessing as mp
import numpy as np, pandas as pd

MOD, RUNDIR, OUT = sys.argv[1:4]; N = int(sys.argv[4]) if len(sys.argv) > 4 else 200
sys.path.insert(0, RUNDIR); M = importlib.import_module(MOD)
P = M.make_base_params("tay-sachs")


def one(seed):
    df = M.simulate_milstein(M.make_x0(P), 365.0, 0.2, P, dose_mg_per_day=0.0, t4_admin_day=30.0, t4_dose_total=0.0,
                             t4_pulse_width_days=1.0, fus_events=None, seed=seed)
    G, I, E = df.gm2_brain.to_numpy(), df.inflammation.to_numpy(), df.iloc[:, 5].to_numpy()
    f_g = np.clip(1 - G / 2500, .01, 2); f_i = np.clip(1 - .8 * I, .01, 1.5); f_e = np.clip(1 + .4 * (P['residual_hexa'] + E), .5, 2.5)
    tgt = np.clip(100 * f_g * f_i * f_e, 46, 154)
    return np.stack([df.time.to_numpy() if "time" in df else np.arange(len(G)) * .2, df.bayley_motor_composite.to_numpy(),
                     tgt, 100 * f_g * f_i * f_e, f_g, f_i, f_e, G, I])


if __name__ == "__main__":
    with mp.Pool(min(16, os.cpu_count())) as pool:
        A = np.array(pool.map(one, range(N)))
    t = A[0, 0]
    cols = ["bayley_motor", "target_clipped", "target_unclipped", "gm2_factor", "infl_factor", "enzyme_factor", "gm2_brain", "inflammation"]
    rows = []
    for k in [0, 1, 5, 10, 20, 30, 50, 75, 100, 150, 200, 207, 250, 300, 365]:
        i = int(np.argmin(np.abs(t - k)))
        r = {"day": round(float(t[i]), 1), "n": N}
        for j, c in enumerate(cols, 1):
            r[f"{c}_mean"] = A[:, j, i].mean()
        r["bayley_motor_sd"] = A[:, 1, i].std(ddof=1)
        r["frac_target_at_floor46"] = float(np.mean(A[:, 3, i] <= 46))
        r["frac_motor_above_baseline"] = float(np.mean(A[:, 1, i] > P["bayley_motor_baseline"]))
        rows.append(r)
    df = pd.DataFrame(rows); df.to_csv(OUT, index=False)
    mm = A[:, 1].mean(0); imin = int(np.argmin(mm))
    print(f"{MOD}: baseline {P['bayley_motor_baseline']}, mean min {mm[imin]:.2f} at day {t[imin]:.1f}, "
          f"d365 {mm[-1]:.2f}; max rise after min {mm[imin:].max() - mm[imin]:.2f}")
    print(f"  per-path: frac whose d365 > own min+2: {np.mean(A[:,1,-1] > A[:,1].min(1) + 2):.3f}")
    pd.set_option("display.width", 250); print(df.round(3).to_string(index=False))
