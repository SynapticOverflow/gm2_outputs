"""
diag_dt_convergence_dt005.py  -- EXTRA diagnostic, not one of the requested tasks.

(a) 200-seed ensemble means of selected factorial arms at several dt, days 45
    and 365 (same per-arm call as factorial_arms_shapley.run_arm), to separate
    dt discretization error from the fact that a fixed seed draws a different
    Brownian path at each dt.
(b) Sobol at dt=0.2 and dt=0.05 on ONE fixed sample matrix (sobol_sample seed=42),
    since SALib 1.5.2's sample() defaults to scramble=True, seed=None and the
    archived task1_full14 design matrix is therefore not reproducible.
Outputs: data/refined_dt0.05/diagnostic_*.json
"""
import itertools, json, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import gm2_model_v2 as m
import sobol_driver_v2 as sdv2
from SALib.sample.sobol import sample as sobol_sample
from SALib.analyze.sobol import analyze as sobol_analyze
from parallel_eval import evaluate_parallel

ARMS = {"none": (0, 0, 0), "SRT": (1, 0, 0), "AAV": (0, 1, 0), "AAV+FUS": (0, 1, 1), "SRT+AAV": (1, 1, 0), "tri": (1, 1, 1)}
DTS = [0.2, 0.1, 0.05, 0.025, 0.0125]
DAYS = [45.0, 365.0]

def arm_eval(args):
    (srt, aav, fus), dt, tmax, seed = args
    base = m.make_base_params('tay-sachs'); x0 = m.make_x0(base)
    df = m.simulate_milstein(x0, tmax, dt, base, dose_mg_per_day=3.0 if srt else 0.0, t4_admin_day=30.0,
                             t4_dose_total=1.0 if aav else 0.0, t4_pulse_width_days=1.0,
                             fus_events=m.DEFAULT_FUS_EVENTS if fus else None, seed=seed)
    return float(df["gm2_brain"].iloc[-1])

def sobol_row(args):
    row, dt = args
    o = dict(zip(sdv2.PARAM_NAMES, row)); d = o.pop("t4_dose_total")
    return m.run_single(o, dt=dt, tmax_days=365.0, seed=42, t4_dose_total=d)

if __name__ == "__main__":
    out_dir = os.path.join(HERE, "data/refined_dt0.05")
    # (a)
    jobs = [(k, dt, tmax, s) for k in ARMS.values() for dt in DTS for tmax in DAYS for s in range(200)]
    Y = evaluate_parallel(arm_eval, jobs, chunksize=8, label="conv ")
    res = {}
    for (k, dt, tmax, s), y in zip(jobs, Y):
        res.setdefault(f"day{int(tmax)}", {}).setdefault([n for n, v in ARMS.items() if v == k][0], {}).setdefault(str(dt), []).append(float(y))
    summ = {day: {arm: {dt: {"mean": float(np.mean(v)), "sem": float(np.std(v, ddof=1) / np.sqrt(len(v))), "raw": v}
                        for dt, v in d2.items()} for arm, d2 in d1.items()} for day, d1 in res.items()}
    # paired AAV - AAV+FUS per dt (same seed within a dt => matched)
    for day in summ:
        for dt in map(str, DTS):
            diff = np.array(summ[day]["AAV"][dt]["raw"]) - np.array(summ[day]["AAV+FUS"][dt]["raw"])
            summ[day].setdefault("paired_AAV_minus_AAVFUS", {})[dt] = {"mean": float(diff.mean()), "sem": float(diff.std(ddof=1) / np.sqrt(len(diff)))}
    json.dump({"run_meta": {"dt": "multiple: " + ",".join(map(str, DTS)), "dts": DTS, "seeds": "0-199"}, "results": summ},
              open(os.path.join(out_dir, "diagnostic_dt_convergence_ensemble.json"), "w"), indent=2)
    print("written diagnostic_dt_convergence_ensemble.json", flush=True)
    # (b)
    sob = {"run_meta": {"dt": "0.2 and 0.05 (paired)", "seeds": "SDE seed 42 per row; sobol_sample seed=42 (fixed matrix shared by both dt)", "N": 256}}
    for scen in ["as_documented", "equal_width", "tier1_promotion"]:
        prob = {"num_vars": 14, "names": sdv2.PARAM_NAMES, "bounds": sdv2.make_bounds(scen)}
        X = sobol_sample(prob, N=256, calc_second_order=True, seed=42)
        sob[scen] = {}
        for dt in (0.2, 0.05):
            Yd = evaluate_parallel(sobol_row, [(r, dt) for r in X], label=f"{scen} dt={dt} ")
            Si = sobol_analyze(prob, Yd, calc_second_order=True, print_to_console=False, seed=42)
            sob[scen][str(dt)] = {"names": sdv2.PARAM_NAMES, "ST": Si["ST"].tolist(), "ST_conf": Si["ST_conf"].tolist(),
                                  "S1": Si["S1"].tolist(), "Y_mean": float(Yd.mean()), "Y_std": float(Yd.std())}
    json.dump(sob, open(os.path.join(out_dir, "diagnostic_sobol_fixed_matrix_dt0.2_vs_dt0.05.json"), "w"), indent=2)
    print("written diagnostic_sobol_fixed_matrix_dt0.2_vs_dt0.05.json\nDone.")
