"""
run_rebound_cause.py -- prompt #5 Task 1 (pre-specified in v3_rerun/RUN_LOG.md, 2026-11-24).

Tay-Sachs tri-modal, nominal M3, seeds 0-49, 730 d. Writes (refusing to overwrite) to $RC_OUT:
  equivalence_check.csv      flag-off == m3.simulate_milstein (all states) and == D2 export
  rebound_cause_per_seed.csv per arm x seed: G(100), G(365), G(730), rebound, E(100), E max + day
  rebound_cause_test.csv     summary (the small paper CSV)
  meta_<job>.json
"""
import json
import os
import sys
import time
from multiprocessing import Pool

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import m3_counterfactual as cf  # noqa: E402

rc, m3 = cf.rc, cf.m3
OUT = os.environ.get("RC_OUT", os.path.join(rc.OUT_ROOT, "rebound_cause"))
SEEDS = list(range(50))
I100, I365, I730 = 500, 1825, 3650
D2 = os.path.join(rc.OUT_ROOT, "part4", "d2_traj_perseed.npy")
D2_STATES = ["gm2_brain", "E_expr", "anti_capsid_humoral", "anti_capsid_cellular", "T4_entry", "T4_sys"]


def run(a):
    arm, seed = a
    return cf.run_arm(arm, seed).to_numpy()


def ref(seed):
    base = m3.make_base_params("tay-sachs")
    return m3.simulate_milstein(m3.make_x0(base), 730.0, 0.2, base, dose_mg_per_day=3.0, t4_admin_day=30.0,
                                t4_dose_total=1.0, t4_pulse_width_days=1.0, fus_events=m3.DEFAULT_FUS_EVENTS,
                                seed=seed).to_numpy()


def write(df, name):
    p = os.path.join(OUT, name)
    if os.path.exists(p):
        raise FileExistsError(p)
    df.to_csv(p, index=False)
    print("wrote", p, len(df), flush=True)


def tci(x):
    x = np.asarray(x, float)
    h = stats.t.ppf(0.975, len(x) - 1) * x.std(ddof=1) / np.sqrt(len(x))
    return x.mean() - h, x.mean() + h


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    t0 = time.time()
    jobs = [(a, s) for a in cf.ARMS for s in SEEDS]
    with Pool(int(os.environ.get("SLURM_CPUS_ON_NODE", "8"))) as p:
        res = p.map(run, jobs)
        refs = p.map(ref, SEEDS)
    R = {a: np.stack([res[i] for i, (aa, _) in enumerate(jobs) if aa == a]) for a in cf.ARMS}
    REF = np.stack(refs)
    cols = list(m3.STATE_NAMES) + ["time_days"]
    gi, ei = cols.index("gm2_brain"), cols.index("E_expr")

    # --- equivalence: flag off == unmodified M3, and == the D2 export ----------------------------------
    d2 = np.load(D2)
    eq = [{"check": "BASE (flag off) == m3.simulate_milstein, all 17 states + time, 50 seeds x 3651 steps",
           "max_abs_diff": float(np.max(np.abs(R["a_BASE"] - REF))), "bit_identical": bool(np.array_equal(R["a_BASE"], REF))}]
    sub = R["a_BASE"][:, ::10, :]
    d2cmp = np.concatenate([sub[:, :, [cols.index("time_days")]], sub[:, :, [cols.index(s) for s in D2_STATES]]], axis=2)
    eq.append({"check": "BASE == D2 export part4/d2_traj_perseed.npy (every 10th step; time + 6 states)",
               "max_abs_diff": float(np.max(np.abs(d2cmp - d2))), "bit_identical": bool(np.array_equal(d2cmp, d2))})
    hb = R["b_HOLD_E_d100"]
    eq.append({"check": "HOLD_E == BASE for t <= 100 (all states)", "max_abs_diff": float(np.max(np.abs(hb[:, :I100 + 1] - R["a_BASE"][:, :I100 + 1]))),
               "bit_identical": bool(np.array_equal(hb[:, :I100 + 1], R["a_BASE"][:, :I100 + 1]))})
    eq.append({"check": "HOLD_E: E_expr constant for t >= 100", "max_abs_diff": float(np.max(np.abs(hb[:, I100:, ei] - hb[:, [I100], ei]))),
               "bit_identical": bool(np.all(hb[:, I100:, ei] == hb[:, [I100], ei]))})
    old = os.path.join(rc.OUT_ROOT, "part4_rebound", "rebound_per_seed.csv")
    if os.path.exists(old):
        o = pd.read_csv(old)
        for new_arm, old_arm in (("c_NODECAY", "NODECAY"), ("d2_CTL_CLEAR_OFF", "NOCTL")):
            g_old = o[o.arm == old_arm].sort_values("seed").G_d730.to_numpy()
            eq.append({"check": f"{new_arm} G(730) == 2026-11-21 {old_arm} (CSV, float repr)",
                       "max_abs_diff": float(np.max(np.abs(R[new_arm][:, I730, gi] - g_old))), "bit_identical": None})
    eqdf = pd.DataFrame(eq)
    write(eqdf, "equivalence_check.csv")
    if not (eq[0]["bit_identical"] and eq[1]["bit_identical"] and eq[2]["bit_identical"] and eq[3]["bit_identical"]):
        sys.exit("ABORT: equivalence check failed; see equivalence_check.csv")

    # --- per seed ---------------------------------------------------------------------------------
    rows = []
    for a, X in R.items():
        for s in SEEDS:
            E = X[s, :, ei]
            k = int(np.argmax(E))
            rows.append({"arm": a, "seed": s, "G_d100": X[s, I100, gi], "G_d365": X[s, I365, gi], "G_d730": X[s, I730, gi],
                         "rebound_d730_minus_d100": X[s, I730, gi] - X[s, I100, gi], "E_d100": E[I100], "E_d365": E[I365],
                         "E_d730": E[I730], "E_max": E[k], "E_max_day": X[s, k, cols.index("time_days")]})
    per = pd.DataFrame(rows)
    write(per, "rebound_cause_per_seed.csv")

    # --- summary ----------------------------------------------------------------------------------
    rng = np.random.default_rng(20261124)
    rb = {a: per[per.arm == a].sort_values("seed").rebound_d730_minus_d100.to_numpy() for a in cf.ARMS}
    base = rb["a_BASE"]
    summ = []
    for a in cf.ARMS:
        g = per[per.arm == a]
        r = rb[a]
        lo, hi = tci(r)
        d = r - base
        dlo, dhi = tci(d) if a != "a_BASE" else (0.0, 0.0)
        bs = []
        for _ in range(2000):
            i = rng.integers(0, len(SEEDS), len(SEEDS))
            bs.append(1 - r[i].mean() / base[i].mean())
        plo, phi = np.percentile(bs, [2.5, 97.5])
        if lo <= 0:
            verdict = "abolishes rebound"
        elif dhi < 0:
            verdict = f"reduces rebound by {100 * (1 - r.mean() / base.mean()):.1f}%"
        else:
            verdict = "does not reduce rebound"
        if a == "a_BASE":
            verdict = "reference"
        ov, hold = cf.ARMS[a]
        summ.append({"arm": a, "role": "primary" if a in cf.PRIMARY_ARMS else "descriptive",
                     "intervention": (f"E_expr held at own day-{hold:g} value for t>{hold:g}" if hold else json.dumps(ov) if ov else "none"),
                     "n_seeds": len(SEEDS),
                     "G_d100_mean": g.G_d100.mean(), "G_d100_sd": g.G_d100.std(ddof=1),
                     "G_d365_mean": g.G_d365.mean(), "G_d365_sd": g.G_d365.std(ddof=1),
                     "G_d730_mean": g.G_d730.mean(), "G_d730_sd": g.G_d730.std(ddof=1),
                     "rebound_mean": r.mean(), "rebound_sd": r.std(ddof=1), "rebound_ci_lo": lo, "rebound_ci_hi": hi,
                     "paired_diff_vs_base_mean": d.mean(), "paired_diff_ci_lo": dlo, "paired_diff_ci_hi": dhi,
                     "pct_reduction_vs_base": 100 * (1 - r.mean() / base.mean()),
                     "pct_reduction_ci_lo": 100 * plo, "pct_reduction_ci_hi": 100 * phi,
                     "E_d100_mean": g.E_d100.mean(), "E_d730_mean": g.E_d730.mean(), "E_max_day_median": g.E_max_day.median(),
                     "verdict_prespecified_rule": verdict})
    write(pd.DataFrame(summ), "rebound_cause_test.csv")
    rc.save_new(os.path.join(OUT, f"meta_{os.environ.get('SLURM_JOB_ID', 'local')}.json"),
                {"elapsed_s": time.time() - t0, "model_sha256": rc.MODEL_SHA, "arms": {k: [v[0], v[1]] for k, v in cf.ARMS.items()},
                 "seeds": SEEDS, "host": os.uname().nodename, "n_runs": len(jobs) + len(SEEDS)})
    print("done", time.time() - t0, flush=True)
