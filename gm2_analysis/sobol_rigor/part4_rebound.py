"""
part4_rebound.py -- D2 follow-up (2026-11-21, M3): does waning transgene expression cause the post-day-100 brain GM2
rebound under tri-modal therapy? Pre-specified in gm2_analysis/v3_rerun/RUN_LOG.md. Parameter overrides only.
"""
import os
import sys
import time
from multiprocessing import Pool

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rigor_common as rc  # noqa: E402

m3 = rc.m3
OUT = os.environ.get("P4_OUT", os.path.join(rc.OUT_ROOT, "part4_rebound"))
os.makedirs(OUT, exist_ok=True)
ARMS = {"BASE": {}, "NOWANE": {"k_T4_decay": 0.0, "k_ctl_clear_expr": 0.0},
        "NODECAY": {"k_T4_decay": 0.0}, "NOCTL": {"k_ctl_clear_expr": 0.0}}
SEEDS = list(range(50))
STATES = ["gm2_brain", "E_expr", "anti_capsid_humoral", "anti_capsid_cellular"]


def run(a):
    arm, seed = a
    base = m3.make_base_params("tay-sachs")
    base.update(ARMS[arm])
    df = m3.simulate_milstein(m3.make_x0(base), 730.0, 0.2, base, dose_mg_per_day=3.0, t4_admin_day=30.0,
                              t4_dose_total=1.0, t4_pulse_width_days=1.0, fus_events=m3.DEFAULT_FUS_EVENTS, seed=seed)
    return df[["time_days"] + STATES].to_numpy()


def write(df, name):
    p = os.path.join(OUT, name)
    if os.path.exists(p):
        raise FileExistsError(p)
    df.to_csv(p, index=False)
    print("wrote", p, len(df), flush=True)


if __name__ == "__main__":
    t0 = time.time()
    jobs = [(a, s) for a in ARMS for s in SEEDS]
    with Pool(int(os.environ.get("SLURM_CPUS_ON_NODE", "8"))) as p:
        res = p.map(run, jobs)
    R = {a: np.stack([res[i] for i, (aa, _) in enumerate(jobs) if aa == a]) for a in ARMS}
    t = R["BASE"][0, :, 0]
    w = t >= 60.0
    # BASE must reproduce the D2 export exactly (same seeds, same params)
    d2 = np.load(os.path.join(rc.OUT_ROOT, "part4", "d2_traj_perseed.npy"))
    assert np.array_equal(R["BASE"][:, ::10, 1], d2[:, :, 1]), "BASE != D2"
    reb = {}
    rows = []
    for a, X in R.items():
        G = X[:, :, 1]
        gmin = G[:, w].min(1)
        tmin = t[w][G[:, w].argmin(1)]
        reb[a] = G[:, -1] - gmin
        for s in SEEDS:
            rows.append({"arm": a, "seed": s, "G_min_after60": gmin[s], "day_of_min": tmin[s], "G_d365": G[s, 1825],
                         "G_d730": G[s, -1], "rebound": reb[a][s], "E_d100": X[s, 500, 2], "E_d365": X[s, 1825, 2],
                         "E_d730": X[s, -1, 2]})
    per = pd.DataFrame(rows)
    write(per, "rebound_per_seed.csv")
    rng = np.random.default_rng(20261121)
    summ = []
    for a in ARMS:
        ratio = reb[a].mean() / reb["BASE"].mean()
        bs = []
        for _ in range(2000):
            i = rng.integers(0, len(SEEDS), len(SEEDS))
            bs.append(reb[a][i].mean() / reb["BASE"][i].mean())
        lo, hi = np.percentile(bs, [2.5, 97.5])
        g = per[per.arm == a]
        summ.append({"arm": a, "overrides": str(ARMS[a]), "n_seeds": len(SEEDS), "rebound_mean": reb[a].mean(),
                     "rebound_sd": reb[a].std(ddof=1), "ratio_to_BASE": ratio, "ratio_ci_lo": lo, "ratio_ci_hi": hi,
                     "G_d365_mean": g.G_d365.mean(), "G_d730_mean": g.G_d730.mean(),
                     "G_min_mean": g.G_min_after60.mean(), "day_of_min_median": g.day_of_min.median(),
                     "E_d100_mean": g.E_d100.mean(), "E_d365_mean": g.E_d365.mean(), "E_d730_mean": g.E_d730.mean()})
    write(pd.DataFrame(summ), "rebound_counterfactual_summary.csv")
    keep = np.arange(0, len(t), 10)
    traj = []
    for a, X in R.items():
        for k in keep:
            r = {"arm": a, "time_days": round(float(t[k]), 6)}
            for j, s in enumerate(STATES):
                r[f"{s}_mean"] = X[:, k, 1 + j].mean()
                r[f"{s}_sd"] = X[:, k, 1 + j].std(ddof=1)
            traj.append(r)
    write(pd.DataFrame(traj), "rebound_counterfactual_trajectories.csv")
    rc.save_new(os.path.join(OUT, f"meta_{os.environ.get('SLURM_JOB_ID', 'local')}.json"),
                {"elapsed_s": time.time() - t0, "model_sha256": rc.MODEL_SHA, "arms": ARMS})
