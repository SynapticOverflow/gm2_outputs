"""
part4_gapfill.py -- prompt #4 (2026-11-21), model M3. Items not covered by the 2026-11-20 Sobol-rigor
run (commit 8a074c1) plus Part D. Writes to OUT (new directory; refuses to overwrite).

  s2      C6 addendum: why S2(j, k) is identical for every structurally-zero k. Verifies on run C that
          Y(AB_k) == Y(A) bit-for-bit for the five zero parameters, and that SALib's Saltelli-2002 S2 then
          reduces to  S1_mirror(j) - S1_SALib(j),  with S1_mirror(j) = mean(A*(BA_j - B))/Var  (independent of k).
  rank6   C2 addendum: P(rank r) for r = 1..6, P(top 2/5/6), from run C bootstrap, 10 sample-seed replicates
          (points + pooled bootstraps) and the 40-noise-seed design (bootstrap). No model runs.
  d1      Part D1: per-seed raw day-365 brain GM2 for the 8 factorial arms (200 matched seeds) from the M3
          factorial JSON, plus a spot re-run of seeds {0, 1, 199} in every arm (must match bit-for-bit).
  d2      Part D2: Tay-Sachs tri-modal, nominal parameters, seeds 0-49, dt 0.2, to day 730; mean/SD every 2 days
          of E_expr, anti_capsid_humoral, anti_capsid_cellular, T4_entry, T4_sys, gm2_brain.
"""
import json
import os
import sys
import time
from multiprocessing import Pool

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rigor_common as rc  # noqa: E402
from SALib.analyze.sobol import analyze as _sobol_analyze  # noqa: E402


def sobol(problem, Y, so, seed=rc.BOOT_SEED, B=rc.BOOT_B):
    """identical to rigor_analyze.sobol (that module runs its whole analysis on import)."""
    Si = _sobol_analyze(problem, Y, calc_second_order=so, num_resamples=B, conf_level=0.95,
                        print_to_console=False, keep_resamples=True, seed=seed)
    return {"ST": np.asarray(Si["ST"]), "S1": np.asarray(Si["S1"]),
            "ST_all": np.asarray(Si["ST_conf_all"]), "S1_all": np.asarray(Si["S1_conf_all"])}


def ranks(st):
    """rank 1 = largest; 1-D or 2-D (rows = draws). Same as rigor_analyze.ranks."""
    st = np.atleast_2d(st)
    order = np.argsort(-st, axis=1, kind="stable")
    r = np.empty_like(order)
    r[np.arange(st.shape[0])[:, None], order] = np.arange(1, st.shape[1] + 1)
    return r

m3 = rc.m3
OUT = os.environ.get("P4_OUT", os.path.join(rc.OUT_ROOT, "part4"))
os.makedirs(OUT, exist_ok=True)
P = rc.PARAM_NAMES
D = len(P)


def write(df, name):
    p = os.path.join(OUT, name)
    if os.path.exists(p):
        raise FileExistsError(p)
    df.to_csv(p, index=False)
    print(f"wrote {p} ({len(df)} rows)", flush=True)


def runC(pr):
    X = np.load(os.path.join(rc.SEEDSENS, f"X_{pr}.npy"))
    Y = np.load(os.path.join(rc.SEEDSENS, f"Y_C_mean10_seeds0-9_{pr}.npy"))
    Ym = np.load(os.path.join(rc.SEEDSENS, f"Y_C_mean10_seeds0-9_{pr}_perseed.npy"))
    return X, Y, Ym


def blocks(Y, D, so=True):
    step = 2 * D + 2 if so else D + 2
    Y = Y.reshape(-1, step)
    A, B = Y[:, 0], Y[:, -1]
    AB = Y[:, 1:D + 1]
    BA = Y[:, D + 1:2 * D + 1] if so else None
    return A, AB, BA, B


# ------------------------------------------------------------------ s2
def do_s2():
    from SALib.analyze.sobol import analyze
    rows = []
    zero_idx = [P.index(z) for z in rc.STRUCT_ZERO]
    for pr in rc.PRIORS:
        X, Y, _ = runC(pr)
        A, AB, BA, B = blocks((Y - Y.mean()) / Y.std(), D)   # SALib 1.5 standardizes Y before estimating
        V = np.var(np.r_[A, B])
        Si = analyze(rc.problem_for(pr), Y, calc_second_order=True, num_resamples=100, conf_level=0.95,
                     print_to_console=False, seed=rc.BOOT_SEED)
        for k in zero_idx:
            assert np.array_equal(AB[:, k], A), f"Y(AB_{P[k]}) != Y(A)"
        for j in range(D):
            if j in zero_idx:
                continue
            s1_salib = np.mean(B * (AB[:, j] - A)) / V
            s1_mirror = np.mean(A * (BA[:, j] - B)) / V
            for k in zero_idx:
                s2 = Si["S2"][min(j, k), max(j, k)]
                rows.append({"prior": pr, "j": P[j], "k_structural_zero": P[k], "S2_SALib": s2,
                             "S2_conf95_halfwidth": Si["S2_conf"][min(j, k), max(j, k)],
                             "Y_ABk_equals_Y_A_bitwise": True,
                             "S1_mirror_BA_j": s1_mirror, "S1_SALib_j": s1_salib,
                             "S1_mirror_minus_S1_SALib": s1_mirror - s1_salib,
                             "abs_diff_S2_vs_closed_form": abs(s2 - (s1_mirror - s1_salib))})
    df = pd.DataFrame(rows)
    print("max |S2 - closed form| =", df.abs_diff_S2_vs_closed_form.max())
    write(df, "c6_s2_structural_zero_artifact.csv")


# ------------------------------------------------------------------ rank6
def do_rank6():
    rows = []
    for pr in rc.PRIORS:
        prob = rc.problem_for(pr)
        X, Y, Ym = runC(pr)
        o = sobol(prob, Y, True)
        reps = [sobol(prob, np.load(os.path.join(rc.OUT_ROOT, "c1_replicates", f"Y_s{sd}_{pr}.npy")), True)
                for sd in rc.REPLICATE_SAMPLE_SEEDS]
        Y40 = np.hstack([Ym, np.load(os.path.join(rc.OUT_ROOT, "c7_noise_seeds", f"Yperseed_seeds10-39_{pr}.npy"))])
        assert Y40.shape[1] == 40, Y40.shape
        s40 = sobol(prob, Y40.mean(axis=1), True)
        srcs = {"orig_bootstrap_B1000": o["ST_all"],
                "replicate_point_estimates": np.array([r["ST"] for r in reps]),
                "replicate_bootstraps_pooled": np.vstack([r["ST_all"] for r in reps]),
                "noise40_bootstrap_B1000": s40["ST_all"]}
        pts = {"orig_bootstrap_B1000": o["ST"], "replicate_point_estimates": np.mean([r["ST"] for r in reps], 0),
               "replicate_bootstraps_pooled": np.mean([r["ST"] for r in reps], 0), "noise40_bootstrap_B1000": s40["ST"]}
        for src, M in srcs.items():
            R = ranks(M)
            rp = ranks(pts[src])[0]
            lo, hi = np.percentile(M, 2.5, 0), np.percentile(M, 97.5, 0)
            for j, n in enumerate(P):
                row = {"prior": pr, "source": src, "n_draws": M.shape[0], "parameter": n,
                       "ST_point": pts[src][j], "ST_ci_lo": lo[j], "ST_ci_hi": hi[j], "rank_point": int(rp[j]),
                       "P_top2": np.mean(R[:, j] <= 2), "P_top5": np.mean(R[:, j] <= 5),
                       "P_top6": np.mean(R[:, j] <= 6)}
                for r in range(1, 7):
                    row[f"P_rank{r}"] = np.mean(R[:, j] == r)
                rows.append(row)
    write(pd.DataFrame(rows), "c2_rank_probabilities_1to6.csv")


# ------------------------------------------------------------------ d1
def _arm_run(a):
    srt, aav, fus, seed = a
    base = m3.make_base_params("tay-sachs")
    df = m3.simulate_milstein(m3.make_x0(base), 365.0, 0.2, base, dose_mg_per_day=3.0 if srt else 0.0,
                              t4_admin_day=30.0, t4_dose_total=1.0 if aav else 0.0, t4_pulse_width_days=1.0,
                              fus_events=m3.DEFAULT_FUS_EVENTS if fus else None, seed=seed)
    return float(df["gm2_brain"].iloc[-1])


def do_d1(pool):
    src = os.path.join(rc.RUNDIR, "data", "factorial_arms_shapley.json")
    d = rc.jload(src)
    assert d["n_seeds"] == 200 and d["dt"] == 0.2 and d["tmax_days"] == 365.0
    rows, checks = [], []
    for a in d["arms"]:
        raw = a["raw_burden"]
        assert len(raw) == 200
        rows += [{"arm": f"SRT{a['SRT']}_AAV{a['AAV']}_FUS{a['FUS']}", "SRT": a["SRT"], "AAV": a["AAV"],
                  "FUS": a["FUS"], "seed": s, "burden": v} for s, v in enumerate(raw)]
        for s in (0, 1, 199):
            checks.append((a["SRT"], a["AAV"], a["FUS"], s, raw[s]))
    rerun = pool.map(_arm_run, [c[:4] for c in checks])
    chk = pd.DataFrame([{"SRT": c[0], "AAV": c[1], "FUS": c[2], "seed": c[3], "json_value": c[4],
                         "rerun_value": r, "bit_identical": c[4] == r} for c, r in zip(checks, rerun)])
    print("D1 spot re-run bit-identical:", chk.bit_identical.all(), flush=True)
    write(chk, "d1_spot_rerun_check.csv")
    df = pd.DataFrame(rows)
    df["source"] = "rundir_m3/data/factorial_arms_shapley.json (job 3596127, M3, dt 0.2, seeds 0-199 matched across arms)"
    write(df, "factorial_raw_per_seed.csv")


# ------------------------------------------------------------------ d2
D2_STATES = ["gm2_brain", "E_expr", "anti_capsid_humoral", "anti_capsid_cellular", "T4_entry", "T4_sys"]


def _traj(seed):
    base = m3.make_base_params("tay-sachs")
    df = m3.simulate_milstein(m3.make_x0(base), 730.0, 0.2, base, dose_mg_per_day=3.0, t4_admin_day=30.0,
                              t4_dose_total=1.0, t4_pulse_width_days=1.0, fus_events=m3.DEFAULT_FUS_EVENTS,
                              seed=seed)
    keep = np.arange(0, len(df), 10)          # every 2 days (dt 0.2)
    return df.iloc[keep][["time_days"] + D2_STATES].to_numpy()


def do_d2(pool):
    seeds = list(range(50))
    T = np.stack(pool.map(_traj, seeds))       # (50, n_t, 1+6)
    np.save(os.path.join(OUT, "d2_traj_perseed.npy"), T)
    t = T[0, :, 0]
    assert np.allclose(t, np.arange(0, 730.0 + 1e-9, 2.0))
    rows = []
    for i, tt in enumerate(t):
        r = {"disease": "tay-sachs", "arm": "tri_modal", "time_days": round(float(tt), 6), "n_seeds": len(seeds)}
        for k, s in enumerate(D2_STATES):
            v = T[:, i, 1 + k]
            r[f"{s}_mean"] = v.mean()
            r[f"{s}_sd"] = v.std(ddof=1)
        rows.append(r)
    write(pd.DataFrame(rows), "trajectories_tay_sachs_states.csv")
    # consistency: day-365 value of the 730-day run vs run_single (365-day run) for 5 seeds
    chk = [{"seed": s, "traj730_day365": float(T[s, 182, 1]),
            "run_single_day365": m3.run_single({}, tmax_days=365.0, dt=0.2, seed=s)} for s in range(5)]
    for c in chk:
        c["abs_diff"] = abs(c["traj730_day365"] - c["run_single_day365"])
    write(pd.DataFrame(chk), "d2_day365_consistency_check.csv")


if __name__ == "__main__":
    what = sys.argv[1:] or ["s2", "rank6", "d1", "d2"]
    t0 = time.time()
    meta = {"model_sha256": rc.MODEL_SHA, "items": what, "host": os.uname().nodename,
            "slurm_job": os.environ.get("SLURM_JOB_ID")}
    with Pool(int(os.environ.get("SLURM_CPUS_ON_NODE", "8"))) as pool:
        for w in what:
            t1 = time.time()
            {"s2": lambda: do_s2(), "rank6": lambda: do_rank6(),
             "d1": lambda: do_d1(pool), "d2": lambda: do_d2(pool)}[w]()
            meta[f"elapsed_s_{w}"] = time.time() - t1
            print(f"{w} done in {time.time() - t1:.0f}s", flush=True)
    meta["elapsed_s"] = time.time() - t0
    rc.save_new(os.path.join(OUT, f"meta_{'_'.join(what)}_{os.environ.get('SLURM_JOB_ID', 'local')}.json"), meta)
