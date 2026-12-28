"""
extras_paper.py MODEL_MODULE OUTDIR [part,...]

Paper inputs that no archived driver saves. Run from a staged rundir (cwd), MODEL_MODULE =
gm2_model_v3 (v3 default) or gm2_model_v3_m3 (primary). Parts (default: all):

  traj       Tay-Sachs untreated / tri-modal / AAV-alone, seeds 0-199, dt 0.2, 0-365 d, protocol of
             factorial_arms_shapley.py (SRT 3 mg/d, AAV 1.0 at d30 1-d pulse, DEFAULT_FUS_EVENTS).
             Per-day mean/median/SD/p5/p95/frac>890 and per-path "above 890 at all t>0".
             The day-365 values are asserted equal to data/factorial_arms_shapley.json raw_burden.
  structzero The five parameters inf_threshold, k_inf, k_res, rho_g, rho_i: each set to its
             as_documented lower and upper bound (one at a time, seed 42, tri-modal = the Sobol
             endpoint, and untreated), compared with the nominal run. Reports the day-365 gm2_brain
             difference and max |difference| of every other state over the whole path.
  lsdtraj    Nine diseases (Krabbe dropped), trajectory_driver.py protocol (nominal params, tri-modal,
             tmax = t_ref, t4_admin_day = min(30, 0.1 t_ref)), seeds 0-49: gm2_brain mean and SD vs
             time (<= 400 time points per disease) and per-disease noise summary.
  convfull   Convergence grid with ALL 14 parameters saved (task2/task2c protocol: seed 42, dt 0.2,
             B = 1000 with seed 42), calc_second_order False and True, three priors, N 64..1024.
             Differs from task2/2c only in (a) saving every parameter's ST, bootstrap SE and
             percentile CI, and (b) a FIXED sample seed 20260816 (task2/2c passed none, so their X
             is not reproducible).
  seeds      15-seed robustness from seedsens_N256: seeds 0-9 (single-seed Sobol on each column of
             Y_C_*_perseed.npy, same X, B = 1000, seed 8162026) + fixed seeds 42, 7, 101, 2024,
             31337, 90210 (A_seed*.json); seed 7 appears in both and is checked to agree. Half-split:
             Sobol on mean(Y, seeds 0-4) vs mean(Y, seeds 5-9).
"""
import importlib, json, os, sys, time
import multiprocessing as mp
import numpy as np

sys.path.insert(0, os.getcwd())
MODNAME = sys.argv[1]
M = importlib.import_module(MODNAME)
OUT = os.path.abspath(sys.argv[2])
PARTS = sys.argv[3].split(",") if len(sys.argv) > 3 else ["traj", "structzero", "lsdtraj", "convfull", "seeds"]
NW = int(os.environ.get("SLURM_CPUS_ON_NODE", os.cpu_count()))
DT = 0.2
ARMS = {"untreated": (0, 0, 0), "tri_modal": (1, 1, 1), "aav_alone": (0, 1, 0)}  # (SRT, AAV, FUS)
FIVE = ["inf_threshold", "k_inf", "k_res", "rho_g", "rho_i"]
NINE = ["tay-sachs", "sandhoff", "pompe", "gm1_infantile", "mps1_hurler", "mld_late_infantile",
        "cln2", "niemann_pick_c", "fabry"]


def sim(params, tmax, srt, aav, fus, seed, t4_admin_day=30.0):
    x0 = M.make_x0(params)
    df = M.simulate_milstein(x0, tmax, DT, params, dose_mg_per_day=3.0 if srt else 0.0,
                             t4_admin_day=t4_admin_day, t4_dose_total=1.0 if aav else 0.0,
                             t4_pulse_width_days=1.0, fus_events=M.DEFAULT_FUS_EVENTS if fus else None, seed=seed)
    return df


# ---------------- traj ----------------
def _traj(args):
    arm, seed = args
    df = sim(M.make_base_params("tay-sachs"), 365.0, *ARMS[arm], seed)
    return df["gm2_brain"].to_numpy()


def part_traj():
    res = {}
    fact = json.load(open("data/factorial_arms_shapley.json"))
    for arm, (s, a, f) in ARMS.items():
        with mp.Pool(NW) as pool:
            G = np.array(pool.map(_traj, [(arm, sd) for sd in range(200)]))
        raw = [x for x in fact["arms"] if (x["SRT"], x["AAV"], x["FUS"]) == (s, a, f)][0]["raw_burden"]
        d = float(np.max(np.abs(G[:, -1] - np.array(raw))))
        assert d == 0.0, f"{arm}: day-365 differs from factorial raw_burden by {d}"
        idx = np.arange(0, G.shape[1], int(round(1 / DT)))  # integer days
        Gd = G[:, idx]
        res[arm] = {"day": (idx * DT).tolist(), "mean": Gd.mean(0).tolist(), "median": np.median(Gd, 0).tolist(),
                    "sd": Gd.std(0, ddof=1).tolist(), "p05": np.percentile(Gd, 5, 0).tolist(),
                    "p95": np.percentile(Gd, 95, 0).tolist(), "frac_above_890": np.mean(Gd > 890, 0).tolist(),
                    "frac_above_890_all_t_gt0": float(np.mean(np.all(G[:, 1:] > 890, axis=1))),
                    "n_seeds": 200, "check_d365_vs_factorial_max_abs_diff": d}
        print(f"traj {arm}: d365 mean {G[:, -1].mean():.2f}, >890 {np.mean(G[:, -1] > 890):.3f}, "
              f"all-t {res[arm]['frac_above_890_all_t_gt0']:.3f}", flush=True)
    json.dump(res, open(os.path.join(OUT, "traj_tay_sachs_3arms.json"), "w"))


# ---------------- structzero ----------------
def part_structzero():
    sdv2 = importlib.import_module("sobol_driver_v2")
    bounds = dict(zip(sdv2.PARAM_NAMES, sdv2.make_bounds("as_documented")))
    names = list(M.STATE_NAMES)
    out = []
    for arm, (s, a, f) in (("tri_modal", (1, 1, 1)), ("untreated", (0, 0, 0))):
        base = M.make_base_params("tay-sachs")
        ref = sim(base, 365.0, s, a, f, 42)[names].to_numpy()
        for p in FIVE:
            for side, val in zip(("lo", "hi"), bounds[p]):
                q = M.make_base_params("tay-sachs"); q[p] = val
                X = sim(q, 365.0, s, a, f, 42)[names].to_numpy()
                dmax = np.max(np.abs(X - ref), axis=0)
                out.append({"arm": arm, "parameter": p, "side": side, "value": val, "nominal": base[p],
                            "d365_gm2_brain_diff": float(X[-1, 6] - ref[-1, 6]),
                            "max_abs_diff_gm2_brain_path": float(dmax[6]),
                            "states_changed": [n for n, d in zip(names, dmax) if d > 0],
                            "max_abs_diff_by_state": {n: float(d) for n, d in zip(names, dmax) if d > 0}})
                print(f"structzero {arm} {p} {side}: dG_B(365)={out[-1]['d365_gm2_brain_diff']!r} "
                      f"changed={out[-1]['states_changed']}", flush=True)
    json.dump(out, open(os.path.join(OUT, "structural_zero_test.json"), "w"), indent=1)


# ---------------- lsdtraj ----------------
def _lsd(args):
    disease, seed = args
    tdl = importlib.import_module("trajectory_driver")
    from lsd_disease_params import DISEASE_FACTS
    base = tdl.get_disease_baseline(disease)
    tmax = DISEASE_FACTS[disease]["t_ref_days"]
    df = sim(base, tmax, 1, 1, 1, seed, t4_admin_day=min(30.0, 0.1 * tmax))
    return df["time_days"].to_numpy(), df["gm2_brain"].to_numpy()


def part_lsdtraj():
    res = {}
    for dis in NINE:
        with mp.Pool(NW) as pool:
            r = pool.map(_lsd, [(dis, s) for s in range(50)])
        t = r[0][0]; G = np.array([x[1] for x in r])
        step = max(1, int(np.ceil(len(t) / 400)))
        idx = np.unique(np.r_[np.arange(0, len(t), step), len(t) - 1])
        sd = G.std(0, ddof=1)
        res[dis] = {"time_days": t[idx].tolist(), "mean": G.mean(0)[idx].tolist(), "sd": sd[idx].tolist(),
                    "n_seeds": 50, "tmax": float(t[-1]),
                    "sd_at_tmax": float(sd[-1]), "max_sd": float(sd.max()),
                    "mean_cv_over_time": float(np.mean(sd[1:] / np.maximum(G.mean(0)[1:], 1e-12))),
                    "mean_at_tmax": float(G[:, -1].mean())}
        print(f"lsdtraj {dis}: tmax {t[-1]:.0f} mean_end {G[:, -1].mean():.3f} sd_end {sd[-1]:.3f}", flush=True)
    json.dump(res, open(os.path.join(OUT, "lsd_trajectories_nine.json"), "w"))


# ---------------- convfull ----------------
def _conv_row(row):
    sdv2 = importlib.import_module("sobol_driver_v2")
    ov = dict(zip(sdv2.PARAM_NAMES, row)); dose = ov.pop("t4_dose_total")
    return M.run_single(ov, dt=DT, tmax_days=365.0, seed=42, t4_dose_total=dose)


def part_convfull():
    from SALib.sample.sobol import sample as ss
    from SALib.analyze.sobol import analyze as sa
    sdv2 = importlib.import_module("sobol_driver_v2")
    res = []
    for so in (False, True):
        for sc in ("as_documented", "equal_width", "tier1_promotion"):
            prob = {"num_vars": 14, "names": sdv2.PARAM_NAMES, "bounds": sdv2.make_bounds(sc)}
            for N in (64, 128, 256, 512, 1024):
                X = ss(prob, N=N, calc_second_order=so, seed=20260816)
                with mp.Pool(NW) as pool:
                    Y = np.array(pool.map(_conv_row, list(X), chunksize=8))
                Si = sa(prob, Y, calc_second_order=so, num_resamples=1000, keep_resamples=True,
                        print_to_console=False, seed=42)
                R = np.asarray(Si["ST_conf_all"])
                for j, n in enumerate(sdv2.PARAM_NAMES):
                    res.append({"calc_second_order": so, "prior": sc, "N": N, "n_evals": int(X.shape[0]),
                                "parameter": n, "ST": float(Si["ST"][j]), "se": float(R[:, j].std(ddof=1)),
                                "ST_lo": float(np.percentile(R[:, j], 2.5)), "ST_hi": float(np.percentile(R[:, j], 97.5))})
                print(f"convfull so={so} {sc} N={N} done", flush=True)
    json.dump(res, open(os.path.join(OUT, "convergence_full.json"), "w"))


# ---------------- seeds ----------------
def part_seeds():
    from SALib.analyze.sobol import analyze as sa
    sdv2 = importlib.import_module("sobol_driver_v2")
    d = "seedsens_N256"
    res = {"per_seed": [], "half_split": [], "seed7_check": {}}
    for sc in ("as_documented", "equal_width", "tier1_promotion"):
        prob = {"num_vars": 14, "names": sdv2.PARAM_NAMES, "bounds": sdv2.make_bounds(sc)}
        Yp = np.load(os.path.join(d, f"Y_C_mean10_seeds0-9_{sc}_perseed.npy"))
        an = lambda y: sa(prob, y, calc_second_order=True, num_resamples=1000, conf_level=0.95,
                          print_to_console=False, seed=8162026)
        for s in range(10):
            Si = an(Yp[:, s])
            res["per_seed"].append({"prior": sc, "seed": s, "source": "C perseed column",
                                    "ST": dict(zip(sdv2.PARAM_NAMES, map(float, Si["ST"])))})
        for s in (42, 7, 101, 2024, 31337, 90210):
            A = json.load(open(os.path.join(d, f"A_seed{s}_{sc}.json")))
            res["per_seed"].append({"prior": sc, "seed": s, "source": "A_seed json",
                                    "ST": dict(zip(A["names"], A["ST"]))})
            if s == 7:
                YA = np.load(os.path.join(d, f"Y_A_seed7_{sc}.npy"))
                res["seed7_check"][sc] = float(np.max(np.abs(YA - Yp[:, 7])))
        for lab, cols in (("seeds0-4", slice(0, 5)), ("seeds5-9", slice(5, 10))):
            Si = an(Yp[:, cols].mean(axis=1))
            R = np.asarray(sa(prob, Yp[:, cols].mean(axis=1), calc_second_order=True, num_resamples=1000,
                              keep_resamples=True, print_to_console=False, seed=8162026)["ST_conf_all"])
            res["half_split"].append({"prior": sc, "half": lab, "ST": dict(zip(sdv2.PARAM_NAMES, map(float, Si["ST"]))),
                                      "ST_lo": dict(zip(sdv2.PARAM_NAMES, np.percentile(R, 2.5, 0).tolist())),
                                      "ST_hi": dict(zip(sdv2.PARAM_NAMES, np.percentile(R, 97.5, 0).tolist()))})
        print(f"seeds {sc} done; seed7 |A - C col7| max = {res['seed7_check'][sc]}", flush=True)
    json.dump(res, open(os.path.join(OUT, "seed_robustness.json"), "w"), indent=1)


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    meta = {"model_module": MODNAME, "model_file": os.path.abspath(M.__file__), "parts": PARTS,
            "slurm_job_id": os.environ.get("SLURM_JOB_ID"), "n_workers": NW}
    json.dump(meta, open(os.path.join(OUT, f"extras_meta_{'_'.join(PARTS)}.json"), "w"), indent=1)
    for p in PARTS:
        t0 = time.time(); globals()[f"part_{p}"](); print(f"[{p}] {time.time() - t0:.0f}s", flush=True)
