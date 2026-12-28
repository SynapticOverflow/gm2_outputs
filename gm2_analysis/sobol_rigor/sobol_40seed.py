"""
sobol_40seed.py -- prompt #5 Task 2 (2026-11-24, M3). Analysis only; no new simulation.

Y = mean of day-365 brain GM2 over noise seeds 0-39 on the run-C design (N=256, D=14, sample seed 20260816):
seeds 0-9 = run-C per-seed Y (job 3596127), seeds 10-39 = c7_noise_seeds (job 3598904). Bootstrap B=1000,
seed 8162026, as the 10-seed tables. Writes to $S40_OUT (refuses to overwrite):
  sobol_gm2_40seed_<prior>.csv     same schema as results/paper_inputs/sobol_gm2_14param_<prior>.csv
  sobol_40seed_vs_10seed.csv        per parameter x prior: ST, rank at 10 and 40 seeds, changes, P(rank) at 40
  checks.csv                        pre-specified input checks
"""
import os
import sys

import numpy as np
import pandas as pd
from SALib.analyze.sobol import analyze as sobol_analyze
from SALib.sample import sobol as sobol_sample

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rigor_common as rc  # noqa: E402

sdv2 = rc.sdv2
OUT = os.environ.get("S40_OUT", os.path.join(os.path.dirname(rc.OUT_ROOT), "sobol_40seed"))
PAPER = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), "results", "paper_inputs")
SHORT = {"as_documented": "asdocumented", "equal_width": "equalwidth", "tier1_promotion": "tier1promoted"}


def tiers(sc):  # = primary_model/export_paper_inputs.tiers
    b = np.array(sdv2.make_bounds(sc))
    hw = (b[:, 1] - b[:, 0]) / (b[:, 1] + b[:, 0])
    return [1 if abs(h - sdv2.TIER1_HALF_WIDTH) < 1e-12 else 2 for h in hw]


def analyze(prob, Y):
    Si = sobol_analyze(prob, Y, calc_second_order=True, num_resamples=rc.BOOT_B, conf_level=0.95,
                       print_to_console=False, keep_resamples=True, seed=rc.BOOT_SEED)
    return Si


def table(names, Si, sc):  # = export_paper_inputs.sobol_table (CIs = percentile of SALib *_conf_all)
    S1a, STa = np.asarray(Si["S1_conf_all"]), np.asarray(Si["ST_conf_all"])
    df = pd.DataFrame({"parameter": names, "S1": Si["S1"], "S1_lo": np.percentile(S1a, 2.5, axis=0),
                       "S1_hi": np.percentile(S1a, 97.5, axis=0), "ST": Si["ST"],
                       "ST_lo": np.percentile(STa, 2.5, axis=0), "ST_hi": np.percentile(STa, 97.5, axis=0),
                       "tier": tiers(sc)})
    df["rank"] = df["ST"].rank(ascending=False, method="first").astype(int)
    df = df.sort_values("rank")
    return pd.concat([df, pd.DataFrame([{"parameter": "SUM", "S1": df.S1.sum(), "ST": df.ST.sum()}])], ignore_index=True)


def rank_draws(STa):
    order = np.argsort(-STa, axis=1, kind="stable")
    r = np.empty_like(order)
    r[np.arange(STa.shape[0])[:, None], order] = np.arange(1, STa.shape[1] + 1)
    return r


def write(df, name):
    p = os.path.join(OUT, name)
    if os.path.exists(p):
        raise FileExistsError(p)
    df.to_csv(p, index=False)
    print("wrote", p, len(df), flush=True)


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    checks, comp = [], []
    for pr in rc.PRIORS:
        prob = rc.problem_for(pr)
        X = np.load(os.path.join(rc.SEEDSENS, f"X_{pr}.npy"))
        Xg = sobol_sample.sample(prob, rc.N_MAIN, calc_second_order=True, seed=rc.ORIG_SAMPLE_SEED)
        Y10 = np.load(os.path.join(rc.SEEDSENS, f"Y_C_mean10_seeds0-9_{pr}.npy"))
        Yp10 = np.load(os.path.join(rc.SEEDSENS, f"Y_C_mean10_seeds0-9_{pr}_perseed.npy"))
        Yp30 = np.load(os.path.join(rc.OUT_ROOT, "c7_noise_seeds", f"Yperseed_seeds10-39_{pr}.npy"))
        meta = rc.jload(os.path.join(rc.OUT_ROOT, "c7_noise_seeds", f"meta_seeds10-39_{pr}.json"))
        checks += [
            {"prior": pr, "check": "saved X == regenerated X (seed 20260816)", "pass": bool(np.array_equal(X, Xg))},
            {"prior": pr, "check": "c7 seeds == 10..39", "pass": meta["seeds"] == list(range(10, 40))},
            {"prior": pr, "check": "c7 model sha == M3", "pass": meta["model_sha256"] == rc.MODEL_SHA["gm2_model_v3_m3.py"]},
            {"prior": pr, "check": "run-C per-seed mean == saved run-C Y", "pass": bool(np.allclose(Yp10.mean(1), Y10, rtol=0, atol=1e-12))},
            {"prior": pr, "check": "shapes (rows x 10, rows x 30)", "pass": Yp10.shape == (X.shape[0], 10) and Yp30.shape == (X.shape[0], 30)},
        ]
        Y40 = np.hstack([Yp10, Yp30]).mean(1)
        S10, S40 = analyze(prob, Y10), analyze(prob, Y40)
        t10, t40 = table(prob["names"], S10, pr), table(prob["names"], S40, pr)
        paper = pd.read_csv(os.path.join(PAPER, f"sobol_gm2_14param_{SHORT[pr]}.csv"))
        m = paper.merge(t10, on="parameter", suffixes=("_p", "_r"))
        md = max(np.nanmax(np.abs(m[f"{c}_p"] - m[f"{c}_r"])) for c in ("S1", "S1_lo", "S1_hi", "ST", "ST_lo", "ST_hi"))
        checks.append({"prior": pr, "check": "10-seed recompute reproduces paper CSV (max abs diff over S1/ST and CIs)",
                       "pass": bool(md < 1e-12), "value": md})
        if not all(c["pass"] for c in checks if c["prior"] == pr):
            write(pd.DataFrame(checks), "checks_FAILED.csv")
            sys.exit(f"ABORT: input check failed for {pr}")
        write(t40, f"sobol_gm2_40seed_{SHORT[pr]}.csv")

        R40 = rank_draws(np.asarray(S40["ST_conf_all"]))
        a, b = t10.iloc[:-1].set_index("parameter"), t40.iloc[:-1].set_index("parameter")
        for j, p in enumerate(prob["names"]):
            r10, r40 = int(a.loc[p, "rank"]), int(b.loc[p, "rank"])
            comp.append({"prior": pr, "parameter": p, "ST_10seed": a.loc[p, "ST"], "ST_40seed": b.loc[p, "ST"],
                         "ST_change": b.loc[p, "ST"] - a.loc[p, "ST"],
                         "ST_40_outside_10seed_CI": bool(b.loc[p, "ST"] < a.loc[p, "ST_lo"] or b.loc[p, "ST"] > a.loc[p, "ST_hi"]),
                         "ST_40seed_lo": b.loc[p, "ST_lo"], "ST_40seed_hi": b.loc[p, "ST_hi"],
                         "rank_10seed": r10, "rank_40seed": r40, "rank_change": r40 - r10,
                         "P_rank40_equals_rank40": float(np.mean(R40[:, j] == r40)),
                         "stable_at_40_prespecified": bool(r10 == r40 and np.mean(R40[:, j] == r40) >= 0.95)})
    write(pd.DataFrame(checks), "checks.csv")
    c = pd.DataFrame(comp).sort_values(["prior", "rank_40seed"])
    write(c, "sobol_40seed_vs_10seed.csv")
    print(c[c.rank_40seed.between(1, 6)][["prior", "rank_40seed", "parameter", "rank_10seed", "ST_10seed", "ST_40seed",
                                          "P_rank40_equals_rank40", "stable_at_40_prespecified"]].to_string(index=False))
