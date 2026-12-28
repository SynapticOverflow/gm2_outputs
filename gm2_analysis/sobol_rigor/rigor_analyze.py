"""
rigor_analyze.py -- analysis of the Sobol-rigor runs (Parts B/C). No model evaluations.

Reads OUT_ROOT/{c1_replicates,c3_largeN,c4_dummy,c7_noise_seeds,c8_morris,c9_arms,b1_liver,
b2_milstein,b3_task9,b6_structzero} plus the M3 task10 run C (seedsens_N256) and the exported
paper_inputs, and writes one small CSV per item to OUT_ROOT/analysis/ (refuses to overwrite).

Conventions: ST/S1 = SALib 1.5.2 sobol.analyze (S1 Saltelli 2010, ST Jansen 1999), 95% percentile
CIs from keep_resamples (B=1000). Bootstrap seeds: 8162026 for N=256 designs (= task10 run C),
42 for the single-path large-N runs (= convergence grid). Ranks are by ST, descending, 1 = largest.
"""
import glob
import json
import os
import sys
import warnings

import numpy as np
import pandas as pd
from SALib.analyze.sobol import analyze as sobol_analyze, separate_output_values
from SALib.analyze import morris as morris_an, delta as delta_an, pawn as pawn_an

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rigor_common as rc  # noqa: E402

O = rc.OUT_ROOT
AN = os.environ.get("RIGOR_AN", os.path.join(O, "analysis"))  # new dir per attempt (no overwrite)
PI = "/home1/11502/kartheek_nekkanti/gm2_outputs/results/paper_inputs"
P = rc.PARAM_NAMES
os.makedirs(AN, exist_ok=True)
warnings.filterwarnings("ignore", category=RuntimeWarning)


def write(df, name):
    path = os.path.join(AN, name)
    if os.path.exists(path):
        raise FileExistsError(path)
    df.to_csv(path, index=False)
    print(f"wrote {name} ({len(df)} rows)", flush=True)


def sobol(problem, Y, so, seed=rc.BOOT_SEED, B=rc.BOOT_B):
    Si = sobol_analyze(problem, Y, calc_second_order=so, num_resamples=B, conf_level=0.95,
                       print_to_console=False, keep_resamples=True, seed=seed)
    return {"ST": np.asarray(Si["ST"]), "S1": np.asarray(Si["S1"]),
            "ST_all": np.asarray(Si["ST_conf_all"]), "S1_all": np.asarray(Si["S1_conf_all"])}


def ci(a):
    return np.percentile(a, 2.5, axis=0), np.percentile(a, 97.5, axis=0)


def ranks(st):
    """rank 1 = largest; works on 1-D or 2-D (rows = draws)."""
    st = np.atleast_2d(st)
    order = np.argsort(-st, axis=1, kind="stable")
    r = np.empty_like(order)
    rows = np.arange(st.shape[0])[:, None]
    r[rows, order] = np.arange(1, st.shape[1] + 1)
    return r


def runC(prior):
    X = np.load(os.path.join(rc.SEEDSENS, f"X_{prior}.npy"))
    Y = np.load(os.path.join(rc.SEEDSENS, f"Y_C_mean10_seeds0-9_{prior}.npy"))
    Ym = np.load(os.path.join(rc.SEEDSENS, f"Y_C_mean10_seeds0-9_{prior}_perseed.npy"))
    return X, Y, Ym


def node_hours(pattern):
    tot = 0.0
    for f in glob.glob(pattern):
        tot += rc.jload(f).get("elapsed_s", 0.0)
    return tot / 3600.0


NH = {}
RC_CACHE = {}
prob = {p: rc.problem_for(p) for p in rc.PRIORS}
for pr in rc.PRIORS:
    X, Y, Ym = runC(pr)
    s = sobol(prob[pr], Y, True)
    js = rc.jload(os.path.join(rc.SEEDSENS, f"C_mean10_seeds0-9_{pr}.json"))
    assert np.allclose(s["ST"], js["ST"], rtol=0, atol=1e-12), "run C not reproduced"
    RC_CACHE[pr] = s
print("run C ST reproduced from saved Y (all priors)", flush=True)

# ---------------------------------------------------------------- C1 + C2 + C6
c1_rows, c2_rows, c6_rows = [], [], []
REP = {pr: [] for pr in rc.PRIORS}
for pr in rc.PRIORS:
    for sd in rc.REPLICATE_SAMPLE_SEEDS:
        f = os.path.join(O, "c1_replicates", f"Y_s{sd}_{pr}.npy")
        if os.path.exists(f):
            REP[pr].append(sobol(prob[pr], np.load(f), True))
NH["C1"] = node_hours(os.path.join(O, "c1_replicates", "meta_*.json"))
for pr in rc.PRIORS:
    o = RC_CACHE[pr]; reps = REP[pr]; nrep = len(reps)
    for idx in ("ST", "S1"):
        olo, ohi = ci(o[f"{idx}_all"]); ose = o[f"{idx}_all"].std(axis=0, ddof=1)
        R = np.array([r[idx] for r in reps])
        rse = np.array([r[f"{idx}_all"].std(axis=0, ddof=1) for r in reps])
        rlo = np.array([ci(r[f"{idx}_all"])[0] for r in reps]); rhi = np.array([ci(r[f"{idx}_all"])[1] for r in reps])
        grand = R.mean(axis=0)
        for j, n in enumerate(P):
            c1_rows.append({
                "prior": pr, "index": idx, "parameter": n, "original": o[idx][j], "orig_ci_lo": olo[j], "orig_ci_hi": ohi[j],
                "orig_boot_se": ose[j], "n_replicates": nrep, "rep_mean": grand[j], "rep_sd": R[:, j].std(ddof=1),
                "rep_min": R[:, j].min(), "rep_max": R[:, j].max(),
                "rep_sd_over_orig_boot_se": R[:, j].std(ddof=1) / ose[j] if ose[j] > 0 else np.nan,
                "n_rep_inside_orig_ci": int(np.sum((R[:, j] >= olo[j]) & (R[:, j] <= ohi[j]))),
                "mean_rep_boot_se": rse[:, j].mean(),
                "n_rep_ci_covering_rep_mean": int(np.sum((rlo[:, j] <= grand[j]) & (rhi[:, j] >= grand[j]))),
                "orig_ci_covers_rep_mean": bool(olo[j] <= grand[j] <= ohi[j])})
    # C2 rank probabilities
    sources = {"orig_bootstrap_B1000": o["ST_all"],
               "replicate_point_estimates": np.array([r["ST"] for r in reps]),
               "replicate_bootstraps_pooled": np.vstack([r["ST_all"] for r in reps]),
               "all_bootstraps_pooled": np.vstack([o["ST_all"]] + [r["ST_all"] for r in reps])}
    for src, draws in sources.items():
        rk = ranks(draws)
        for j, n in enumerate(P):
            row = {"prior": pr, "source": src, "n_draws": draws.shape[0], "parameter": n,
                   "rank_original": int(ranks(o["ST"])[0, j]),
                   "P_top2": np.mean(rk[:, j] <= 2), "P_top5": np.mean(rk[:, j] <= 5)}
            for r_ in range(1, 6):
                row[f"P_rank{r_}"] = np.mean(rk[:, j] == r_)
            c2_rows.append(row)
    # C6 index sanity (run C; joint bootstrap -> CI of sums and of ST-S1)
    for lab, res in [("runC_seed20260816", o)] + [(f"replicate_s{sd}", r) for sd, r in zip(rc.REPLICATE_SAMPLE_SEEDS, reps)]:
        sS1, sST = res["S1_all"].sum(1), res["ST_all"].sum(1)
        d_all = res["ST_all"] - res["S1_all"]
        s1lo, s1hi = ci(res["S1_all"]); stlo, sthi = ci(res["ST_all"]); dlo, dhi = ci(d_all)
        base = {"prior": pr, "design": lab, "sum_S1": res["S1"].sum(), "sum_S1_ci_lo": np.percentile(sS1, 2.5),
                "sum_S1_ci_hi": np.percentile(sS1, 97.5), "sum_ST": res["ST"].sum(),
                "sum_ST_ci_lo": np.percentile(sST, 2.5), "sum_ST_ci_hi": np.percentile(sST, 97.5)}
        for j, n in enumerate(P):
            c6_rows.append({**base, "parameter": n, "S1": res["S1"][j], "S1_ci_lo": s1lo[j], "S1_ci_hi": s1hi[j],
                            "ST": res["ST"][j], "ST_ci_lo": stlo[j], "ST_ci_hi": sthi[j],
                            "S1_negative": bool(res["S1"][j] < 0), "S1_ci_entirely_negative": bool(s1hi[j] < 0),
                            "ST_negative": bool(res["ST"][j] < 0), "ST_minus_S1": res["ST"][j] - res["S1"][j],
                            "ST_minus_S1_ci_lo": dlo[j], "ST_minus_S1_ci_hi": dhi[j],
                            "ST_lt_S1_significant": bool(dhi[j] < 0)})
write(pd.DataFrame(c1_rows), "rigor_c1_sample_seed_replicates.csv")
write(pd.DataFrame(c2_rows), "rigor_c2_rank_stability.csv")
write(pd.DataFrame(c6_rows), "rigor_c6_index_sanity.csv")

# ---------------------------------------------------------------- C3 large N
c3 = []
grid = pd.read_csv(os.path.join(PI, "convergence_grid_secondorderFalse.csv"))
for _, g in grid.iterrows():
    c3.append({"prior": g.prior, "N": int(g.N), "n_evals": int(g.n_evals), "parameter": g.parameter, "ST": g.ST,
               "ST_ci_lo": g.ST_lo, "ST_ci_hi": g.ST_hi, "S1": np.nan, "S1_ci_lo": np.nan, "S1_ci_hi": np.nan,
               "source": "convergence_grid_secondorderFalse.csv (job 3596127)"})
for N in (2048, 4096):
    for pr in rc.PRIORS:
        f = os.path.join(O, "c3_largeN", f"Y_N{N}_{pr}.npy")
        if not os.path.exists(f):
            continue
        s = sobol(prob[pr], np.load(f), False, seed=rc.GRID_BOOT_SEED)
        stlo, sthi = ci(s["ST_all"]); s1lo, s1hi = ci(s["S1_all"])
        for j, n in enumerate(P):
            c3.append({"prior": pr, "N": N, "n_evals": N * (len(P) + 2), "parameter": n, "ST": s["ST"][j],
                       "ST_ci_lo": stlo[j], "ST_ci_hi": sthi[j], "S1": s["S1"][j], "S1_ci_lo": s1lo[j],
                       "S1_ci_hi": s1hi[j], "source": "c3_largeN (this run)"})
c3 = pd.DataFrame(c3)
c3["rank"] = c3.groupby(["prior", "N"])["ST"].rank(ascending=False, method="first").astype(int)
write(c3.sort_values(["prior", "N", "rank"]), "rigor_c3_large_n.csv")
NH["C3"] = node_hours(os.path.join(O, "c3_largeN", "meta_*.json"))

# ---------------------------------------------------------------- C4 dummies
c4 = []
for pr in rc.PRIORS:
    f = os.path.join(O, "c4_dummy", f"Y_N256_{pr}.npy")
    if not os.path.exists(f):
        continue
    pb = rc.problem_for(pr, dummies=True)
    s = sobol(pb, np.load(f), True)
    stlo, sthi = ci(s["ST_all"]); s1lo, s1hi = ci(s["S1_all"])
    dj = [pb["names"].index(d) for d in rc.DUMMIES]
    floor_hi = max(sthi[j] for j in dj)
    for j, n in enumerate(pb["names"]):
        c4.append({"prior": pr, "parameter": n, "is_dummy": n in rc.DUMMIES, "ST": s["ST"][j], "ST_ci_lo": stlo[j],
                   "ST_ci_hi": sthi[j], "S1": s["S1"][j], "S1_ci_lo": s1lo[j], "S1_ci_hi": s1hi[j],
                   "dummy_floor_ST_ci_hi": floor_hi,
                   "ST_ci_overlaps_dummy_floor": bool(n not in rc.DUMMIES and stlo[j] <= floor_hi),
                   "runC_ST_same_param": (RC_CACHE[pr]["ST"][P.index(n)] if n in P else np.nan)})
write(pd.DataFrame(c4), "rigor_c4_dummy.csv")
NH["C4"] = node_hours(os.path.join(O, "c4_dummy", "meta_*.json"))

# ---------------------------------------------------------------- C5 estimators (run C samples)
c5 = []
for pr in rc.PRIORS:
    X, Y, _ = runC(pr)
    D, N = len(P), rc.N_MAIN
    Ys = (Y - Y.mean()) / Y.std()  # SALib standardizes Y first; S1 Saltelli 2010 is not shift-invariant
    A, B, AB, BA = separate_output_values(Ys, D, N, True)
    V = np.var(np.r_[A, B])
    f0sq = A.mean() * B.mean()
    est = {}
    for j in range(D):
        ab, ba = AB[:, j], BA[:, j]
        m = (B + ab) / 2
        est.setdefault("S1_saltelli2010_SALib", []).append(np.mean(B * (ab - A)) / V)
        est.setdefault("S1_jansen1999", []).append(1 - 0.5 * np.mean((B - ab) ** 2) / V)
        est.setdefault("S1_sobol1993_saltelli2002", []).append((np.mean(B * ab) - f0sq) / V)
        est.setdefault("S1_janon2014", []).append((np.mean(B * ab) - np.mean(m) ** 2) /
                                                  (np.mean((B ** 2 + ab ** 2) / 2) - np.mean(m) ** 2))
        est.setdefault("S1_saltelli2010_mirror_BA", []).append(np.mean(A * (ba - B)) / V)
        est.setdefault("ST_jansen1999_SALib", []).append(0.5 * np.mean((A - ab) ** 2) / V)
        est.setdefault("ST_homma_saltelli1996", []).append((V - np.mean(A * ab) + f0sq) / V)
        est.setdefault("ST_sobol2007", []).append(np.mean(A * (A - ab)) / V)
        est.setdefault("ST_jansen1999_mirror_BA", []).append(0.5 * np.mean((B - ba) ** 2) / V)
    assert np.allclose(est["ST_jansen1999_SALib"], RC_CACHE[pr]["ST"], atol=1e-10)
    assert np.allclose(est["S1_saltelli2010_SALib"], RC_CACHE[pr]["S1"], atol=1e-10)
    # moment-independent measures on the 2N independent base points (A and B rows)
    step = 2 * D + 2
    rows_AB = np.r_[np.arange(0, len(Y), step), np.arange(step - 1, len(Y), step)]
    dl = delta_an.analyze(prob[pr], X[rows_AB], Y[rows_AB], num_resamples=200, seed=rc.BOOT_SEED, print_to_console=False)
    pw = pawn_an.analyze(prob[pr], X[rows_AB], Y[rows_AB], S=10, seed=rc.BOOT_SEED, print_to_console=False)
    est["delta_borgonovo_2N_base_points"] = list(dl["delta"])
    est["S1_delta_module_2N_base_points"] = list(dl["S1"])
    est["pawn_median_2N_base_points"] = list(pw["median"])
    for k, v in est.items():
        v = np.asarray(v, float)
        rk = ranks(v)[0]
        for j, n in enumerate(P):
            c5.append({"prior": pr, "estimator": k, "family": k.split("_")[0], "parameter": n, "value": v[j],
                       "rank": int(rk[j])})
c5 = pd.DataFrame(c5)
for fam in ("S1", "ST"):
    sub = c5[c5.family == fam]
    spread = sub.groupby(["prior", "parameter"])["value"].agg(lambda x: x.max() - x.min())
    c5.loc[c5.family == fam, "max_minus_min_across_variance_estimators_same_param"] = \
        c5[c5.family == fam].set_index(["prior", "parameter"]).index.map(spread).values
write(c5, "rigor_c5_estimators.csv")

# ---------------------------------------------------------------- C7 noise-seed count
c7 = []
for pr in rc.PRIORS:
    f = os.path.join(O, "c7_noise_seeds", f"Yperseed_seeds10-39_{pr}.npy")
    if not os.path.exists(f):
        continue
    Y40 = np.hstack([runC(pr)[2], np.load(f)])
    assert Y40.shape[1] == 40
    st40 = sobol(prob[pr], Y40.mean(1), True, B=10)["ST"]
    top5 = list(np.argsort(-RC_CACHE[pr]["ST"])[:5])
    for K in (5, 10, 20, 40):
        subs = [list(range(i, i + K)) for i in range(0, 40, K)]
        STs = np.array([sobol(prob[pr], Y40[:, s].mean(1), True, B=10)["ST"] for s in subs])
        if K == 10:
            assert np.allclose(STs[0], RC_CACHE[pr]["ST"], atol=1e-12)
        top5_same = np.mean([set(np.argsort(-x)[:5]) == set(top5) for x in STs])
        for j in top5:
            c7.append({"prior": pr, "K_noise_seeds": K, "n_disjoint_subsets": len(subs), "parameter": P[j],
                       "runC_rank": int(ranks(RC_CACHE[pr]["ST"])[0, j]), "ST_mean_over_subsets": STs[:, j].mean(),
                       "ST_sd_over_subsets": STs[:, j].std(ddof=1) if len(subs) > 1 else np.nan,
                       "ST_min": STs[:, j].min(), "ST_max": STs[:, j].max(), "ST_K40": st40[j],
                       "max_abs_dev_from_K40": np.max(np.abs(STs[:, j] - st40[j])),
                       "frac_subsets_same_top5_set_as_runC": top5_same})
write(pd.DataFrame(c7), "rigor_c7_noise_seed_count.csv")
NH["C7"] = node_hours(os.path.join(O, "c7_noise_seeds", "meta_*.json"))

# ---------------------------------------------------------------- C8 Morris
c8 = []
for pr in rc.PRIORS:
    f = os.path.join(O, "c8_morris", f"Y_r50_{pr}.npy")
    if not os.path.exists(f):
        continue
    X = np.load(os.path.join(O, "c8_morris", f"X_r50_{pr}.npy"))
    Mo = morris_an.analyze(prob[pr], X, np.load(f), num_resamples=1000, conf_level=0.95,
                           num_levels=4, seed=rc.BOOT_SEED, print_to_console=False)
    mus = np.asarray(Mo["mu_star"]); rk_m = ranks(mus)[0]; st = RC_CACHE[pr]["ST"]; rk_s = ranks(st)[0]
    rho = pd.Series(mus).corr(pd.Series(st), method="spearman")
    for j, n in enumerate(P):
        c8.append({"prior": pr, "parameter": n, "mu": Mo["mu"][j], "mu_star": mus[j],
                   "mu_star_conf95": Mo["mu_star_conf"][j], "sigma": Mo["sigma"][j],
                   "sigma_over_mu_star": Mo["sigma"][j] / mus[j] if mus[j] > 0 else np.nan,
                   "rank_mu_star": int(rk_m[j]), "sobol_ST_runC": st[j], "rank_sobol_ST": int(rk_s[j]),
                   "abs_rank_diff": int(abs(rk_m[j] - rk_s[j])),
                   "top5_membership_differs": bool((rk_m[j] <= 5) != (rk_s[j] <= 5)),
                   "zero_status_differs": bool((mus[j] == 0) != (st[j] == 0)),
                   "flag_disagreement": bool(((rk_m[j] <= 5) != (rk_s[j] <= 5)) or ((mus[j] == 0) != (st[j] == 0))
                                             or (abs(rk_m[j] - rk_s[j]) > 2 and min(rk_m[j], rk_s[j]) <= 9)),
                   "spearman_mu_star_vs_ST": rho})
write(pd.DataFrame(c8), "rigor_c8_morris.csv")
NH["C8"] = node_hours(os.path.join(O, "c8_morris", "meta_*.json"))

# ---------------------------------------------------------------- C9 arms
c9 = []
for arm in ("tri_modal", "aav_mono", "untreated"):
    for pr in rc.PRIORS:
        if arm == "tri_modal":
            Y = runC(pr)[1]; s = RC_CACHE[pr]
        else:
            f = os.path.join(O, "c9_arms", f"Y_{arm}_{pr}.npy")
            if not os.path.exists(f):
                continue
            Y = np.load(f); s = sobol(prob[pr], Y, True)
        stlo, sthi = ci(s["ST_all"]); s1lo, s1hi = ci(s["S1_all"]); rk = ranks(s["ST"])[0]
        for j, n in enumerate(P):
            c9.append({"arm": arm, "prior": pr, "parameter": n, "ST": s["ST"][j], "ST_ci_lo": stlo[j],
                       "ST_ci_hi": sthi[j], "S1": s["S1"][j], "S1_ci_lo": s1lo[j], "S1_ci_hi": s1hi[j],
                       "rank": int(rk[j]), "Y_mean": Y.mean(), "Y_sd": Y.std(ddof=1),
                       "endpoint": "Tay-Sachs brain GM2 (nmol/g) day 365, mean over noise seeds 0-9",
                       "arm_definition": {"tri_modal": "run_single: SRT 3 mg/d + AAV dose=t4_dose_total (day 30) + FUS days 30/60/90 (task10 run C)",
                                          "aav_mono": "SRT 0, AAV dose=t4_dose_total (day 30), no FUS",
                                          "untreated": "SRT 0, AAV 0, no FUS"}[arm]})
write(pd.DataFrame(c9), "rigor_c9_arms.csv")
NH["C9"] = node_hours(os.path.join(O, "c9_arms", "meta_*.json"))

# ---------------------------------------------------------------- B1 liver
f = glob.glob(os.path.join(O, "b1_liver", "b1_liver_*seeds.json"))
if f:
    J = rc.jload(f[0]); df = pd.DataFrame(J["rows"]); b1 = []
    for (mn, arm), g in df.groupby(["model", "arm"]):
        base_l = J["params"][mn]["baseline_gm2_liver"]; base_b = J["params"][mn]["baseline_gm2_brain"]
        for var, b0 in (("gm2_liver", base_l), ("gm2_brain", base_b)):
            for d in (30, 90, 180, 365):
                v = g[f"{var}_d{d}"].to_numpy()
                b1.append({"model": mn, "sigma_g": J["params"][mn]["sigma_g"], "arm": arm, "state": var, "day": d,
                           "n": len(v), "initial": b0, "mean": v.mean(), "SD": v.std(ddof=1), "CV": v.std(ddof=1) / v.mean(),
                           "median": np.median(v), "p5": np.percentile(v, 5), "p95": np.percentile(v, 95),
                           "frac_above_initial": np.mean(v > b0), "path_max_over_seeds": g[f"{var}_max"].max(),
                           "path_min_over_seeds": g[f"{var}_min"].min()})
    write(pd.DataFrame(b1), "rigor_b1_liver_noise.csv")
    NH["B1"] = J["elapsed_s"] / 3600

# ---------------------------------------------------------------- B2 Milstein
f = os.path.join(O, "b2_milstein", "b2_milstein_test.json")
if os.path.exists(f):
    J = rc.jload(f); b2 = []
    b2.append({"test": "T1_bit_identical", "passed": J["T1_bit_identical"]["passed"],
               "detail": json.dumps(J["T1_bit_identical"]["per_case"])})
    t2 = J["T2_formula"]
    b2.append({"test": "T2_formula", "passed": t2["passed"], "detail": json.dumps({k: v for k, v in t2.items() if k != "passed"})})
    for k, v in J["T3_gbm"].items():
        if k != "passed":
            b2.append({"test": f"T3_gbm_{k}", "passed": v["passed"], "detail": json.dumps(
                {"slope": v["slope"], "dts": v["dts"], "strong_err": v["strong_err_mean_abs"]})})
    for k, v in J["T4_full_model"]["summary"].items():
        arm, var, d, lab = k.split("|")
        b2.append({"test": "T4_full_model", "passed": J["T4_full_model"]["passed"], "arm": arm, "state": var,
                   "day": int(d[1:]), "scheme_vs_euler_dt0.0125": lab, **{kk: (json.dumps(vv) if isinstance(vv, list) else vv)
                                                                          for kk, vv in v.items()}})
    write(pd.DataFrame(b2), "rigor_b2_milstein.csv")
    NH["B2"] = J["elapsed_s"] / 3600

# ---------------------------------------------------------------- B3 task9 prose
f = os.path.join(O, "b3_task9", "external_benchmark_m3_generated.json")
if os.path.exists(f):
    J = rc.jload(f)
    stale = ["recovers above baseline", "0.01*G_B", "RECOVERS", "HIGH-VARIANCE", "every one of the 10 seeds"]
    b3 = []
    for k, c in J["comparisons"].items():
        txt = c["agreement_assessment"]
        b3.append({"comparison": k, "model": J["run_meta"]["model_file"], "generated_assessment": txt,
                   "stale_v2_phrases_present": ";".join(p for p in stale if p in json.dumps(c)) or "none",
                   "model_output_json": json.dumps(c["model_output"])[:4000]})
    write(pd.DataFrame(b3), "rigor_b3_task9_prose.csv")

# ---------------------------------------------------------------- B5 saturation table check
sat = rc.jload(os.path.join(rc.RUNDIR, "data", "saturation_sweep_redesigned_v3.json"))["primary"]
k = np.array(sat["k_values"]); raw = np.array(sat["raw"]); i06 = int(np.argmin(np.abs(k - 0.06)))
exp = pd.read_csv(os.path.join(PI, "saturation_sweep_redesigned.csv"))
rng = np.random.default_rng(20261119); Bb = 10000; n = raw.shape[1]
idx = rng.integers(0, n, size=(Bb, n)); base_b = raw[i06][idx].mean(1)
rec = []
for j in np.argsort(k):
    pct_b = 100 * (raw[j][idx].mean(1) - base_b) / base_b
    rec.append({"k": k[j], "mean": raw[j].mean(), "SD": raw[j].std(ddof=1), "n": n,
                "pct_change_vs_k0.06": 100 * (raw[j].mean() - raw[i06].mean()) / raw[i06].mean(),
                "ci_lo": np.percentile(pct_b, 2.5), "ci_hi": np.percentile(pct_b, 97.5)})
re = pd.DataFrame(rec).drop_duplicates("k").reset_index(drop=True)
b5 = [{"check": "required columns present (k, mean, SD, pct change vs k=0.06, CI)",
       "result": all(c in exp.columns for c in ["k", "mean", "SD", "pct_change_vs_k0.06", "ci_lo", "ci_hi"]),
       "detail": ",".join(exp.columns)},
      {"check": "row count / unique k", "result": len(exp) == len(re) == exp.k.nunique(),
       "detail": f"exported {len(exp)}, recomputed {len(re)}, unique k {exp.k.nunique()}"},
      {"check": "k values equal", "result": bool(np.allclose(exp.k, re.k, rtol=1e-6, atol=0)),
       "detail": f"max rel diff {np.max(np.abs(exp.k - re.k) / re.k):.2e} (CSV stores k to 7 significant digits)"},
      {"check": "row at k=0.06 has pct change 0 and CI [0,0]",
       "result": bool(np.allclose(exp.loc[np.isclose(exp.k, 0.06), ["pct_change_vs_k0.06", "ci_lo", "ci_hi"]].to_numpy(), 0.0)),
       "detail": exp.loc[np.isclose(exp.k, 0.06)].to_dict("records").__repr__()},
      {"check": "SD uses ddof=1, n=50 realizations (CRN across k)", "result": bool((exp.n == 50).all()), "detail": ""}]
for c in ["mean", "SD", "pct_change_vs_k0.06", "ci_lo", "ci_hi"]:
    d = np.max(np.abs(exp[c].to_numpy() - re[c].to_numpy()))
    b5.append({"check": f"column {c} matches independent recompute from saturation_sweep_redesigned_v3.json raw",
               "result": bool(d < 1e-8 * max(1.0, np.max(np.abs(re[c])))), "detail": f"max abs diff {d:.3e}"})
write(pd.DataFrame(b5), "rigor_b5_saturation_verify.csv")

# ---------------------------------------------------------------- B6 +-50%
f = glob.glob(os.path.join(O, "b6_structzero", "b6_pm50_*seeds.json"))
if f:
    J = rc.jload(f[0]); df = pd.DataFrame(J["rows"])
    states = [c.split("__")[0] for c in df.columns if c.endswith("__identical")]
    b6 = []
    for (setting, arm), g in df.groupby(["setting", "arm"], sort=False):
        row = {"setting": setting, "arm": arm, "n_seeds": len(g),
               "gm2_brain_path_bit_identical_all_seeds": bool(g["gm2_brain__identical"].all()),
               "gm2_brain_d365_max_abs_diff": g["gm2_brain__max_abs_diff"].max(),
               "states_changed": ";".join(s for s in states if not g[f"{s}__identical"].all()),
               "states_bit_identical": ";".join(s for s in states if g[f"{s}__identical"].all())}
        for s in ("inflammation", "damage", "bayley_motor_composite", "bayley_cognitive_composite",
                  "quality_of_life", "seizures_week", "respiratory", "gm2_liver"):
            row[f"{s}_d365_nominal_mean"] = g[f"{s}__d365_nominal"].mean()
            row[f"{s}_d365_mean_diff"] = g[f"{s}__d365_diff"].mean()
            row[f"{s}_path_max_abs_diff"] = g[f"{s}__max_abs_diff"].max()
        b6.append(row)
    write(pd.DataFrame(b6), "rigor_b6_structzero_pm50.csv")
    NH["B6"] = J["elapsed_s"] / 3600

rc.save_new(os.path.join(AN, "node_hours_from_meta.json"), NH)
print("node-hours (wall-clock on 1 node, from step metadata):", json.dumps(NH, indent=1))
