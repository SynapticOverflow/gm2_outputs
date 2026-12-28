"""
export_paper_inputs.py LABEL RUNDIR EXTRAS OUTDIR

Writes the paper-input CSVs (prompt #3, Step 3) for one model from finished script outputs only.
LABEL: "M3" (primary) or "M1" (v3 default). RUNDIR: the staged rundir holding data/ and seedsens_N256/.
EXTRAS: extras_paper.py output dir. Every number is read from a run output; nothing is typed in.
Krabbe is dropped from every cross-disease output (nine diseases).
"""
import glob, hashlib, importlib, itertools, json, math, os, subprocess, sys
import numpy as np
import pandas as pd

LABEL, RUNDIR, EXTRAS, OUT = sys.argv[1], *map(os.path.abspath, sys.argv[2:5])
D = os.path.join(RUNDIR, "data")
SS = os.path.join(RUNDIR, "seedsens_N256")
REPO = "/home1/11502/kartheek_nekkanti/gm2_outputs"
SWEEP = "/scratch/11502/kartheek_nekkanti/gm2_v3_outputs/variability_sweep"
SELECT = "/scratch/11502/kartheek_nekkanti/gm2_v3_outputs/primary_select/selection.json"
MODMOD = {"M3": "gm2_model_v3_m3", "M1": "gm2_model_v3"}[LABEL]
VARIANT_DESC = {"M3": "M3 = gm2_model_v3_m3.py (v3 with sigma_g 0.01; Step-1 rule selection)",
                "M1": "M1 = gm2_model_v3.py (v3 default, sigma_g 0.06)"}[LABEL]
sys.path.insert(0, RUNDIR)
os.chdir(RUNDIR)
sdv2 = importlib.import_module("sobol_driver_v2")
sdl = importlib.import_module("sobol_driver_lsd")
from lsd_disease_params import DISEASE_FACTS  # noqa: E402

SCEN = {"as_documented": "asdocumented", "equal_width": "equalwidth", "tier1_promotion": "tier1promoted"}
NINE = ["tay-sachs", "sandhoff", "pompe", "gm1_infantile", "mps1_hurler", "mld_late_infantile",
        "cln2", "niemann_pick_c", "fabry"]
ENZ_SYNTH = {"gm2_synth", "vmax_brain", "km_brain"}
# paper's enzyme-kinetics class (user, 2026-11-19): synthesis, catalytic decay, catalytic capacity,
# Michaelis constant, expression rate
ENZ_KIN = ["gm2_synth", "k_T4_decay", "vmax_brain", "km_brain", "k_T4_payload"]
DAYS = [45, 90, 180, 365]
README = []
J = lambda p: json.load(open(p))
os.makedirs(OUT, exist_ok=True)


def write(df, name, what, src, seeds, n):
    df.to_csv(os.path.join(OUT, name), index=False)
    README.append(f"| `{name}` | {what} | {src} | {seeds} | {n} | {LABEL} |")


def fsuf(day):
    return "" if day == 365 else f"_day{day}"


def tiers(sc):
    b = np.array(sdv2.make_bounds(sc))
    hw = (b[:, 1] - b[:, 0]) / (b[:, 1] + b[:, 0])
    return [1 if abs(h - sdv2.TIER1_HALF_WIDTH) < 1e-12 else 2 for h in hw]


def sobol_table(js, sc):
    df = pd.DataFrame({"parameter": js["names"], "S1": js["S1"], "S1_lo": js["S1_ci_lo_2.5"], "S1_hi": js["S1_ci_hi_97.5"],
                       "ST": js["ST"], "ST_lo": js["ST_ci_lo_2.5"], "ST_hi": js["ST_ci_hi_97.5"], "tier": tiers(sc)})
    df["rank"] = df["ST"].rank(ascending=False, method="first").astype(int)
    df = df.sort_values("rank")
    tot = pd.DataFrame([{"parameter": "SUM", "S1": df.S1.sum(), "ST": df.ST.sum()}])
    return pd.concat([df, tot], ignore_index=True)


# 1, 2 -------------------------------------------------------------------------------------------
for sc, s in SCEN.items():
    c = J(f"{SS}/C_mean10_seeds0-9_{sc}.json")
    write(sobol_table(c, sc), f"sobol_gm2_14param_{s}.csv",
          f"14-param Sobol, Y = mean of day-365 brain GM2 over noise seeds 0-9 (CRN), {sc} prior; 95% percentile bootstrap CIs (B=1000, seed 8162026); last row = sums",
          "task10_seed_sensitivity.py run C", "noise 0-9; sample seed 20260816", f"N=256, D=14, {c['n_evals_rows']} rows x 10 seeds")
    a = J(f"{SS}/A_seed42_{sc}.json")
    write(sobol_table(a, sc), f"sobol_gm2_singlepath_seed42_{s}.csv",
          f"14-param Sobol, single noise path seed 42, {sc} prior; same CI method; last row = sums",
          "task10_seed_sensitivity.py run A", "noise 42; sample seed 20260816", f"N=256, D=14, {a['n_evals_rows']} rows")

# 3 ----------------------------------------------------------------------------------------------
cf = pd.DataFrame(J(f"{EXTRAS}/convergence_full.json"))
for so in (False, True):
    d = cf[cf.calc_second_order == so][["prior", "N", "n_evals", "parameter", "ST", "se", "ST_lo", "ST_hi"]]
    write(d, f"convergence_grid_secondorder{so}.csv",
          f"Sobol ST convergence, all 14 params, three priors, calc_second_order={so}; se = SD of B=1000 bootstrap ST, CI percentile",
          "extras_paper.py convfull (task2/2c protocol, fixed sample seed 20260816)", "noise 42; sample seed 20260816; bootstrap seed 42",
          "N = 64,128,256,512,1024")

# 4 ----------------------------------------------------------------------------------------------
sr = J(f"{EXTRAS}/seed_robustness.json")
rows = []
for r in sr["per_seed"]:
    if r["seed"] == 7 and r["source"] == "A_seed json":
        continue  # seed 7 = C column 7 (checked identical in seed7_check)
    for p, v in r["ST"].items():
        rows.append({"prior": r["prior"], "seed": r["seed"], "source": r["source"], "parameter": p, "ST": v})
ps = pd.DataFrame(rows)
assert ps.groupby("prior").seed.nunique().eq(15).all()
write(ps, "seed_robustness_15seeds.csv",
      f"single-seed Sobol ST for 15 distinct noise seeds (0-9 from run-C per-seed Y, 42/101/2024/31337/90210 from run A); seed 7 run-A vs C-column max|dY| = {max(sr['seed7_check'].values())}",
      "extras_paper.py seeds (task10 outputs)", "0-9, 42, 101, 2024, 31337, 90210", "N=256, D=14 per seed")
summ = ps.groupby(["prior", "parameter"]).ST.agg(mean="mean", SD=lambda x: x.std(ddof=1), min="min", max="max").reset_index()
write(summ, "seed_robustness_summary.csv", "mean/SD(ddof 1)/min/max of ST over the 15 seeds", "from seed_robustness_15seeds.csv", "15 seeds", "15")
hs = []
for prior in SCEN:
    h = {x["half"]: x for x in sr["half_split"] if x["prior"] == prior}
    for p in sdv2.PARAM_NAMES:
        a, b = h["seeds0-4"], h["seeds5-9"]
        hs.append({"prior": prior, "parameter": p, "ST_seeds0_4": a["ST"][p], "lo_0_4": a["ST_lo"][p], "hi_0_4": a["ST_hi"][p],
                   "ST_seeds5_9": b["ST"][p], "lo_5_9": b["ST_lo"][p], "hi_5_9": b["ST_hi"][p], "diff": a["ST"][p] - b["ST"][p]})
hs = pd.DataFrame(hs)
hs["rank_0_4"] = hs.groupby("prior").ST_seeds0_4.rank(ascending=False, method="first").astype(int)
hs["rank_5_9"] = hs.groupby("prior").ST_seeds5_9.rank(ascending=False, method="first").astype(int)
write(hs, "seed_robustness_halfsplit.csv", "Sobol on mean Y over seeds 0-4 vs seeds 5-9 (same X); 95% percentile CIs",
      "extras_paper.py seeds", "0-4 vs 5-9", "N=256, D=14")

# 5 ----------------------------------------------------------------------------------------------
rows = []
for sc in SCEN:
    c = J(f"{SS}/C_mean10_seeds0-9_{sc}.json")
    for x in c["S2_pairs"]:
        rows.append({"prior": sc, "pair": f"{x['pair'][0]} x {x['pair'][1]}", "S2": x["S2"],
                     "S2_lo": x["S2"] - x["S2_conf"], "S2_hi": x["S2"] + x["S2_conf"]})
s2 = pd.DataFrame(rows).sort_values(["prior", "S2"], ascending=[True, False]).groupby("prior").head(10)
write(s2, "second_order_top_pairs.csv", "top-10 second-order S2 per prior (run C); CI = S2 +- SALib S2_conf (symmetric normal approx., the only S2 CI SALib stores)",
      "task10_seed_sensitivity.py run C", "noise 0-9", "N=256, D=14")

# 6, 7, 16 --------------------------------------------------------------------------------------
cd, dist = [], []
LSDF = {"as_documented": "sobol_lsd_{d}.json", "equal_width": "sobol_lsd_{d}_equal_width.json",
        "tier1_promotion": "sobol_lsd_{d}_tier1_promotion.json"}
for sc, pat in LSDF.items():
    for dis in NINE:
        js = J(os.path.join(D, pat.format(d=dis)))
        st, conf, nm = np.array(js["ST"]), np.array(js["ST_conf"]), js["names"]
        i = int(np.argmax(st)); e = nm.index("k_T4_entry"); g = nm.index("fus_entry_gain_scale")
        cd.append({"disease": dis, "prior": sc, "N": js["n_evals"] // 16, "n_evals": js["n_evals"],
                   "dominant_parameter": nm[i], "ST_dom": st[i], "ST_dom_lo": st[i] - conf[i], "ST_dom_hi": st[i] + conf[i],
                   "ST_entry_rate": st[e], "ST_entry_lo": st[e] - conf[e], "ST_entry_hi": st[e] + conf[e],
                   "ST_fus_gain": st[g], "tmax": js["tmax_days"],
                   "second_parameter": nm[int(np.argsort(-st)[1])], "ST_second": float(np.sort(st)[-2])})
        Y = np.array(js["Y_raw"])
        qs = [0, 1, 5, 10, 25, 50, 75, 90, 95, 99, 100]
        for q, v in zip(qs, np.percentile(Y, qs)):
            dist.append({"disease": dis, "prior": sc, "kind": "quantile", "x": q, "value": v})
        from scipy.stats import gaussian_kde
        grid = np.linspace(Y.min(), Y.max(), 128)
        for x, v in zip(grid, gaussian_kde(Y)(grid)):
            dist.append({"disease": dis, "prior": sc, "kind": "kde_density", "x": x, "value": v})
        dist.append({"disease": dis, "prior": sc, "kind": "mean", "x": None, "value": Y.mean()})
        dist.append({"disease": dis, "prior": sc, "kind": "sd", "x": None, "value": Y.std()})
        dist.append({"disease": dis, "prior": sc, "kind": "n", "x": None, "value": len(Y)})
cd = pd.DataFrame(cd)
write(cd, "crossdisease_nine.csv", "cross-disease Sobol (first+total order, calc_second_order=False), nine diseases (Krabbe dropped); CI = ST +- SALib ST_conf (symmetric, the only CI these runs store)",
      "run_lsd_as_documented.py (as_documented), task6_cross_disease.py (other two)", "noise 42; SALib default sample seed", "per-disease N (archived), 16N evals")
sm = []
for sc in SCEN:
    s = cd[cd.prior == sc]; ts = s[s.disease == "tay-sachs"].dominant_parameter.iloc[0]
    sm.append({"prior": sc, "n_diseases": len(s),
               "enzyme_kinetics_class": "|".join(ENZ_KIN),
               "n_enzyme_kinetics_dominant": int(s.dominant_parameter.isin(ENZ_KIN).sum()),
               "exceptions_enzyme_kinetics": "; ".join(
                   f"{r.disease}({r.dominant_parameter}, ST={r.ST_dom:.3f})" for r in s.itertuples() if r.dominant_parameter not in ENZ_KIN) or "none",
               "enzyme_synthesis_narrow_set": "gm2_synth|vmax_brain|km_brain",
               "n_enzyme_synthesis_narrow_dominant": int(s.dominant_parameter.isin(ENZ_SYNTH).sum()),
               "tay_sachs_dominant": ts, "diseases_differing_from_tay_sachs": "; ".join(
                   f"{r.disease}({r.dominant_parameter})" for r in s.itertuples() if r.dominant_parameter != ts),
               "dominant_not_separated_from_second": "; ".join(
                   f"{r.disease}({r.dominant_parameter} {r.ST_dom:.3f} vs {r.second_parameter} {r.ST_second:.3f})"
                   for r in s.itertuples() if r.ST_dom_lo <= r.ST_second) or "none",
               "dominant_by_disease": "; ".join(f"{r.disease}:{r.dominant_parameter}" for r in s.itertuples())})
write(pd.DataFrame(sm), "crossdisease_dominant_summary.csv",
      "per prior: how many of nine diseases have a dominant (max ST) parameter in the paper's enzyme-kinetics class (gm2_synth, k_T4_decay, vmax_brain, km_brain, k_T4_payload), exceptions; also the narrow enzyme/synthesis set; dominant not separated = ST_dom - ST_conf <= second ST",
      "from crossdisease_nine.csv", "noise 42", "9 diseases")
write(pd.DataFrame(dist), "raw_output_distributions.csv",
      "raw Sobol outputs Y (day-t_max brain GM2) per disease and prior: quantiles, Gaussian KDE on 128-point grid, mean, SD, n",
      "Y_raw in sobol_lsd_*.json", "noise 42", "16N per disease")
M = importlib.import_module(MODMOD)
dp = []
for dis in NINE:
    b = sdl.get_disease_baseline(dis); f = DISEASE_FACTS[dis]
    js = J(os.path.join(D, f"sobol_lsd_{dis}.json"))
    dp.append({"disease": dis, "enzyme": f["enzyme"], "T_dis_days": f["t_ref_days"],
               "scale_s": DISEASE_FACTS["tay-sachs"]["t_ref_days"] / f["t_ref_days"],
               "t_max": sdl.eval_day_for(dis), "base_N": js["n_evals"] // 16,
               "gm2_synth": b["gm2_synth"], "vmax_brain": b["vmax_brain"], "vmax_liver": b["vmax_liver"],
               "inf_threshold": b["inf_threshold"], "source": f["source"]})
write(pd.DataFrame(dp), "disease_parameterizations_nine.csv", "nine-disease parameterization (s = 730/T_dis; t_max = max(60, T_dis/2))",
      "lsd_disease_params.py + sobol_driver_lsd.eval_day_for", "-", "-")

# 8, 9 -------------------------------------------------------------------------------------------
NAME = {(0, 0, 0): "untreated", (1, 0, 0): "SRT", (0, 1, 0): "AAV", (0, 0, 1): "FUS", (1, 1, 0): "SRT+AAV",
        (1, 0, 1): "SRT+FUS", (0, 1, 1): "AAV+FUS", (1, 1, 1): "tri-modal"}
fa = []
for day in DAYS:
    f = J(os.path.join(D, f"factorial_arms_shapley{fsuf(day)}.json"))
    for a in f["arms"]:
        k = (a["SRT"], a["AAV"], a["FUS"])
        fa.append({"day": day, "arm_code_FUS_AAV_SRT": f"{a['FUS']}{a['AAV']}{a['SRT']}", "SRT": a["SRT"], "AAV": a["AAV"],
                   "FUS": a["FUS"], "arm_name": NAME[k], "n_seeds": f["n_seeds"], "mean_burden": a["mean_burden"],
                   "SD": a["std_burden"], "median": float(np.median(a["raw_burden"]))})
write(pd.DataFrame(fa), "factorial_8arms.csv", "8-arm factorial brain GM2 (nmol/g) at days 45/90/180/365; code = FUS,AAV,SRT bits; SD ddof 1",
      "factorial_arms_shapley.py", "0-199 (CRN across arms)", "200 per arm")
sc_ = J(os.path.join(D, "shapley_with_ci.json"))
st = []
for day in DAYS:
    f = J(os.path.join(D, f"factorial_arms_shapley{fsuf(day)}.json"))
    tot = f["total_benefit"]
    for t in ("SRT", "AAV", "FUS"):
        x = sc_[f"day{day}"][t]
        st.append({"day": day, "untreated_burden": f["no_treatment_burden"], "total_benefit": tot, "treatment": t,
                   "shapley_nmol_g": x["point_estimate"], "ci_lo": x["ci95_lo"], "ci_hi": x["ci95_hi"],
                   "bootstrap_se": x["bootstrap_se"], "share_pct": 100 * x["point_estimate"] / tot})
write(pd.DataFrame(st), "shapley_timecourse.csv",
      "exact Shapley of tri-modal benefit (untreated - arm) per day; CI = joint percentile bootstrap of 200 seeds (B=1000, seed 42); share = Shapley / point total",
      "factorial_arms_shapley.py + task5_paired_contrasts.py", "0-199", "200")
f = J(os.path.join(D, "factorial_arms_shapley.json")); v = f["characteristic_function_v"]
key = lambda S: ",".join(sorted(S)) if S else "none"
orows = []
for perm in itertools.permutations(("SRT", "AAV", "FUS")):
    S = set(); r = {"ordering": " > ".join(perm)}
    for p in perm:
        r[f"marginal_{p}"] = v[key(S | {p})] - v[key(S)]; S |= {p}
    orows.append(r)
write(pd.DataFrame(orows), "shapley_orderings_day365.csv", "marginal contribution of each treatment in each of the 6 entry orders (day 365); Shapley = average",
      "factorial_arms_shapley.py characteristic_function_v", "0-199", "200")

# 10 ---------------------------------------------------------------------------------------------
pc = J(os.path.join(D, "paired_contrasts.json"))
u365 = J(os.path.join(D, "factorial_arms_shapley.json"))["no_treatment_burden"]
delta = 0.01 * u365
rows = []
for day in DAYS:
    for k, x in pc[f"day{day}"].items():
        lo, hi = x["ci95_lo"], x["ci95_hi"]
        verdict = "equivalent" if (lo >= -delta and hi <= delta) else ("different" if (lo > delta or hi < -delta) else "inconclusive")
        rows.append({"day": day, "contrast": k, "mean_difference": x["mean_paired_diff"], "CI_lo": lo, "CI_hi": hi,
                     "CI_excludes_zero": bool(lo > 0 or hi < 0), "delta": delta, "verdict": verdict, "n_pairs": x["n_pairs"]})
write(pd.DataFrame(rows), "paired_contrasts.csv",
      f"paired contrasts (percentile bootstrap, 200 seed pairs, B=1000, seed 42); delta = 1% of untreated day-365 mean = {delta:.4f} nmol/g; "
      "equivalent: CI inside [-delta, delta]; different: CI entirely outside it; else inconclusive",
      "task5_paired_contrasts.py", "0-199", "200 pairs")

# 11 ---------------------------------------------------------------------------------------------
R = os.path.join(D, "refined_dt0.05")
fr, sh = [], []
for dt, pat in ((0.2, os.path.join(D, "factorial_arms_shapley{s}.json")), (0.05, os.path.join(R, "factorial_arms_shapley_dt0.05{s}.json"))):
    for day in DAYS:
        f = J(pat.format(s=fsuf(day)))
        for a in f["arms"]:
            fr.append({"source": "factorial (200 seeds)", "dt": dt, "day": day, "arm": NAME[(a["SRT"], a["AAV"], a["FUS"])],
                       "mean": a["mean_burden"], "SD": a["std_burden"], "n": f["n_seeds"]})
        for t in ("SRT", "AAV", "FUS"):
            sh.append({"dt": dt, "day": day, "treatment": t, "shapley": f["shapley_benefit"][t],
                       "share_pct": 100 * f["shapley_benefit"][t] / f["total_benefit"], "total_benefit": f["total_benefit"]})
    swc = J(os.path.join(D, "shapley_with_ci.json") if dt == 0.2 else os.path.join(R, "shapley_with_ci_dt0.05.json"))
    for r in sh:
        if r["dt"] == dt:
            x = swc[f"day{r['day']}"][r["treatment"]]; r["ci_lo"], r["ci_hi"] = x["ci95_lo"], x["ci95_hi"]
lad = J(os.path.join(R, "diagnostic_dt_convergence_ensemble.json"))
for dk, arms in lad["results"].items():
    for arm, dts in arms.items():
        for dt, x in dts.items():
            fr.append({"source": "diag dt ladder (seeds 0-199)", "dt": float(dt), "day": int(dk.replace("day", "")), "arm": arm,
                       "mean": x["mean"], "SD": float(np.std(x["raw"], ddof=1)) if "raw" in x else None, "n": len(x.get("raw", []))})
write(pd.DataFrame(fr), "dt_refinement_factorial.csv", "factorial arm means/SD at dt 0.2 vs 0.05 (+ diagnostic ladder dt 0.2..0.0125)",
      "factorial_arms_shapley(_dt005).py, diag_dt_convergence_dt005.py", "0-199", "200")
write(pd.DataFrame(sh), "dt_refinement_shapley.csv", "Shapley values/shares at dt 0.2 vs 0.05 with bootstrap CIs",
      "factorial_arms_shapley(_dt005).py + task5_paired_contrasts(_dt005).py", "0-199", "200")

# 12 ---------------------------------------------------------------------------------------------
gm = J(os.path.join(RUNDIR, "fus_gain_mapping.json"))
rows = [{"row": "region", "region": r["region"], "T": r["T"], "MI_in_situ": r["MI_in_situ"], "P_cav_k1": r["p_open_k1.0"],
         "P_cav_k2": r["p_open_k2.0"], "ratio": r["ratio"]} for r in gm["per_region"]]
rows.append({"row": "brain_mean", "P_cav_k1": gm["p_open_k1.0_brainmean"], "P_cav_k2": gm["p_open_k2.0_brainmean"], "ratio": gm["opening_probability_ratio"]})
for age, x in gm["age_sensitivity"].items():
    rows.append({"row": "age_sensitivity", "age_months": float(age), "P_cav_k1": x["p_open_k1.0_mean"], "P_cav_k2": x["p_open_k2.0_mean"],
                 "ratio": x["ratio"], "fus_entry_gain_scale": x["gain_k2.0"]})
for cfg, k, mi0, pc_, rr, g in (("conservative k1", 1.0, gm["mi_sigmoid"]["MI0_k1.0"], gm["p_open_k1.0_brainmean"], 1.0, gm["fus_entry_gain_scale_k1.0"]),
                                ("permissive k2", 2.0, gm["mi_sigmoid"]["MI0_k2.0"], gm["p_open_k2.0_brainmean"], gm["opening_probability_ratio"], gm["fus_entry_gain_scale_k2.0"])):
    rows.append({"row": "configuration", "region": cfg, "k": k, "MI0_infant": mi0, "P_cav_k2": pc_, "ratio": rr, "fus_entry_gain_scale": g})
write(pd.DataFrame(rows), "acoustic_gain_mapping.csv", "acoustic FUS gain mapping (per region, brain mean, age sensitivity, k1/k2 configurations); model-independent",
      "derive_fus_gain_mapping.py", "-", "-")
rows = []
for cfg in ("k1", "k2"):
    swc = J(os.path.join(D, f"shapley_with_ci_acoustic_{cfg}.json"))
    for day in DAYS:
        f = J(os.path.join(D, f"factorial_arms_shapley_acoustic_{cfg}{fsuf(day)}.json"))
        for t in ("SRT", "AAV", "FUS"):
            x = swc[f"day{day}"][t]
            rows.append({"config": cfg, "fus_entry_gain_scale": swc["run_meta"]["fus_entry_gain_scale"], "day": day,
                         "untreated_burden": f["no_treatment_burden"], "total_benefit": f["total_benefit"], "treatment": t,
                         "shapley": x["point_estimate"], "ci_lo": x["ci95_lo"], "ci_hi": x["ci95_hi"],
                         "share_pct": 100 * x["point_estimate"] / f["total_benefit"]})
write(pd.DataFrame(rows), "acoustic_shapley_k1_k2.csv", "Shapley decomposition under acoustic FUS gain k1 (1.5) and k2 (1.666)",
      "run_acoustic_fus_analysis.py", "0-199", "200")

# 13 ---------------------------------------------------------------------------------------------
sat = J(os.path.join(D, "saturation_sweep_redesigned_v3.json"))
P = sat["primary"]; k = np.array(P["k_values"]); raw = np.array(P["raw"]); i06 = int(np.argmin(np.abs(k - 0.06)))
assert abs(k[i06] - 0.06) < 1e-15
rng = np.random.default_rng(20261119); B = 10000; n = raw.shape[1]
idx = rng.integers(0, n, size=(B, n))
base_b = raw[i06][idx].mean(1)
rows = []
for j in np.argsort(k):
    pct_b = 100 * (raw[j][idx].mean(1) - base_b) / base_b
    rows.append({"k": k[j], "mean": raw[j].mean(), "SD": raw[j].std(ddof=1), "n": n,
                 "pct_change_vs_k0.06": 100 * (raw[j].mean() - raw[i06].mean()) / raw[i06].mean(),
                 "ci_lo": np.percentile(pct_b, 2.5), "ci_hi": np.percentile(pct_b, 97.5)})
sdf = pd.DataFrame(rows).drop_duplicates("k")
write(sdf, "saturation_sweep_redesigned.csv",
      "k_T4_entry sweep logspace(-6,2,33) + 0.06 + 10 points in [0.024,0.096]; tri-modal day-365 brain GM2; pct change vs k=0.06 with paired (same-seed) percentile bootstrap CI (B=10000, seed 20261119)",
      "task3v3_saturation_sweep.py", "realizations 0-49 (CRN across k)", "50 per k")
ks, ms = sdf.k.to_numpy(), sdf["mean"].to_numpy()
el = pd.DataFrame({"k_lo": ks[:-1], "k_hi": ks[1:], "k_mid": np.sqrt(ks[:-1] * ks[1:]),
                   "E": np.diff(np.log(ms)) / np.diff(np.log(ks))})
write(el, "elasticity.csv", "log-log elasticity E(k) = dlogY/dlogk between adjacent sweep points (geometric midpoint)",
      "from saturation_sweep_redesigned.csv", "0-49", "50")
s2_ = sat["secondary_archived_range"]
write(pd.DataFrame({"k": s2_["k_values"], "mean": s2_["mean_burden"], "SD": s2_["std_burden"], "n": n}),
      "saturation_sweep_oldrange.csv", "archived sweep range logspace(-18,-6,25), for reference", "task3v3_saturation_sweep.py", "0-49", "50")

# 14 ---------------------------------------------------------------------------------------------
bm = J(os.path.join(D, "external_benchmark_matched.json")); eb = J(os.path.join(D, "external_benchmark.json"))["comparisons"]
init = bm["run_meta"]["baseline_gm2_brain"]
CIT = {"aav_only": ("Eichler2025_NatMed", "CSF C20-GM2 % reduction baseline->nadir (low/mid/high dose): " +
                    json.dumps(eb["b_aav_only_vs_eichler_2025"]["literature_quantitative"].get("csf_C20_GM2_pct_reduction_from_baseline_to_nadir"))),
       "srt_only": ("Denny_PMC3126858; JIMD2010_PMID20821051", "Sandhoff-mouse GCS inhibitor brain GM2 % of untreated (d56-112): " +
                    str(eb["c_srt_only_vs_srt_literature"]["literature_quantitative"].get("sandhoff_mouse_GCS_inhibitor_brain_GM2_pct_of_untreated_days_56_84_112"))),
       "untreated": ("Bley2011_Pediatrics", "clinical milestones only (no brain GM2 value)")}
rows = []
for day in (84, 168):
    u = bm["untreated_arm_gm2_brain_at_comparison_days"][f"day{day}"]
    rows.append({"arm": "untreated natural history", "day": day, "initial_burden": init, "model_mean": u["mean"], "model_sd": u["sd_across_seeds"],
                 "pct_change_vs_own_initial": 100 * (init - u["mean"]) / init, "matched_control_pct_change": None, "mc_ci_lo": None, "mc_ci_hi": None,
                 "n_seeds": u["n_seeds"], "published_comparison": CIT["untreated"][1], "citation_key": CIT["untreated"][0]})
    for arm, lab in (("aav_only", "AAV monotherapy"), ("srt_only", "SRT monotherapy")):
        c = bm["comparisons"][arm][f"day{day}"]; b = c["b_pct_change_vs_matched_untreated_same_day_same_seed"]["per_seed_stats"]
        a = c["a_pct_change_vs_own_initial_value"]["per_seed_stats"]
        rows.append({"arm": lab, "day": day, "initial_burden": init, "model_mean": c["gm2_brain_treated"]["mean"],
                     "model_sd": c["gm2_brain_treated"]["sd_across_seeds"], "pct_change_vs_own_initial": a["mean"],
                     "matched_control_pct_change": b["mean"], "mc_ci_lo": b["bootstrap95_ci_of_mean"][0], "mc_ci_hi": b["bootstrap95_ci_of_mean"][1],
                     "n_seeds": b["n_seeds"], "published_comparison": CIT[arm][1], "citation_key": CIT[arm][0]})
bdf = pd.DataFrame(rows)
write(bdf, "benchmark_matched_controls.csv",
      "external benchmark: model brain GM2 at days 84/168 (reduction = positive %); matched-control % = 100*(untreated-treated)/untreated per seed, bootstrap CI (10000, seed 20261005)",
      "task9b_matched_benchmark.py (+ task9_external_benchmark.py citations)", "0-9", "10")
g = lambda arm, day, col: float(bdf[(bdf.arm == arm) & (bdf.day == day)][col].iloc[0])
prose = (f"# Benchmark prose (generated from benchmark_matched_controls.csv, model {LABEL})\n\n"
         f"Untreated brain GM2 rose from {init:.0f} to {g('untreated natural history', 84, 'model_mean'):.0f} nmol/g at day 84 and "
         f"{g('untreated natural history', 168, 'model_mean'):.0f} nmol/g at day 168 (mean of 10 seeds; SD {g('untreated natural history', 168, 'model_sd'):.0f}). "
         f"Against same-seed untreated controls, AAV monotherapy reduced brain GM2 by {g('AAV monotherapy', 84, 'matched_control_pct_change'):.1f}% "
         f"(95% CI {g('AAV monotherapy', 84, 'mc_ci_lo'):.1f}-{g('AAV monotherapy', 84, 'mc_ci_hi'):.1f}) at day 84 and "
         f"{g('AAV monotherapy', 168, 'matched_control_pct_change'):.1f}% ({g('AAV monotherapy', 168, 'mc_ci_lo'):.1f}-{g('AAV monotherapy', 168, 'mc_ci_hi'):.1f}) at day 168, "
         f"far above the 9-53% CSF GM2 reduction reported by Eichler et al. 2025. SRT monotherapy reduced brain GM2 by "
         f"{g('SRT monotherapy', 84, 'matched_control_pct_change'):.1f}% ({g('SRT monotherapy', 84, 'mc_ci_lo'):.1f}-{g('SRT monotherapy', 84, 'mc_ci_hi'):.1f}) at day 84 and "
         f"{g('SRT monotherapy', 168, 'matched_control_pct_change'):.1f}% ({g('SRT monotherapy', 168, 'mc_ci_lo'):.1f}-{g('SRT monotherapy', 168, 'mc_ci_hi'):.1f}) at day 168 "
         f"relative to matched controls; relative to its own starting value the SRT arm changed by "
         f"{g('SRT monotherapy', 168, 'pct_change_vs_own_initial'):.1f}% by day 168 (positive = reduction), i.e. burden still rises under SRT alone. "
         f"Sandhoff-mouse glucosylceramide-synthase-inhibitor data (Denny et al.) show no brain GM2 reduction (120-150% of untreated), "
         f"so a small SRT effect on brain GM2 is not contradicted. Bley et al. 2011 report clinical milestones only and give no brain GM2 value to compare.\n")
open(os.path.join(OUT, "benchmark_prose.md"), "w").write(prose)
README.append(f"| `benchmark_prose.md` | prose generated from benchmark_matched_controls.csv (replaces stale v2 prose printed by task9) | export_paper_inputs.py | 0-9 | 10 | {LABEL} |")

# 15, 17, 19 -------------------------------------------------------------------------------------
tr = J(f"{EXTRAS}/traj_tay_sachs_3arms.json"); rows = []
for arm, x in tr.items():
    for i, d in enumerate(x["day"]):
        rows.append({"arm": arm, "day": d, "mean": x["mean"][i], "median": x["median"][i], "SD": x["sd"][i], "p05": x["p05"][i],
                     "p95": x["p95"][i], "frac_above_890": x["frac_above_890"][i], "frac_above_890_all_t_gt0": x["frac_above_890_all_t_gt0"]})
write(pd.DataFrame(rows), "untreated_trajectory_summary.csv",
      "Tay-Sachs brain GM2 per day: untreated, tri-modal, AAV-alone; last column = fraction of paths > 890 at every step t > 0 (day-365 values == factorial)",
      "extras_paper.py traj", "0-199", "200 per arm")
lt = J(f"{EXTRAS}/lsd_trajectories_nine.json"); rows, ns = [], []
for dis in NINE:
    x = lt[dis]
    rows += [{"disease": dis, "time_days": t, "mean": m, "SD": s} for t, m, s in zip(x["time_days"], x["mean"], x["sd"])]
    ns.append({"disease": dis, "tmax": x["tmax"], "n_seeds": x["n_seeds"], "mean_at_tmax": x["mean_at_tmax"], "SD_at_tmax": x["sd_at_tmax"],
               "max_SD": x["max_sd"], "mean_CV_over_time": x["mean_cv_over_time"]})
write(pd.DataFrame(rows), "trajectories_nine_diseases.csv", "treated (tri-modal) brain GM2 mean +- SD vs time, nominal params, trajectory_driver protocol, <=400 points per disease",
      "extras_paper.py lsdtraj", "0-49", "50 per disease")
write(pd.DataFrame(ns), "trajectories_noise_summary.csv", "per-disease noise SD summary (SD at t_max, max SD, mean CV)", "extras_paper.py lsdtraj", "0-49", "50")
sz = J(f"{EXTRAS}/structural_zero_test.json")
write(pd.DataFrame([{k: (";".join(v) if isinstance(v, list) else v) for k, v in r.items() if k != "max_abs_diff_by_state"} |
                    {"max_abs_diff_by_state": json.dumps(r["max_abs_diff_by_state"])} for r in sz]),
      "structural_zero_test.csv", "five zero-ST parameters at as_documented bounds vs nominal: day-365 brain GM2 difference and every state they change (seed 42)",
      "extras_paper.py structzero", "42", "1 path per setting")

# 20 ---------------------------------------------------------------------------------------------
import shutil
shutil.copy(os.path.join(REPO, "results", "paper_inputs", "variants_table.csv"), os.path.join(OUT, "variants_table.csv")) \
    if os.path.abspath(OUT) != os.path.join(REPO, "results", "paper_inputs") else None
README.append(f"| `variants_table.csv` | six noise variants: definitions, untreated d365 stats, fraction > 890 (d365 and all t), Shapley shares with CIs, Sobol top-5; Step-1 rule input | step1_variants_table.py (+ step1_untreated_paths.py, job 3596114; sweep job 3580555) | 0-199 (+0-999 extra) | 200 | all |")
sw = J(os.path.join(SWEEP, "summary.json")); rows = []
for v_ in ["M1", "M2", "M3", "L1", "L2", "L3"]:
    for sc in SCEN:
        so = sw[v_]["sobol"][sc]; r = {"variant": v_, "prior": sc}
        for t in ("SRT", "AAV", "FUS"):
            x = sw[v_]["shapley"][t]; r |= {f"{t}_share_pct": x["share_pct"], f"{t}_lo": x["share_pct_ci95"][0], f"{t}_hi": x["share_pct_ci95"][1]}
        r["top5_set"] = "|".join(sorted(d["param"] for d in so["top5"]))
        r["top5_ordered"] = "; ".join(f"{d['param']}={d['ST']:.4f} [{d['ci95'][0]:.4f},{d['ci95'][1]:.4f}]" for d in so["top5"])
        r["same_set_as_v3_runC"] = so["same_set_as_v3_runC"]
        rows.append(r)
write(pd.DataFrame(rows), "noise_variant_robustness.csv", "variant x prior: d365 Shapley shares (prior-independent) with CIs, Sobol run-C top-5 set and ST [CI]",
      "variability_sweep run_variant.py/analyze.py (job 3580555)", "factorial 0-199; Sobol noise 0-9", "200; N=256")

# 21 ---------------------------------------------------------------------------------------------
vt = J(os.path.join(D, "verification_tests.json"))
write(pd.DataFrame([{"test_name": t["test_name"], "passed": t["passed"], "description": t["description"],
                     "observed_values": json.dumps(t.get("observed_values"))} for t in vt["tests"]]),
      "verification_tests.csv", f"code verification tests: {vt['n_passed']}/{vt['n_tests']} passed", "verification_tests.py", "per test", "-")

# 22 ---------------------------------------------------------------------------------------------
sha = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest()
import scipy, importlib.metadata  # noqa: E402
jobs = {"M3": ["3580555", "3596114", "3596127"], "M1": ["3578692", "3578694", "3578695", "3578696", "3580555", "3596114", "3596128"]}[LABEL]
sacct = subprocess.run(["sacct", "-j", ",".join(jobs), "-X", "-n", "-P", "--format=JobID,JobName,Partition,NNodes,Elapsed,State,Start,End"],
                       capture_output=True, text=True).stdout.strip().splitlines()
cmeta = J(f"{SS}/C_mean10_seeds0-9_as_documented.json")["run_meta"]
man = {"model_label": LABEL, "model": VARIANT_DESC,
       "gm2_model_v2_sha256": sha(os.path.join(REPO, "gm2_analysis", "gm2_model_v2.py")),
       "gm2_model_v3_sha256": sha(os.path.join(REPO, "gm2_analysis", "gm2_model_v3.py")),
       "model_file_used": f"{MODMOD}.py", "model_sha256": sha(os.path.join(RUNDIR, f"{MODMOD}.py")),
       "driver_sha256": {os.path.basename(p): sha(p) for p in sorted(glob.glob(os.path.join(RUNDIR, "*.py"))) if not os.path.basename(p).startswith("gm2_model")},
       "repo_script_sha256": {os.path.relpath(p, REPO): sha(p) for p in sorted(glob.glob(os.path.join(REPO, "gm2_analysis", "primary_model", "*.py")))
                              + [os.path.join(REPO, "gm2_analysis", "v3_rerun", "run_lsd_as_documented.py")]},
       "versions_in_jobs": {k: cmeta.get(k) for k in ("salib_version", "numpy_version", "python_version")},
       "versions_export_env": {"numpy": np.__version__, "scipy": scipy.__version__, "pandas": pd.__version__, "SALib": importlib.metadata.version("SALib"),
                               "python": sys.version.split()[0]},
       "slurm_jobs": [dict(zip(["JobID", "JobName", "Partition", "NNodes", "Elapsed", "State", "Start", "End"], l.split("|"))) for l in sacct],
       "seeds": {"sobol_sample_seed_task10": 20260816, "sobol_bootstrap_seed_task10": 8162026, "noise_seeds_runC": "0-9",
                 "noise_seed_singlepath_and_crossdisease": 42, "factorial_seeds": "0-199", "factorial_bootstrap_seed": 42,
                 "convfull_sample_seed": 20260816, "saturation_realizations": "0-49", "benchmark_seeds": "0-9"},
       "n_workers_runC": cmeta.get("n_workers"), "host_runC": cmeta.get("host")}
json.dump(man, open(os.path.join(OUT, "software_manifest.json"), "w"), indent=1)
README.append(f"| `software_manifest.json` | v2/v3/model sha256, driver and script hashes, package versions, Slurm jobs (nodes, wall-clock), seeds | export_paper_inputs.py | - | - | {LABEL} |")

# 18: not produced -------------------------------------------------------------------------------
missing = ["| `sobol_rigor_summary.csv` | NOT PRODUCED: the Krabbe/cleanup/Sobol-rigor prompt (replicate SD, rank probabilities, dummy floor, Morris, estimator comparison) was never run; user chose to proceed without it | - | - | - | - |"]

sel = J(SELECT)
hdr = (f"# Paper inputs — {VARIANT_DESC}\n\nGenerated by `gm2_analysis/primary_model/export_paper_inputs.py {LABEL}` from finished run outputs in "
       f"`{RUNDIR}` and `{EXTRAS}`. Step-1 rule selected **{sel['selected']}** ({sel['reason']}). Krabbe is excluded everywhere (nine diseases).\n"
       f"Sobol output Y everywhere = brain GM2 (nmol/g) at t_max under the tri-modal protocol (`run_single`).\n\n"
       "| file | what | produced by | seeds | N | variant |\n|---|---|---|---|---|---|\n")
open(os.path.join(OUT, "README.md"), "w").write(hdr + "\n".join(README + missing) + "\n")
print(f"wrote {len(README)} entries to {OUT}")
