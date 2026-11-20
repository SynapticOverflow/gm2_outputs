"""
analyze.py OUTDIR -- build the pre-specified summary (PRESPEC.md, "Outputs") from saved run files only.
Writes OUTDIR/summary.json and OUTDIR/SUMMARY.md.
"""
import itertools, json, math, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.abspath(sys.argv[1])
V3 = "/scratch/11502/kartheek_nekkanti/gm2_v3_outputs/rundir_v3"
VARIANTS = ["M1", "M2", "M3", "L1", "L2", "L3"]
LABEL = {"M1": "mult σ_g 0.06", "M2": "mult σ_g 0.03", "M3": "mult σ_g 0.01",
         "L1": "lognormal CV 10%", "L2": "lognormal CV 25%", "L3": "lognormal CV 50%"}
SCEN = ["as_documented", "equal_width", "tier1_promotion"]
PLAYERS = ("SRT", "AAV", "FUS")
B, SEED = 1000, 42


def shapley(v):
    out = {}
    for p in PLAYERS:
        others = [q for q in PLAYERS if q != p]
        out[p] = sum(math.factorial(r) * math.factorial(2 - r) / 6 * (v[frozenset(S) | {p}] - v[frozenset(S)])
                     for r in range(3) for S in itertools.combinations(others, r))
    return out


def game(arms, idx=None):
    m = {k: (a if idx is None else a[idx]).mean() for k, a in arms.items()}
    v = {frozenset(x for x, on in zip(PLAYERS, k) if on): m[(0, 0, 0)] - m[k] for k in arms}
    sh = shapley(v)
    return sh, v[frozenset(PLAYERS)]


def describe(y):
    y = np.asarray(y)
    return {"mean": float(y.mean()), "median": float(np.median(y)), "sd": float(y.std(ddof=1)),
            "frac_above_890": float(np.mean(y > 890.0)), "q05": float(np.quantile(y, .05)),
            "q95": float(np.quantile(y, .95)), "n": int(len(y))}


summary = {}
v3_top = {}
for sc in SCEN:
    r = json.load(open(f"{V3}/seedsens_N256/C_mean10_seeds0-9_{sc}.json"))
    v3_top[sc] = sorted(zip(r["names"], r["ST"]), key=lambda t: -t[1])[:5]
summary["v3_runC_top5_reference"] = {sc: [n for n, _ in t] for sc, t in v3_top.items()}

for V in VARIANTS:
    f = json.load(open(f"{OUT}/factorial_{V}.json"))
    arms = {(a["SRT"], a["AAV"], a["FUS"]): np.asarray(a["gm2_brain"]) for a in f["arms"]}
    liver_u = [a for a in f["arms"] if (a["SRT"], a["AAV"], a["FUS"]) == (0, 0, 0)][0]["gm2_liver"]
    rec = {"untreated_brain_d365": describe(arms[(0, 0, 0)]), "untreated_liver_d365": describe(liver_u),
           "tri_modal_brain_d365": describe(arms[(1, 1, 1)])}
    sh, tot = game(arms)
    rng = np.random.default_rng(SEED)
    n = len(arms[(0, 0, 0)])
    bs = {p: np.empty(B) for p in PLAYERS}
    bshare = {p: np.empty(B) for p in PLAYERS}
    btot = np.empty(B)
    for b in range(B):
        idx = rng.integers(0, n, size=n)
        s_b, t_b = game(arms, idx)
        btot[b] = t_b
        for p in PLAYERS:
            bs[p][b] = s_b[p]
            bshare[p][b] = 100 * s_b[p] / t_b
    rec["total_benefit"] = {"point": tot, "ci95": np.percentile(btot, [2.5, 97.5]).tolist()}
    rec["shapley"] = {p: {"point": sh[p], "ci95": np.percentile(bs[p], [2.5, 97.5]).tolist(),
                          "share_pct": 100 * sh[p] / tot,
                          "share_pct_ci95": np.percentile(bshare[p], [2.5, 97.5]).tolist()} for p in PLAYERS}
    rec["sobol"] = {}
    for sc in SCEN:
        r = json.load(open(f"{OUT}/sobolC_{V}_{sc}.json"))
        if "ST" not in r:
            rec["sobol"][sc] = {"status": "nonfinite", "n_nonfinite": r["n_nonfinite"]}
            continue
        order = np.argsort(-np.asarray(r["ST"]))[:5]
        top = [{"param": r["names"][i], "ST": r["ST"][i], "ci95": [r["ST_ci_lo_2.5"][i], r["ST_ci_hi_97.5"][i]]}
               for i in order]
        rec["sobol"][sc] = {"top5": top, "same_set_as_v3_runC": set(t["param"] for t in top) == set(summary["v3_runC_top5_reference"][sc]),
                            "same_order_as_v3_runC": [t["param"] for t in top] == summary["v3_runC_top5_reference"][sc],
                            "sum_ST": r["sum_ST"], "Y_mean": r["Y_mean"], "Y_sd": r["Y_sd"]}
    summary[V] = rec

# M1 vs archived v3 (Milstein-fix check on full outputs)
v3f = json.load(open(f"{V3}/data/factorial_arms_shapley.json"))
m1 = json.load(open(f"{OUT}/factorial_M1.json"))
d = max(float(np.max(np.abs(np.asarray(a["raw_burden"]) - np.asarray(b["gm2_brain"]))))
        for a, b in zip(v3f["arms"], m1["arms"]))
dy = {sc: float(np.max(np.abs(np.load(f"{OUT}/Y_C_M1_{sc}_perseed.npy").mean(1)
                              - np.load(f"{V3}/seedsens_N256/Y_C_mean10_seeds0-9_{sc}.npy")))) for sc in SCEN}
summary["M1_vs_v3_archived"] = {"factorial_max_abs_diff_brain": d, "sobolC_max_abs_diff_Y": dy}
json.dump(summary, open(f"{OUT}/summary.json", "w"), indent=2)

# Markdown
L = ["# Variability sweep on GM2 v3: results", "",
     "Pre-specified in `PRESPEC.md`. Tay-Sachs, day 365, dt 0.2. This is a sensitivity analysis and no variant is selected.", "",
     "## Untreated brain GM2 at day 365 (200 seeds)", "",
     "| variant | mean | median | SD | frac > 890 | 5–95 % | liver mean (SD) |", "|---|---|---|---|---|---|---|"]
for V in VARIANTS:
    u, l = summary[V]["untreated_brain_d365"], summary[V]["untreated_liver_d365"]
    L.append(f"| {V} {LABEL[V]} | {u['mean']:.0f} | {u['median']:.0f} | {u['sd']:.0f} | {u['frac_above_890']:.3f} | "
             f"{u['q05']:.0f}–{u['q95']:.0f} | {l['mean']:.0f} ({l['sd']:.0f}) |")
L += ["", "## Shapley decomposition of tri-modal benefit at day 365 (joint bootstrap B = 1000, seed 42)", "",
      "| variant | total benefit [95 % CI] | SRT share % [CI] | AAV share % [CI] | FUS share % [CI] | FUS Shapley [CI] |",
      "|---|---|---|---|---|---|"]
for V in VARIANTS:
    s, t = summary[V]["shapley"], summary[V]["total_benefit"]
    c = lambda p: f"{s[p]['share_pct']:.3f} [{s[p]['share_pct_ci95'][0]:.3f}, {s[p]['share_pct_ci95'][1]:.3f}]"
    L.append(f"| {V} | {t['point']:.1f} [{t['ci95'][0]:.1f}, {t['ci95'][1]:.1f}] | {c('SRT')} | {c('AAV')} | {c('FUS')} | "
             f"{s['FUS']['point']:.4f} [{s['FUS']['ci95'][0]:.4f}, {s['FUS']['ci95'][1]:.4f}] |")
L += ["", "## Sobol top-5 by S_T (run C, seed-averaged over seeds 0–9, N = 256)", ""]
for sc in SCEN:
    L += [f"### {sc}  (v3 run-C reference: {', '.join(summary['v3_runC_top5_reference'][sc])})", "",
          "| variant | top-5 (S_T [95 % CI]) | same set as v3 | same order |", "|---|---|---|---|"]
    for V in VARIANTS:
        r = summary[V]["sobol"][sc]
        if "top5" not in r:
            L.append(f"| {V} | non-finite Y ({r['n_nonfinite']}) | | |"); continue
        L.append(f"| {V} | " + "; ".join(f"{t['param']} {t['ST']:.3f} [{t['ci95'][0]:.3f}, {t['ci95'][1]:.3f}]" for t in r["top5"])
                 + f" | {r['same_set_as_v3_runC']} | {r['same_order_as_v3_runC']} |")
    L.append("")
m = summary["M1_vs_v3_archived"]
L += ["## Milstein-fix check (M1 vs archived v3 outputs)", "",
      f"- Factorial brain d365, max |Δ| over 1,600 runs: {m['factorial_max_abs_diff_brain']:.2e} nmol/g",
      f"- Sobol run-C Y, max |Δ|: " + ", ".join(f"{k} {v:.2e}" for k, v in m["sobolC_max_abs_diff_Y"].items())]
open(f"{OUT}/SUMMARY.md", "w").write("\n".join(L) + "\n")
print("\n".join(L))
