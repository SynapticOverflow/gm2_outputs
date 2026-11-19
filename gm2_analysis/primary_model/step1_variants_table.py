"""
step1_variants_table.py PATHS_DIR OUT_CSV OUT_JSON

Builds variants_table.csv for the six noise variants and applies the pre-fixed selection rule
(prompt #3, Step 1), with no judgement:

  primary = the variant CLOSEST to the original v3 default noise model (fewest changes to the
  noise structure and parameters) for which >= 99% of untreated Tay-Sachs paths end above 890
  at day 365, over >= 200 seeds. If none qualifies, the variant with the highest fraction.

Closeness order (fixed here before reading the fractions; ties broken by parameter distance):
  0 M1  v3 default itself (0 changes)
  1 M2  same structure, 1 parameter changed (sigma_g 0.06 -> 0.03, |d| = 0.03)
  2 M3  same structure, 1 parameter changed (sigma_g 0.06 -> 0.01, |d| = 0.05)
  3 L1  structural change (multiplicative G_B/G_L noise removed; per-patient lognormal synthesis
        multiplier + additive day noise added; 2 new parameters), CV 0.10
  4 L2  same structural change, CV 0.25
  5 L3  same structural change, CV 0.50
Among L variants, closeness is by CV (smaller per-patient perturbation = closer).
Inputs: the sweep's summary.json (Shapley, Sobol; job 3580555) and untreated G_B paths from
step1_untreated_paths.py (day-365 values asserted identical to the sweep's factorial arm).
"""
import csv, json, os, sys
import numpy as np

VO = "/scratch/11502/kartheek_nekkanti/gm2_v3_outputs/variability_sweep"
ORDER = ["M1", "M2", "M3", "L1", "L2", "L3"]
CLOSENESS = {
    "M1": "0: v3 default (no change)",
    "M2": "1: one parameter changed (sigma_g 0.06->0.03)",
    "M3": "2: one parameter changed (sigma_g 0.06->0.01)",
    "L1": "3: structural change + 2 new parameters (CV 0.10, sigma_d 0.06)",
    "L2": "4: structural change + 2 new parameters (CV 0.25, sigma_d 0.06)",
    "L3": "5: structural change + 2 new parameters (CV 0.50, sigma_d 0.06)",
}
MULT_EQ = ("dG_B = f_B dt + sigma_g*G_B dW_6; dG_L = f_L dt + sigma_g*G_L dW_7 "
           "(diagonal Milstein, dt 0.2; dW drawn per step per path)")
LOGN_EQ = ("sigma_g = 0; gm2_synth_i = gm2_synth*m_i, m_i = exp(-s^2/2 + s Z_i), s^2 = ln(1+CV^2), "
           "Z_i ~ N(0,1) drawn ONCE PER PATH (patient) from default_rng([seed,1]); "
           "dG_B = f_B dt + sigma_d*synth_i*(1-inhib) dW_6, dG_L = f_L dt + 0.7*sigma_d*synth_i*(1-inhib) dW_7 "
           "(additive, dW per step per path; Euler-Maruyama for G_B/G_L)")
DEFN = {
    "M1": ("multiplicative", MULT_EQ, "sigma_g=0.06 (v3 default)"),
    "M2": ("multiplicative", MULT_EQ, "sigma_g=0.03"),
    "M3": ("multiplicative", MULT_EQ, "sigma_g=0.01"),
    "L1": ("per-patient lognormal synthesis + additive day noise", LOGN_EQ, "CV=0.10, sigma_d=0.06, sigma_g=0"),
    "L2": ("per-patient lognormal synthesis + additive day noise", LOGN_EQ, "CV=0.25, sigma_d=0.06, sigma_g=0"),
    "L3": ("per-patient lognormal synthesis + additive day noise", LOGN_EQ, "CV=0.50, sigma_d=0.06, sigma_g=0"),
}
SCEN = ["as_documented", "equal_width", "tier1_promotion"]


def main():
    pdir, out_csv, out_json = sys.argv[1:4]
    summ = json.load(open(os.path.join(VO, "summary.json")))
    rows, stats = [], {}
    for v in ORDER:
        G = np.load(os.path.join(pdir, f"untreated_GB_paths_{v}_n200.npy")).astype(float)
        g = G[:, -1]
        big = os.path.join(pdir, f"untreated_GB_paths_{v}_n1000.npy")
        g1k = np.load(big).astype(float) if os.path.exists(big) else None
        st = {
            "n_seeds": len(g), "mean": g.mean(), "median": float(np.median(g)), "sd": g.std(ddof=1),
            "p05": float(np.percentile(g, 5)), "p95": float(np.percentile(g, 95)),
            "frac_above_890_d365": float(np.mean(g > 890)),
            "frac_above_890_all_t": float(np.mean(np.all(G[:, 1:] > 890, axis=1))),
            "frac_above_890_d365_n1000": None if g1k is None else float(np.mean(g1k[:, -1] > 890)),
            "frac_above_890_all_t_n1000": None if g1k is None else float(np.mean(np.all(g1k[:, 1:] > 890, axis=1))),
        }
        # consistency with the sweep summary (same seeds 0-199)
        assert abs(st["mean"] - summ[v]["untreated_brain_d365"]["mean"]) < 1e-3, v
        stats[v] = st
        sh = summ[v]["shapley"]
        r = {"variant": v, "is_v3_default": v == "M1", "closeness_rank": CLOSENESS[v],
             "noise_structure": DEFN[v][0], "equation": DEFN[v][1], "parameters": DEFN[v][2],
             "drawn_per_path": "Z_i (patient synthesis multiplier)" if v.startswith("L") else "nothing",
             "drawn_per_step": "dW (17 states, standard_normal(17) per step, default_rng(seed))",
             "untreated_d365_n": st["n_seeds"], "untreated_d365_mean": st["mean"],
             "untreated_d365_median": st["median"], "untreated_d365_sd": st["sd"],
             "untreated_d365_p05": st["p05"], "untreated_d365_p95": st["p95"],
             "frac_above_890_d365": st["frac_above_890_d365"],
             "frac_above_890_all_t": st["frac_above_890_all_t"],
             "frac_above_890_d365_n1000": st["frac_above_890_d365_n1000"],
             "frac_above_890_all_t_n1000": st["frac_above_890_all_t_n1000"]}
        for t in ("SRT", "AAV", "FUS"):
            r[f"shapley_share_{t}_pct"] = sh[t]["share_pct"]
            r[f"shapley_share_{t}_lo"] = sh[t]["share_pct_ci95"][0]
            r[f"shapley_share_{t}_hi"] = sh[t]["share_pct_ci95"][1]
        for sc in SCEN:
            r[f"sobol_top5_{sc}"] = "; ".join(f"{d['param']}={d['ST']:.4f}" for d in summ[v]["sobol"][sc]["top5"])
        rows.append(r)

    with open(out_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader(); w.writerows(rows)

    # ---- apply the rule ----
    qual = [v for v in ORDER if stats[v]["n_seeds"] >= 200 and stats[v]["frac_above_890_d365"] >= 0.99]
    if qual:
        sel = qual[0]
        why = f"{sel} is the closest variant with frac_above_890_d365 >= 0.99 over {stats[sel]['n_seeds']} seeds"
    else:
        sel = max(ORDER, key=lambda v: stats[v]["frac_above_890_d365"])
        why = f"NO variant meets 99%; {sel} has the highest fraction"
    rejected = [{"variant": v, "frac_above_890_d365": stats[v]["frac_above_890_d365"]}
                for v in ORDER[:ORDER.index(sel)]]
    res = {"rule": __doc__.split("Closeness order")[0].strip(), "closeness_order": ORDER,
           "selected": sel, "reason": why, "rejected_closer_variants": rejected, "stats": stats,
           "selected_is_v3_default": sel == "M1"}
    json.dump(res, open(out_json, "w"), indent=1)
    print(f"SELECTED: {sel}  ({why})")
    for x in rejected:
        print(f"  rejected (closer): {x['variant']} frac {x['frac_above_890_d365']:.3f} < 0.99")
    for v in ORDER:
        s = stats[v]
        print(f"  {v}: d365 >890 {s['frac_above_890_d365']:.3f} | all-t >890 {s['frac_above_890_all_t']:.3f} | "
              f"n1000: {s['frac_above_890_d365_n1000']} / {s['frac_above_890_all_t_n1000']}")


if __name__ == "__main__":
    main()
