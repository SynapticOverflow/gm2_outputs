"""
task9_external_benchmark.py

Task 4: compare gm2_model_v2.py trajectories against published
natural-history / treatment-response literature. Runs the model itself
(untreated / AAV-only / SRT-only tay-sachs arms) and pairs each against
literature gathered via live web search (citations + extracted numbers
recorded below; searched 2026-08-16). Does not modify gm2_model_v2.py.

Literature sources (see run_meta.sources_checked for search provenance):

(a) Bley AE et al., "Natural History of Infantile GM2 Gangliosidosis",
    Pediatrics 2011;128(5):e1233 (PMID pending / AAP publications site,
    NTSAD survey N=237 + literature review, 97 infantile cases timed).
    Quantitative: mean age at first symptom 5.0mo (SD 3.3); 55% of
    infantile cases achieved sitting-without-support (mean age gained
    6.8mo, SD 1.5); of those, almost all LOST it within 12 months (mean
    age lost 13.1mo, SD 6.8) -- i.e. a gain-then-irreversible-loss
    pattern, part of a monotonically progressive/fatal disease course.
    This is already cited in lsd_disease_params.py as the source of the
    t_ref_days=730 (~2y untreated survival) anchor for tay-sachs/sandhoff
    -- i.e. it WAS used for calibration, but only of the survival
    timescale anchor, not of the functional-decline shape/timing.

(b) Eichler F et al., "Dual-vector rAAVrh8 gene therapy for GM2
    gangliosidosis: a phase 1/2 trial", Nature Medicine 2025;31(9):
    2927-2935 (PMC12443631). N=9 (7 TSD, 2 SD; 6 infantile + 3
    juvenile). Combined bilateral intrathalamic + intracisternal +
    intrathecal rAAVrh8 delivery, dose escalation 1.42e14 to 3.56e14 vg
    total. Quantitative: CSF C20:0-GM2 ganglioside decreased from
    baseline to nadir (12-24 weeks) by 9.1% (low-dose patient) up to
    52.5% (mid-dose) / 49.5% (high-dose) -- dose-dependent, partial.
    CSF HexA activity peaked at 13% of the normal mean at 12 weeks in
    the best responder. (Cachon-Gonzalez et al.'s original rAAV2/1
    Sandhoff MOUSE work -- intracranial HEXA+HEXB co-injection giving
    survival to 2y -- was also searched; only a categorical
    survival-benefit finding was recoverable via search, no quantitative
    brain-substrate-reduction percentage, so the more recent human trial
    is used as the primary quantitative AAV comparator per the task's
    own guidance to prefer "more recent GM2 AAV gene therapy trial
    data".)

(c) SRT literature, two sources (neither gives a clean single number,
    reported as found rather than forced into one):
    (i) Maegawa/Bembi et al.-style case report, "Substrate reduction
        therapy with miglustat in chronic GM2 gangliosidosis type
        Sandhoff: results of a 3-year follow-up", J Inherit Metab Dis
        2010, PMID 20821051. N=1 chronic (juvenile/SMA-phenotype)
        Sandhoff patient, miglustat 100mg t.i.d. x3y. Abstract reports
        only "minor effects on neurological progression" -- no
        substrate-level quantification given.
    (ii) Denny CA et al./Seyfried lab, PMC3126858 (Sandhoff MICE, a
        glucosylceramide-synthase inhibitor, iminosugar class incl.
        Genz-529468/NB-DNJ). Quantitative and directly relevant to
        interpreting the model's SRT mechanism: brain GM2 INCREASED to
        120-150% of untreated levels (days 56/84/112), brain GL1 rose
        >10-20-fold, while LIVER GM2 fell 40-60% at day 112; median
        survival still extended 34-41% despite the CNS substrate
        increase (proposed non-substrate-reduction mechanism of
        benefit, e.g. anti-inflammatory).

Output: data/external_benchmark.json (or $TASK9_OUT); never overwrites an existing file.

2026-11-20: the model module is chosen by $GM2_MODEL (default gm2_model_v2; e.g. gm2_model_v3_m3
with $GM2_MODEL_DIR pointing at the staged run directory). Every agreement_assessment string is now
generated from the computed numbers (assess_untreated / assess_aav / assess_srt); the hard-coded
v2-era verdict prose (untreated "recovers above baseline", "flat -0.01*G_B decay term" root cause,
"high-variance SRT arm") was removed because it was false for v3/M3.
"""
import hashlib
import json
import os
import sys
from datetime import datetime, timezone

import numpy as np

import importlib

ROOT = os.path.dirname(os.path.abspath(__file__))
# Model module: GM2_MODEL env var (default gm2_model_v2, the archived behaviour); GM2_MODEL_DIR
# adds a directory holding that module to the import path (default: this script's directory).
MODEL_NAME = os.environ.get("GM2_MODEL", "gm2_model_v2")
MODEL_DIR = os.environ.get("GM2_MODEL_DIR", ROOT)
sys.path.insert(0, MODEL_DIR)
_model = importlib.import_module(MODEL_NAME)
make_base_params, make_x0, simulate_milstein, DEFAULT_FUS_EVENTS = (
    _model.make_base_params, _model.make_x0, _model.simulate_milstein, _model.DEFAULT_FUS_EVENTS)

DATA_DIR = os.path.join(ROOT, "data")
MODEL_FILE = os.path.join(MODEL_DIR, MODEL_NAME + ".py")
with open(MODEL_FILE, "rb") as f:
    MODEL_SHA256 = hashlib.sha256(f.read()).hexdigest()[:16]

N_SEEDS = 10  # replicate every arm across seeds -- a single Milstein realization
              # of this SDE turned out (see below) to carry substantial run-to-run
              # noise for some arms, so no comparison here relies on seed=1 alone.
SEEDS = list(range(N_SEEDS))
DT = 0.2


def run_arm_seed(dose_mg_per_day, t4_dose_total, tmax_days, seed, fus_on=True):
    base = make_base_params('tay-sachs')
    x0 = make_x0(base)
    df = simulate_milstein(x0, tmax_days, DT, base, dose_mg_per_day=dose_mg_per_day,
                            t4_admin_day=30.0, t4_dose_total=t4_dose_total,
                            fus_events=DEFAULT_FUS_EVENTS if fus_on else None, seed=seed)
    return base, df


def sample_at(df, day, col):
    idx = (df['time_days'] - day).abs().idxmin()
    return float(df.loc[idx, col]), float(df.loc[idx, 'time_days'])


def pct_change(val, base_val):
    return 100.0 * (base_val - val) / base_val


def run_arm_replicated(dose_mg_per_day, t4_dose_total, tmax_days, days, fus_on=True):
    """Run N_SEEDS independent Milstein realizations of one arm; return the
    last realization's full dataframe (for trajectory plots/series) plus
    per-day mean/sd/min/max of gm2_brain and bayley_motor_composite across
    seeds, and the base params (identical across seeds)."""
    base = None
    df_last = None
    per_day = {day: {"gm2_brain": [], "bayley_motor_composite": []} for day in days}
    for seed in SEEDS:
        base, df = run_arm_seed(dose_mg_per_day, t4_dose_total, tmax_days, seed, fus_on=fus_on)
        df_last = df
        for day in days:
            for col in ("gm2_brain", "bayley_motor_composite"):
                val, _ = sample_at(df, day, col)
                per_day[day][col].append(val)
    stats = {}
    for day, cols in per_day.items():
        stats[day] = {}
        for col, vals in cols.items():
            arr = np.array(vals)
            stats[day][col] = {
                "mean": float(arr.mean()), "sd": float(arr.std(ddof=1)),
                "min": float(arr.min()), "max": float(arr.max()), "n_seeds": len(arr),
            }
    return base, df_last, stats


# --- (a) Untreated arm vs Bley et al. 2011 ---
UNTREATED_DAYS = [0, 5, 10, 20, 30, 50, 75, 100, 150, 200, 207, 300, 398, 500, 600, 730]
MATCH_DAYS = [84, 168]  # extra sampling of the same untreated paths, for matched comparisons in (b)/(c)
base_u, df_untreated, stats_u = run_arm_replicated(0.0, 0.0, 730.0, sorted(set(UNTREATED_DAYS + MATCH_DAYS)),
                                                   fus_on=False)
untreated_series = [
    {"day": day, "gm2_brain_mean": stats_u[day]["gm2_brain"]["mean"], "gm2_brain_sd": stats_u[day]["gm2_brain"]["sd"],
     "bayley_motor_composite_mean": stats_u[day]["bayley_motor_composite"]["mean"],
     "bayley_motor_composite_sd": stats_u[day]["bayley_motor_composite"]["sd"]}
    for day in UNTREATED_DAYS
]

motor_at_207 = stats_u[207]["bayley_motor_composite"]  # Bley: mean age sitting gained, 6.8mo
motor_at_398 = stats_u[398]["bayley_motor_composite"]  # Bley: mean age sitting lost, 13.1mo
motor_min_0_50_val = min(stats_u[d]["bayley_motor_composite"]["mean"] for d in [0, 5, 10, 20, 30, 50])

comparison_a = {
    "label": "Untreated infantile GM2 (tay-sachs baseline) vs. Bley et al. 2011 natural history",
    "citation": "Bley AE, Giannikopoulos OA, Hayden D, Kubilus K, Tifft CJ, Eichler FS. Natural History of Infantile GM2 Gangliosidosis. Pediatrics. 2011;128(5):e1233-e1241.",
    "literature_quantitative": {
        "mean_age_first_symptom_months": 5.0, "sd_months": 3.3,
        "pct_achieving_unsupported_sitting": 55,
        "mean_age_sitting_gained_months": 6.8, "sd_months_gained": 1.5,
        "mean_age_sitting_lost_months": 13.1, "sd_months_lost": 6.8,
        "pattern": "functional gain followed by near-universal, irreversible loss -- monotonically progressive, fatal course; NOT self-limiting or improving",
    },
    "used_for_calibration_originally": (
        "PARTIALLY: t_ref_days=730 (~2y untreated survival) in lsd_disease_params.py cites this "
        "paper as its source and IS used as the disease timescale anchor for tay-sachs/sandhoff. "
        "The functional-decline SHAPE/TIMING (Bayley composite dynamics, target_motor formula) was "
        "NOT fit to this paper's sitting-gained/sitting-lost timeline -- it is a constructed formula."
    ),
    "model_output": {
        "n_seeds": N_SEEDS,
        "trajectory_days_gm2_brain_bayley_motor_mean_sd_across_seeds": untreated_series,
        "bayley_motor_at_day207_matched_to_sitting_gained_age": motor_at_207,
        "bayley_motor_at_day398_matched_to_sitting_lost_age": motor_at_398,
        "bayley_motor_mean_min_over_first_50_days": motor_min_0_50_val,
        "bayley_motor_baseline": base_u['bayley_motor_baseline'],
    },
    "agreement_assessment": None,  # filled by assess_untreated() below from the numbers above

}


def _dir(a, b, tol=1e-9):
    return "rises" if b > a + tol else ("falls" if b < a - tol else "is unchanged")


def assess_untreated():
    """All wording below is chosen by comparisons on the computed numbers (no hard-coded verdict)."""
    b0 = base_u['bayley_motor_baseline']
    g = {d: stats_u[d]["gm2_brain"]["mean"] for d in UNTREATED_DAYS}
    m = {d: stats_u[d]["bayley_motor_composite"]["mean"] for d in UNTREATED_DAYS}
    d_min = min(UNTREATED_DAYS, key=lambda d: m[d])
    vals_398 = per_seed_motor_398
    n_above_398 = int(np.sum(np.array(vals_398) > b0))
    gm2_monotone = all(g[a] <= g[b] for a, b in zip(UNTREATED_DAYS, UNTREATED_DAYS[1:]))
    rebound = m[730] - m[d_min]
    if m[398] >= b0 or m[730] >= b0:
        verdict = ("DISAGREES with the literature pattern: the untreated motor mean returns to or above "
                   "baseline within 730 days")
    elif d_min < 730 and rebound > 0.05 * (b0 - m[d_min]):
        verdict = (f"PARTIAL agreement: the motor mean declines (minimum {m[d_min]:.1f} at day {d_min}) and does not "
                   f"return to baseline, but it rises again by {rebound:.1f} points by day 730, whereas the "
                   "literature describes irreversible loss")
    else:
        verdict = ("AGREES in direction: the motor mean declines and stays below baseline through day 730 "
                   "with no rebound larger than 5% of the drop")
    return (
        f"QUALITATIVE ONLY (Bley 2011 reports population ages/percentages, not a trajectory in model units; no RMSE). "
        f"{N_SEEDS} seeds ({MODEL_NAME}). Untreated brain GM2 mean {_dir(g[0], g[730])} from {g[0]:.1f} (day 0) to "
        f"{g[730]:.1f} nmol/g (day 730); the mean is {'' if gm2_monotone else 'not '}monotone non-decreasing over the "
        f"sampled days. Bayley motor mean: baseline {b0:.1f}; minimum over days 0-50 {motor_min_0_50_val:.1f}; "
        f"day 207 {motor_at_207['mean']:.1f}+/-{motor_at_207['sd']:.1f}; day 398 {motor_at_398['mean']:.1f}+/-"
        f"{motor_at_398['sd']:.1f}; day 730 {m[730]:.1f}; lowest sampled mean {m[d_min]:.1f} at day {d_min}. "
        f"{n_above_398}/{N_SEEDS} seeds are above baseline at day 398. {verdict}."
    )


per_seed_motor_398 = []
for _seed in SEEDS:
    _, _df = run_arm_seed(0.0, 0.0, 400.0, _seed, fus_on=False)
    per_seed_motor_398.append(sample_at(_df, 398, "bayley_motor_composite")[0])
comparison_a["agreement_assessment"] = assess_untreated()


# --- (b) AAV-only arm vs Eichler et al. 2025 (Nature Medicine) ---
base_a, df_aav, stats_a = run_arm_replicated(0.0, 1.0, 200.0, [84, 168], fus_on=True)
aav_84, aav_168 = stats_a[84]["gm2_brain"], stats_a[168]["gm2_brain"]
baseline_gm2_brain = base_a['baseline_gm2_brain']
aav_84_pct = pct_change(aav_84["mean"], baseline_gm2_brain)
aav_84_pct_sd = aav_84["sd"] / baseline_gm2_brain * 100.0
aav_168_pct = pct_change(aav_168["mean"], baseline_gm2_brain)
aav_168_pct_sd = aav_168["sd"] / baseline_gm2_brain * 100.0

comparison_b = {
    "label": "AAV-only arm vs. Eichler et al. 2025 dual-vector rAAVrh8 phase 1/2 trial",
    "citation": "Eichler F, Cataltepe OI, Daci R, et al. Dual-vector rAAVrh8 gene therapy for GM2 gangliosidosis: a phase 1/2 trial. Nat Med. 2025;31(9):2927-2935.",
    "citation_note": (
        "Cachon-Gonzalez MB et al.'s original rAAV2/1 HEXA+HEXB Sandhoff-mouse work (survival to 2y) "
        "was also searched but only a categorical survival finding was recoverable (no quantitative "
        "brain-substrate % reduction in the sources found), so per the task's own preference for "
        "'more recent GM2 AAV gene therapy trial data', the 2025 human trial (which DOES report "
        "quantitative substrate numbers) is used as the primary comparator here."
    ),
    "literature_quantitative": {
        "n_patients": 9, "tsd": 7, "sd": 2,
        "csf_C20_GM2_pct_reduction_from_baseline_to_nadir": {"low_dose": 9.1, "mid_dose": 52.5, "high_dose": 49.5},
        "nadir_timing_weeks": "12-24",
        "csf_hexA_activity_peak_pct_of_normal_mean": 13,
        "pattern": "dose-dependent, PARTIAL substrate reduction; far from complete clearance even at highest tested dose",
    },
    "used_for_calibration_originally": "NO. gm2_model_v2.py's AAV compartment (normalized-dose rebuild, see file docstring BUG2) was constructed to fix a units/saturation defect, not fit to any external substrate-reduction magnitude from this or any other AAV trial/mouse study.",
    "model_output": {
        "n_seeds": N_SEEDS,
        "baseline_gm2_brain": baseline_gm2_brain,
        "gm2_brain_at_day84_across_seeds": aav_84, "pct_reduction_at_day84_mean": aav_84_pct, "pct_reduction_at_day84_sd": aav_84_pct_sd,
        "gm2_brain_at_day168_across_seeds": aav_168, "pct_reduction_at_day168_mean": aav_168_pct, "pct_reduction_at_day168_sd": aav_168_pct_sd,
    },
    "agreement_assessment": None,  # filled by assess_aav()

}


def matched_pct(stats_t, day):
    """% of the untreated mean at the same day (same seeds 0..N-1, untreated without FUS)."""
    return 100.0 * stats_t[day]["gm2_brain"]["mean"] / stats_u[day]["gm2_brain"]["mean"]


def assess_aav():
    lit = comparison_b["literature_quantitative"]["csf_C20_GM2_pct_reduction_from_baseline_to_nadir"]
    lo, hi = min(lit.values()), max(lit.values())
    parts = []
    for d, p, sd in ((84, aav_84_pct, aav_84_pct_sd), (168, aav_168_pct, aav_168_pct_sd)):
        rel = "above" if p > hi else ("below" if p < lo else "within")
        parts.append(f"day {d}: {p:.1f}% +/- {sd:.2f} pp reduction from the initial {baseline_gm2_brain:.0f} nmol/g "
                     f"({rel} the trial's {lo}-{hi}% range); {matched_pct(stats_a, d):.1f}% of untreated at the same day")
    both_above = aav_84_pct > hi and aav_168_pct > hi
    direction = "agrees" if (aav_84_pct > 0 and aav_168_pct > 0) else "does NOT agree"
    verdict = ("the model OVER-predicts AAV monotherapy substrate reduction relative to the trial at both days"
               if both_above else "the model's reduction is not above the trial range at both days")
    return (f"{N_SEEDS} seeds ({MODEL_NAME}); AAV-only arm as coded here includes the FUS events. Direction {direction} "
            f"with the trial (reduction > 0). " + "; ".join(parts) + f". Magnitude: {verdict}. Caveat: whole-brain "
            "nmol/g burden vs one CSF lipid species, so only the normalized % change is compared; no RMSE.")


comparison_b["agreement_assessment"] = assess_aav()


# --- (c) SRT-only arm vs SRT literature ---
base_s, df_srt, stats_s = run_arm_replicated(3.0, 0.0, 200.0, [84, 168], fus_on=True)
srt_84, srt_168 = stats_s[84]["gm2_brain"], stats_s[168]["gm2_brain"]
srt_84_pct = pct_change(srt_84["mean"], baseline_gm2_brain)
srt_84_pct_sd = srt_84["sd"] / baseline_gm2_brain * 100.0
srt_168_pct = pct_change(srt_168["mean"], baseline_gm2_brain)
srt_168_pct_sd = srt_168["sd"] / baseline_gm2_brain * 100.0
# worst-case (max gm2_brain across seeds = smallest reduction) still checked
# explicitly below, since this arm turned out to have high seed-to-seed
# variance and a single point estimate would be misleading either way.
srt_84_pct_min = pct_change(srt_84["max"], baseline_gm2_brain)   # largest remaining gm2_brain -> smallest % reduction
srt_168_pct_min = pct_change(srt_168["max"], baseline_gm2_brain)

comparison_c = {
    "label": "SRT-only arm vs. published SRT literature for GM2 gangliosidosis / LSDs",
    "citations": [
        "Case report: Substrate reduction therapy with miglustat in chronic GM2 gangliosidosis type Sandhoff: results of a 3-year follow-up. J Inherit Metab Dis. 2010. PMID 20821051.",
        "Denny CA, Kasperzyk JL, Gorham KN, Bagel JH, Seyfried TN et al. (glucosylceramide synthase inhibitor study in Sandhoff mice), PMC3126858.",
    ],
    "literature_quantitative": {
        "miglustat_case_report_N": 1,
        "miglustat_case_report_finding": "minor effects on neurological progression over 3y (no substrate-level numbers given in abstract)",
        "sandhoff_mouse_GCS_inhibitor_brain_GM2_pct_of_untreated_days_56_84_112": "120-150% (INCREASE, not decrease)",
        "sandhoff_mouse_GCS_inhibitor_brain_GL1_fold_increase": ">10 to >20-fold",
        "sandhoff_mouse_GCS_inhibitor_liver_GM2_pct_reduction_day112": "40-60%",
        "sandhoff_mouse_GCS_inhibitor_median_survival_pct_extension": "34-41%",
        "pattern": "GCS-inhibitor-class SRT does NOT reliably reduce brain GM2 in Sandhoff mice (can INCREASE it); peripheral (liver) reduction is real; survival benefit likely via a non-substrate-reduction mechanism",
    },
    "used_for_calibration_originally": "NO. gm2_model_v2.py's SRT mechanism (Hill-function inhibition of brain synthesis rate, gated on brain drug level B_free) is a constructed mechanism, not fit to miglustat or GCS-inhibitor pharmacodynamic data.",
    "model_output": {
        "n_seeds": N_SEEDS,
        "baseline_gm2_brain": baseline_gm2_brain,
        "gm2_brain_at_day84_across_seeds": srt_84, "pct_reduction_at_day84_mean": srt_84_pct, "pct_reduction_at_day84_sd": srt_84_pct_sd,
        "gm2_brain_at_day168_across_seeds": srt_168, "pct_reduction_at_day168_mean": srt_168_pct, "pct_reduction_at_day168_sd": srt_168_pct_sd,
        "note_on_variance": (f"SD of % reduction across {N_SEEDS} seeds: day84 {srt_84_pct_sd:.1f} pp, "
                             f"day168 {srt_168_pct_sd:.1f} pp (AAV-only: {aav_84_pct_sd:.2f} / {aav_168_pct_sd:.2f} pp)."),
        "pct_reduction_at_day84_worst_case_min": srt_84_pct_min,
        "pct_reduction_at_day168_worst_case_min": srt_168_pct_min,
    },
    "agreement_assessment": None,  # filled by assess_srt()

}


def assess_srt():
    m84, m168 = matched_pct(stats_s, 84), matched_pct(stats_s, 168)
    best_168 = pct_change(srt_168["min"], baseline_gm2_brain)
    if m84 >= 120 and m168 >= 120:
        verdict = "AGREES with the Sandhoff-mouse brain data (brain GM2 at or above 120% of untreated)"
    elif m84 < 100 and m168 < 100:
        verdict = ("DISAGREES in direction with the Sandhoff-mouse brain data: the model's SRT lowers brain GM2 "
                   "below untreated, whereas the GCS inhibitor raised it to 120-150% of untreated")
    else:
        verdict = ("does not reproduce the Sandhoff-mouse brain increase to 120-150% of untreated "
                   "(model at or above untreated, but below 120%, at one or both days)")
    return (f"{N_SEEDS} seeds ({MODEL_NAME}); SRT-only arm as coded here includes the FUS events. "
            f"% reduction from the initial {baseline_gm2_brain:.0f} nmol/g: day 84 {srt_84_pct:.1f}% +/- "
            f"{srt_84_pct_sd:.1f} pp, day 168 {srt_168_pct:.1f}% +/- {srt_168_pct_sd:.1f} pp (seed range at day 168 "
            f"{srt_168_pct_min:.1f}% to {best_168:.1f}%; negative = increase). As % of untreated at the same day: "
            f"day 84 {m84:.1f}%, day 168 {m168:.1f}%. Verdict: {verdict}. The miglustat case report has no "
            "substrate numbers and is not used quantitatively.")


comparison_c["agreement_assessment"] = assess_srt()


out = {
    "task": "external_benchmark_comparison",
    "comparisons": {
        "a_untreated_vs_bley_2011": comparison_a,
        "b_aav_only_vs_eichler_2025": comparison_b,
        "c_srt_only_vs_srt_literature": comparison_c,
    },
    "run_meta": {
        "model_file": MODEL_NAME + ".py", "model_sha256_16": MODEL_SHA256,
        "n_seeds": N_SEEDS, "seeds": SEEDS, "dt": DT,
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "revision_note": (
            "Revised from an initial single-seed (seed=1) version: all three arms use N_SEEDS=10 "
            "replication. 2026-11-20: every agreement_assessment is generated from the computed numbers "
            "(assess_untreated/assess_aav/assess_srt); the earlier hard-coded v2-era prose was removed."
        ),
        "sources_checked_but_not_usable": [
            "Cachon-Gonzalez et al. original Sandhoff-mouse AAV2/1 paper: only a categorical "
            "survival-to-2y finding was recoverable via search snippets; no quantitative brain "
            "substrate/enzyme percentage was found, so it is cited for context only, not used "
            "as the quantitative AAV comparator.",
        ],
        "note_on_rmse": (
            "No RMSE is reported for any comparison: (a) Bley 2011 reports population survey ages/"
            "percentages, not a trajectory in the model's units; (b)/(c) the model's brain GM2 burden "
            "(nmol/g, whole-tissue) and the trials'/studies' CSF ganglioside species concentrations or "
            "categorical survival outcomes are not the same physical quantity. Percent-change-from-"
            "baseline is reported for (b)/(c) as a legitimate normalized comparison; RMSE was not "
            "forced where units/quantities were incommensurable, per the task instructions."
        ),
    },
}

outpath = os.environ.get("TASK9_OUT", os.path.join(DATA_DIR, "external_benchmark.json"))
if os.path.exists(outpath):
    sys.exit(f"ABORT: refusing to overwrite {outpath} (set TASK9_OUT to a new path)")
with open(outpath, "w") as f:
    json.dump(out, f, indent=2)

for key, comp in out["comparisons"].items():
    print(f"\n=== {key} ===")
    print(comp["agreement_assessment"])

print(f"\nWrote {outpath}")
