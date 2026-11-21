"""
part4_export.py -- prompt #4 (2026-11-21). Builds results/paper_inputs/sobol_rigor_summary.csv (one row per
parameter x prior; C1, C2, C4, C6 and the 40-noise-seed ST) from the committed rigor_c*.csv files and the
part4 outputs on scratch, and copies the part4 CSVs (D1, D2, C2 rank 1-6, C6 S2 artifact) into paper_inputs.
No model runs. Refuses to overwrite.
"""
import os
import shutil

import pandas as pd

PI = "/home1/11502/kartheek_nekkanti/gm2_outputs/results/paper_inputs"
P4 = "/scratch/11502/kartheek_nekkanti/gm2_m3_outputs/sobol_rigor/part4"


def out(df, name):
    p = os.path.join(PI, name)
    if os.path.exists(p):
        raise FileExistsError(p)
    df.to_csv(p, index=False)
    print(f"wrote {name} ({len(df)} rows, {os.path.getsize(p)} B)")


c1 = pd.read_csv(os.path.join(PI, "rigor_c1_sample_seed_replicates.csv"))
c4 = pd.read_csv(os.path.join(PI, "rigor_c4_dummy.csv"))
c6 = pd.read_csv(os.path.join(PI, "rigor_c6_index_sanity.csv"))
rk = pd.read_csv(os.path.join(P4, "c2_rank_probabilities_1to6.csv"))
key = ["prior", "parameter"]

st = c1[c1["index"] == "ST"][key + ["original", "orig_ci_lo", "orig_ci_hi", "orig_boot_se", "rep_mean", "rep_sd",
                                    "rep_min", "rep_max", "rep_sd_over_orig_boot_se", "n_rep_inside_orig_ci",
                                    "orig_ci_covers_rep_mean"]]
st.columns = key + ["runC_ST", "runC_ST_ci_lo", "runC_ST_ci_hi", "runC_ST_boot_se", "C1_rep_ST_mean", "C1_rep_ST_sd",
                    "C1_rep_ST_min", "C1_rep_ST_max", "C1_rep_sd_over_boot_se", "C1_n_rep_inside_runC_ci",
                    "C1_runC_ci_covers_rep_mean"]

c6r = c6[c6.design == "runC_seed20260816"][key + ["S1", "S1_ci_lo", "S1_ci_hi", "ST_minus_S1", "ST_minus_S1_ci_lo",
                                                  "ST_minus_S1_ci_hi", "S1_negative", "S1_ci_entirely_negative",
                                                  "ST_negative", "sum_S1", "sum_ST"]]
c6r = c6r.rename(columns={c: f"C6_{c}" if c not in key else c for c in c6r.columns})
c6r = c6r.rename(columns={"C6_S1": "runC_S1", "C6_S1_ci_lo": "runC_S1_ci_lo", "C6_S1_ci_hi": "runC_S1_ci_hi"})

c4r = c4[~c4.is_dummy][key + ["ST", "ST_ci_lo", "ST_ci_hi", "dummy_floor_ST_ci_hi", "ST_ci_overlaps_dummy_floor"]]
c4r.columns = key + ["C4_D16_ST", "C4_D16_ST_ci_lo", "C4_D16_ST_ci_hi", "C4_dummy_floor_ST_ci_hi",
                     "C4_ST_ci_overlaps_dummy_floor"]

pcols = ["P_top2", "P_top5", "P_top6"] + [f"P_rank{r}" for r in range(1, 7)]
parts = []
for src, pre in [("orig_bootstrap_B1000", "C2boot_"), ("replicate_bootstraps_pooled", "C2repboot_"),
                 ("replicate_point_estimates", "C2reppts_"), ("noise40_bootstrap_B1000", "C7n40_")]:
    s = rk[rk.source == src]
    cols = pcols + (["ST_point", "ST_ci_lo", "ST_ci_hi", "rank_point"] if src.startswith(("noise40", "orig")) else [])
    s = s[key + cols].rename(columns={c: pre + c for c in cols})
    parts.append(s)

df = st.merge(c6r, on=key, how="left").merge(c4r, on=key, how="left")
for s in parts:
    df = df.merge(s, on=key, how="left")
df = df.drop(columns=["C2boot_ST_point", "C2boot_ST_ci_lo", "C2boot_ST_ci_hi"]).rename(
    columns={"C2boot_rank_point": "runC_rank", "C7n40_ST_point": "ST_40noise_seeds",
             "C7n40_ST_ci_lo": "ST_40noise_ci_lo", "C7n40_ST_ci_hi": "ST_40noise_ci_hi",
             "C7n40_rank_point": "rank_40noise_seeds"})
df = df.sort_values(["prior", "runC_rank"]).reset_index(drop=True)
assert len(df) == 42, len(df)
out(df, "sobol_rigor_summary.csv")

for f in ["factorial_raw_per_seed.csv", "trajectories_tay_sachs_states.csv"]:
    dst = os.path.join(PI, f)
    if os.path.exists(dst):
        raise FileExistsError(dst)
    shutil.copy2(os.path.join(P4, f), dst)
    print("copied", f, os.path.getsize(dst), "B")
for src, f in [("c2_rank_probabilities_1to6.csv", "rigor_c2_rank_probabilities_1to6.csv"),
               ("c6_s2_structural_zero_artifact.csv", "rigor_c6_s2_structural_zero_artifact.csv"),
               ("d1_spot_rerun_check.csv", "factorial_raw_per_seed_spotcheck.csv"),
               ("d2_day365_consistency_check_v2.csv", "trajectories_tay_sachs_states_check.csv")]:
    dst = os.path.join(PI, f)
    if os.path.exists(dst):
        raise FileExistsError(dst)
    shutil.copy2(os.path.join(P4, src), dst)
    print("copied", f, os.path.getsize(dst), "B")
