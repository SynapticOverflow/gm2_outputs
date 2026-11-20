"""Step 3: does the staged v2 pipeline reproduce the ARCHIVED factorial /
Shapley / paired-contrast outputs? Compares rundir_v2/data/* against
gm2_analysis/factorial_shapley_outputs/* (raw per-seed burdens, arm means,
Shapley-with-CI, paired contrasts). Usage: python3 compare_v2_baseline.py RUNDIR_V2 OUT_JSON"""
import json, os, sys
import numpy as np
REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
ARCH = os.path.join(REPO, "gm2_analysis", "factorial_shapley_outputs")
run = os.path.join(sys.argv[1], "data")
out, ok = {}, True
for suf in ("_day45", "_day90", "_day180", ""):
    a = json.load(open(os.path.join(ARCH, f"factorial_arms_shapley{suf}.json")))
    b = json.load(open(os.path.join(run, f"factorial_arms_shapley{suf}.json")))
    ra = np.array([x["raw_burden"] for x in a["arms"]]); rb = np.array([x["raw_burden"] for x in b["arms"]])
    d = float(np.max(np.abs(ra - rb)))
    out[f"factorial{suf or '_day365'}"] = {"max_abs_diff_raw": d, "bit_identical": bool(np.array_equal(ra, rb)),
        "untreated_mean_archived": a["no_treatment_burden"], "untreated_mean_rerun": b["no_treatment_burden"],
        "shapley_archived": a["shapley_benefit"], "shapley_rerun": b["shapley_benefit"]}
    ok &= d == 0.0
for name in ("shapley_with_ci", "paired_contrasts"):
    a = json.load(open(os.path.join(ARCH, f"{name}.json"))); b = json.load(open(os.path.join(run, f"{name}.json")))
    a.pop("run_meta", None); b.pop("run_meta", None)
    out[name + "_identical"] = a == b; ok &= a == b
f = out["factorial_day365"]; tb = sum(f["shapley_rerun"].values())
out["day365_shapley_share_pct_rerun"] = {k: 100 * v / tb for k, v in f["shapley_rerun"].items()}
out["reproduces_archive"] = bool(ok)
json.dump(out, open(sys.argv[2], "w"), indent=1)
print(json.dumps({k: v for k, v in out.items() if not k.startswith("factorial")}, indent=1))
for k, v in out.items():
    if k.startswith("factorial"):
        print(k, "bit_identical" if v["bit_identical"] else f"MAX DIFF {v['max_abs_diff_raw']}", "untreated", v["untreated_mean_rerun"])
sys.exit(0 if ok else 1)
