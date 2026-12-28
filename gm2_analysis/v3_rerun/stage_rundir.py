"""
stage_rundir.py -- build a flat TACC run directory for the v2 or v3 model.

The archived drivers were run from ONE flat directory on $WORK
(/work/11502/kartheek_nekkanti/vista/gm2_sobol: drivers + model + data/ side
by side, `cd $SLURM_SUBMIT_DIR; python3 <driver>.py`). Several drivers write
to os.path.join(dirname(__file__), "data/...") and hash ./gm2_model_v2.py, so
they cannot run in place from the repo's split layout. This script recreates
that flat layout in a scratch directory.

  MODEL=v2: drivers copied byte-for-byte (except path fixes for the two
            task_outputs scripts that assumed the repo layout).
  MODEL=v3: same, plus mechanical substitutions that point each driver at
            gm2_model_v3 (and gm2_model_v3_acoustic_fus) instead of v2.
            Every substitution is listed below, asserted to hit the expected
            number of times, and recorded with a unified diff in
            STAGING_MANIFEST.json. NO configuration value (N, seeds, dt,
            tmax, bounds, sample seeds, bootstrap B/seed) is touched.

gm2_model_v2.py itself is always copied in unmodified (sha256 checked), since
run_acoustic_fus_analysis.py verifies it, and the v2 rundir needs it to run.

Usage: python3 stage_rundir.py {v2|v3} DEST
"""
import difflib
import hashlib
import json
import os
import re
import sys

REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
GA = os.path.join(REPO, "gm2_analysis")
WORKDIR = "/work/11502/kartheek_nekkanti/vista/gm2_sobol"
FROM_WORK = os.path.join(GA, "v3_rerun", "drivers_from_work")  # verbatim copies, committed
V2_SHA = "6693427fa909a0a95093cf6797890c6c4004912fd2a54b7c9e9966e77fa8a4a6"

# (staged name, source path)
FILES = {
    # models
    "gm2_model_v2.py": os.path.join(GA, "gm2_model_v2.py"),
    "gm2_model_v3.py": os.path.join(GA, "gm2_model_v3.py"),
    "gm2_model_v2_acoustic_fus.py": os.path.join(GA, "acoustic_robustness_check", "gm2_model_v2_acoustic_fus.py"),
    "gm2_model_v3_acoustic_fus.py": os.path.join(GA, "acoustic_robustness_check", "gm2_model_v3_acoustic_fus.py"),
    # archived drivers (repo)
    **{f: os.path.join(GA, "drivers", f) for f in [
        "factorial_arms_shapley.py", "gm2_solver.py", "lsd_disease_params.py", "parallel_eval.py",
        "run_acoustic_fus_analysis.py", "sobol_driver_lsd.py", "sobol_driver_v2.py", "task1_full14.py",
        "task2_convergence_grid.py", "task2c_convergence_grid_second_order_true.py",
        "task3_saturation_sweep.py", "task5_paired_contrasts.py", "task6_cross_disease.py",
        "derive_fus_gain_mapping.py"]},
    "trajectory_driver.py": os.path.join(REPO, "archive", "trajectory_driver.py"),
    "verification_tests.py": os.path.join(REPO, "task_outputs", "verification_tests.py"),
    "task9_external_benchmark.py": os.path.join(REPO, "task_outputs", "task9_external_benchmark.py"),
    "task9b_matched_benchmark.py": os.path.join(REPO, "task_outputs", "task9b_matched_benchmark.py"),
    "task10_seed_sensitivity.py": os.path.join(REPO, "task_outputs", "seed_sensitivity", "task10_seed_sensitivity.py"),
    # drivers that only exist on $WORK (copied verbatim into the repo)
    **{f: os.path.join(FROM_WORK, f) for f in [
        "factorial_arms_shapley_dt005.py", "task5_paired_contrasts_dt005.py",
        "diag_dt_convergence_dt005.py", "task3b_saturation_sweep_extended.py"]},
    # new v3-rerun driver
    "task3v3_saturation_sweep.py": os.path.join(GA, "v3_rerun", "task3v3_saturation_sweep.py"),
    "timing_test.py": os.path.join(GA, "v3_rerun", "timing_test.py"),
}

# Substitutions applied for BOTH models (layout fixes only): (old, new, expected_count)
LAYOUT = {
    "task9b_matched_benchmark.py": [
        ('MODEL_DIR = os.path.abspath(os.path.join(HERE, "..", "gm2_analysis"))', 'MODEL_DIR = HERE', 1),
        ('outpath = os.path.join(HERE, "external_benchmark_matched.json")',
         'outpath = os.path.join(HERE, "data", "external_benchmark_matched.json")', 1),
    ],
    "task10_seed_sensitivity.py": [
        ('MODEL_DIR = os.path.abspath(os.path.join(HERE, "..", "..", "gm2_analysis"))', 'MODEL_DIR = HERE', 1),
        ('DRIVER_DIR = os.path.join(MODEL_DIR, "drivers")', 'DRIVER_DIR = HERE', 1),
    ],
}

# v3-only substitutions: point at gm2_model_v3. (old, new, expected_count)
# count None = may hit 0 times (not every driver uses both import forms); after
# staging, check_v3_imports() asserts no v2 model import is left anywhere.
IMPORT_V3 = [("from gm2_model_v2 import", "from gm2_model_v3 import", None),
             ("import gm2_model_v2 as", "import gm2_model_v3 as", None)]
FNAME_V3 = [('"gm2_model_v2.py"', '"gm2_model_v3.py"', None)]
V3 = {
    "factorial_arms_shapley.py": IMPORT_V3,
    "factorial_arms_shapley_dt005.py": IMPORT_V3,
    "sobol_driver_v2.py": IMPORT_V3,
    "sobol_driver_lsd.py": IMPORT_V3,
    "task1_full14.py": IMPORT_V3 + FNAME_V3,
    "task2_convergence_grid.py": IMPORT_V3 + FNAME_V3,
    "task2c_convergence_grid_second_order_true.py": IMPORT_V3 + FNAME_V3,
    "task3b_saturation_sweep_extended.py": IMPORT_V3 + FNAME_V3,
    "task3_saturation_sweep.py": IMPORT_V3 + FNAME_V3,
    "task6_cross_disease.py": IMPORT_V3 + FNAME_V3,
    "diag_dt_convergence_dt005.py": IMPORT_V3,
    "trajectory_driver.py": IMPORT_V3,
    "verification_tests.py": IMPORT_V3 + FNAME_V3,
    "task9_external_benchmark.py": IMPORT_V3 + FNAME_V3,
    "task9b_matched_benchmark.py": IMPORT_V3 + FNAME_V3,
    # run_acoustic: only the model import; its check_untouched() keeps verifying v2.
    "run_acoustic_fus_analysis.py": [("import gm2_model_v2_acoustic_fus as model",
                                      "import gm2_model_v3_acoustic_fus as model", 1)],
    "task10_seed_sensitivity.py": IMPORT_V3 + FNAME_V3 + [
        ('"gm2_analysis/gm2_model_v2.py"', '"gm2_analysis/gm2_model_v3.py"', 1),
        ('EXPECTED_SHA_PREFIX = "6693427fa909a0a9"', 'EXPECTED_SHA_PREFIX = "{V3_SHA16}"', 1),
    ],
}


def sha(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def apply(text, subs, fname):
    log = []
    for sub in subs:
        old, new, expected = sub
        new = new.replace("{V3_SHA16}", sha(FILES["gm2_model_v3.py"])[:16])
        n = text.count(old)
        if expected is None and n == 0:
            continue
        if expected is not None and n != expected:
            sys.exit(f"ABORT: {fname}: expected {sub[2]} hits of {old!r}, got {n}")
        text = text.replace(old, new)
        log.append({"old": old, "new": new, "count": n})
    return text, log


V2_IMPORT = re.compile(r"^\s*(from\s+gm2_model_v2(_acoustic_fus)?\s+import|import\s+gm2_model_v2(_acoustic_fus)?\b)", re.M)


def check_v3_imports(name, text):
    bad = V2_IMPORT.findall(text)
    if bad:
        sys.exit(f"ABORT: {name} still imports a v2 model after v3 staging: {bad}")


def main():
    model, dest = sys.argv[1], os.path.abspath(sys.argv[2])
    assert model in ("v2", "v3")
    if sha(FILES["gm2_model_v2.py"]) != V2_SHA:
        sys.exit("ABORT: gm2_model_v2.py hash mismatch")
    if os.path.exists(dest):
        sys.exit(f"ABORT: {dest} exists; refusing to overwrite a run directory")
    for sub in ("data/refined_dt0.05", "data/trajectories", "logs"):
        os.makedirs(os.path.join(dest, sub))

    manifest = {"model": model, "repo": REPO, "files": {}}
    for name, src in FILES.items():
        text = open(src).read()
        subs = LAYOUT.get(name, []) + (V3.get(name, []) if model == "v3" else [])
        new, log = apply(text, subs, name) if subs else (text, [])
        if model == "v3" and not name.startswith("gm2_model_v2"):
            check_v3_imports(name, new)
        if name in ("task9b_matched_benchmark.py", "task10_seed_sensitivity.py") and model == "v3":
            # these two compute sha256 of MODEL_FILE; make sure it is v3 now
            assert 'gm2_model_v3.py' in new, name
        with open(os.path.join(dest, name), "w") as f:
            f.write(new)
        manifest["files"][name] = {
            "source": src, "source_sha256": sha(src), "staged_sha256": sha(os.path.join(dest, name)),
            "substitutions": log,
            "diff": "".join(difflib.unified_diff(text.splitlines(True), new.splitlines(True), src, name)) if log else "",
        }
    assert sha(os.path.join(dest, "gm2_model_v2.py")) == V2_SHA
    manifest["gm2_model_v3_sha256"] = sha(os.path.join(dest, "gm2_model_v3.py"))
    json.dump(manifest, open(os.path.join(dest, "STAGING_MANIFEST.json"), "w"), indent=1)
    print(f"staged {len(FILES)} files for {model} into {dest}")
    for name, m in manifest["files"].items():
        if m["substitutions"]:
            print(f"  {name}: " + "; ".join(f"{s['old']!r}->{s['new']!r} x{s['count']}" for s in m["substitutions"]))


if __name__ == "__main__":
    main()
