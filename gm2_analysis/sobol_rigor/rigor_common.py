"""
rigor_common.py -- shared setup for the Sobol-rigor runs (Parts B/C, 2026-11-20).

Default model M3 = gm2_model_v3_m3.py (v3 with sigma_g 0.01), imported read-only
from the staged run directory $SCRATCH/gm2_m3_outputs/rundir_m3 (the same copy
every M3 paper result used). Model hashes are checked at import; gm2_model_v2.py
is never imported or touched here.

All outputs go under OUT_ROOT (new directory). No function in this package
overwrites an existing file: save_new() refuses, and run steps skip work whose
output file already exists (resume, not overwrite).
"""
import hashlib
import json
import os
import sys

import numpy as np

RUNDIR = "/scratch/11502/kartheek_nekkanti/gm2_m3_outputs/rundir_m3"
OUT_ROOT = "/scratch/11502/kartheek_nekkanti/gm2_m3_outputs/sobol_rigor"
SEEDSENS = os.path.join(RUNDIR, "seedsens_N256")      # task10 run A/B/C outputs (M3)
sys.path.insert(0, RUNDIR)

SHA_PREFIX = {
    "gm2_model_v3_m3.py": "81c2ce15c561e086",
    "gm2_model_v3.py": "d4e571684faf0568",
}


def sha256(path):
    with open(path, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


MODEL_SHA = {}
for _f, _p in SHA_PREFIX.items():
    _h = sha256(os.path.join(RUNDIR, _f))
    if not _h.startswith(_p):
        sys.exit(f"ABORT: {_f} sha256 {_h} != expected prefix {_p}")
    MODEL_SHA[_f] = _h

import sobol_driver_v2 as sdv2  # noqa: E402  (imports gm2_model_v3_m3 in the rundir)
import gm2_model_v3_m3 as m3  # noqa: E402

assert m3.make_base_params("tay-sachs")["sigma_g"] == 0.01

PARAM_NAMES = list(sdv2.PARAM_NAMES)
PRIORS = ["as_documented", "equal_width", "tier1_promotion"]
DUMMIES = ["dummy_1", "dummy_2"]
STRUCT_ZERO = ["inf_threshold", "k_inf", "k_res", "rho_g", "rho_i"]

N_MAIN = 256
ORIG_SAMPLE_SEED = 20260816
REPLICATE_SAMPLE_SEEDS = list(range(1001, 1011))  # C1: fixed before any result was seen
AVG_SEEDS = list(range(10))
BOOT_B = 1000
BOOT_SEED = 8162026      # = task10 run C
GRID_BOOT_SEED = 42      # = extras_paper.py convfull (convergence grid)
DT = 0.2
TMAX = 365.0


def problem_for(prior, dummies=False):
    names = PARAM_NAMES + (DUMMIES if dummies else [])
    bounds = sdv2.make_bounds(prior) + ([[0.0, 1.0]] * len(DUMMIES) if dummies else [])
    return {"num_vars": len(names), "names": names, "bounds": bounds}


def eval_row(args):
    """args = (arm, names, row, seed) -> day-365 Tay-Sachs brain GM2 (nmol/g).

    tri_modal  : exactly task10 run C's call (run_single, SRT 3 mg/d, AAV dose = sampled
                 t4_dose_total, DEFAULT_FUS_EVENTS) -- the main Sobol arm.
    untreated  : SRT 0, AAV 0, no FUS (factorial_arms_shapley.run_arm(False, False, False)).
    aav_mono   : SRT 0, AAV dose = sampled t4_dose_total, no FUS.
    Columns whose name starts with 'dummy_' are dropped before the model sees the row.
    """
    arm, names, row, seed = args
    ov = {k: float(v) for k, v in zip(names, row) if not k.startswith("dummy_")}
    dose_total = ov.pop("t4_dose_total")
    if arm == "tri_modal":
        return m3.run_single(ov, dt=DT, tmax_days=TMAX, seed=int(seed), t4_dose_total=dose_total)
    base = m3.make_base_params("tay-sachs")
    base.update(ov)
    x0 = m3.make_x0(base)
    if arm == "untreated":
        dose, t4 = 0.0, 0.0
    elif arm == "aav_mono":
        dose, t4 = 0.0, dose_total
    else:
        raise ValueError(arm)
    df = m3.simulate_milstein(x0, TMAX, DT, base, dose_mg_per_day=dose, t4_admin_day=30.0,
                              t4_dose_total=t4, t4_pulse_width_days=1.0, fus_events=None,
                              seed=int(seed))
    return float(df["gm2_brain"].iloc[-1])


def save_new(path, obj):
    """Write .npy or .json; refuse to overwrite."""
    if os.path.exists(path):
        raise FileExistsError(f"refusing to overwrite {path}")
    os.makedirs(os.path.dirname(path), exist_ok=True)
    if path.endswith(".npy"):
        np.save(path, obj)
    else:
        with open(path, "w") as f:
            json.dump(obj, f, indent=1)


def jload(path):
    with open(path) as f:
        return json.load(f)
