"""
test_release_suite.py -- release-readiness tests (prompt #5, 2026-11-24). Run with pytest from the repo root:
    python3 -m pytest -v gm2_analysis/tests gm2_analysis/rebound_cause gm2_analysis/sobol_rigor/test_milstein_m3.py

  test_v2_sha                         archived gm2_model_v2.py unchanged (6693427fa909a0a9...)
  test_v3_loss_term_restoration       v3 with gm2_loss_brain=0.01, gm2_loss_liver=0.05 reproduces v2 bit-for-bit
                                      (v3_rerun/test_gm2_model_v3.test_a: 40 trajectories, run_single, LSD path, acoustic)
  test_m3_loss_term_restoration       M3 with v2 loss terms AND sigma_g=0.06 reproduces v2 bit-for-bit (3 seeds x 2 arms)
  test_structural_zero_five_params    inf_threshold, k_inf, k_res, rho_g, rho_i at their as_documented bounds leave the
                                      M3 brain-GM2 path exactly unchanged (tri-modal and untreated, seed 42, 365 d)
  test_no_identical_disease_outputs   the nine diseases give pairwise-distinct M3 outputs (nominal tri-modal, seed 0),
                                      and the exported cross-disease Sobol rows and mean trajectories are pairwise distinct
  test_m3_verification_tests          the 5 verification tests as staged for M3 (rundir verification_tests.py; source
                                      task_outputs/verification_tests.py with the model import renamed)
                                      called in-process; nothing is written
  test_variability_sweep_equivalence  v3_rerun/variability_sweep/test_equivalence.py (exact-Milstein M1 == v3)
"""
import hashlib
import importlib
import itertools
import os
import subprocess
import sys

import numpy as np
import pandas as pd
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
GA = os.path.dirname(HERE)
REPO = os.path.dirname(GA)
PAPER = os.path.join(REPO, "results", "paper_inputs")
sys.path.insert(0, os.path.join(GA, "sobol_rigor"))
import rigor_common as rc  # noqa: E402  (hash-checked M3 + v3 from the staged rundir)

m3 = rc.m3
V2_SHA = "6693427fa909a0a95093cf6797890c6c4004912fd2a54b7c9e9966e77fa8a4a6"
V2_LOSS = {"gm2_loss_brain": 0.01, "gm2_loss_liver": 0.05}
FIVE = ["inf_threshold", "k_inf", "k_res", "rho_g", "rho_i"]
NINE = ["tay-sachs", "sandhoff", "pompe", "gm1_infantile", "mps1_hurler", "mld_late_infantile", "cln2",
        "niemann_pick_c", "fabry"]


def _sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def _sim(mod, p, srt, aav, fus, tmax=365.0, seed=0):
    return mod.simulate_milstein(mod.make_x0(p), tmax, 0.2, p, dose_mg_per_day=3.0 if srt else 0.0, t4_admin_day=30.0,
                                 t4_dose_total=1.0 if aav else 0.0, t4_pulse_width_days=1.0,
                                 fus_events=mod.DEFAULT_FUS_EVENTS if fus else None, seed=seed)


def test_v2_sha():
    assert _sha(os.path.join(GA, "gm2_model_v2.py")) == V2_SHA
    assert _sha(os.path.join(rc.RUNDIR, "gm2_model_v2.py")) == V2_SHA


def test_v3_loss_term_restoration():
    sys.path.insert(0, os.path.join(GA, "v3_rerun"))
    t = importlib.import_module("test_gm2_model_v3")
    t.test_a()
    r = t.results["a_v3_with_v2_loss_reproduces_v2_bit_for_bit"]
    assert r["n_identical"] == r["n_trajectory_cases"] == 40
    assert r["passed"]


def test_m3_loss_term_restoration():
    sys.path.insert(0, GA)
    v2 = importlib.import_module("gm2_model_v2")
    for seed, (s, a, f) in itertools.product((0, 42, 199), ((0, 0, 0), (1, 1, 1))):
        p2 = v2.make_base_params("tay-sachs")
        p3 = m3.make_base_params("tay-sachs")
        p3.update(V2_LOSS, sigma_g=0.06)
        assert np.array_equal(_sim(v2, p2, s, a, f, seed=seed).values, _sim(m3, p3, s, a, f, seed=seed).values)


@pytest.mark.parametrize("arm", [(1, 1, 1), (0, 0, 0)], ids=["tri_modal", "untreated"])
def test_structural_zero_five_params(arm):
    bounds = dict(zip(rc.PARAM_NAMES, rc.sdv2.make_bounds("as_documented")))
    ref = _sim(m3, m3.make_base_params("tay-sachs"), *arm, seed=42)["gm2_brain"].to_numpy()
    for p in FIVE:
        for val in bounds[p]:
            q = m3.make_base_params("tay-sachs")
            q[p] = val
            g = _sim(m3, q, *arm, seed=42)["gm2_brain"].to_numpy()
            assert np.array_equal(g, ref), f"{p}={val} changes gm2_brain"


def test_no_identical_disease_outputs():
    sys.path.insert(0, rc.RUNDIR)
    td = importlib.import_module("trajectory_driver")
    assert td.simulate_milstein is m3.simulate_milstein  # staged copy uses M3
    out = {}
    for d in NINE:
        p = td.get_disease_baseline(d)
        out[d] = _sim(m3, p, 1, 1, 1, tmax=120.0, seed=0)["gm2_brain"].to_numpy()
    for a, b in itertools.combinations(NINE, 2):
        assert not np.array_equal(out[a], out[b]), f"{a} and {b} give identical model output"
    cd = pd.read_csv(os.path.join(PAPER, "crossdisease_nine.csv"))
    assert sorted(cd.disease.unique()) == sorted(NINE)
    for pr, g in cd.groupby("prior"):
        v = g[["ST_dom", "ST_entry_rate", "ST_fus_gain", "ST_second"]].to_numpy()
        assert len({tuple(r) for r in v}) == len(v), f"identical cross-disease Sobol rows ({pr})"
    tr = pd.read_csv(os.path.join(PAPER, "trajectories_nine_diseases.csv"))
    sig = {d: tuple(g["mean"].round(12)) for d, g in tr.groupby("disease")}
    assert len(set(sig.values())) == len(sig) == 9


def test_m3_verification_tests():
    old = list(sys.path)
    sys.path.insert(0, rc.RUNDIR)
    try:
        vt = importlib.import_module("verification_tests")
        assert os.path.dirname(os.path.abspath(vt.__file__)) == rc.RUNDIR
        for name in ("test_a", "test_b", "test_c", "test_d", "test_e"):
            getattr(vt, name)()
        assert len(vt.results) == 5 and all(r["passed"] for r in vt.results), [(r["test_name"], r["passed"]) for r in vt.results]
    finally:
        sys.path[:] = old


def test_variability_sweep_equivalence():
    p = os.path.join(GA, "v3_rerun", "variability_sweep", "test_equivalence.py")
    r = subprocess.run([sys.executable, p], capture_output=True, text=True, cwd=os.path.dirname(p))
    assert r.returncode == 0, r.stdout[-2000:] + r.stderr[-2000:]
