"""Equivalence + sanity tests for gm2_model_v3_noise (PRESPEC 'Expected check'). Usage: python3 test_equivalence.py [OUT_JSON]"""
import json, os, sys, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")))
import gm2_model_v3 as v3
import gm2_model_v3_noise as nz

res = {}
for seed in (0, 1, 42):
    for arm, (dose, t4, fus) in {"untreated": (0.0, 0.0, None), "tri": (3.0, 1.0, v3.DEFAULT_FUS_EVENTS)}.items():
        p = v3.make_base_params("tay-sachs")
        t0 = time.time()
        ref = v3.simulate_milstein(v3.make_x0(p), 365.0, 0.2, p, dose_mg_per_day=dose, t4_admin_day=30.0,
                                   t4_dose_total=t4, t4_pulse_width_days=1.0, fus_events=fus, seed=seed)
        t_ref = time.time() - t0
        ref = ref[v3.STATE_NAMES].values
        t0 = time.time()
        a = nz.simulate(p, dose_mg_per_day=dose, t4_dose_total=t4, fus_events=fus, seed=seed, milstein="v3", record="path")
        t_new = time.time() - t0
        e = nz.simulate(p, dose_mg_per_day=dose, t4_dose_total=t4, fus_events=fus, seed=seed, record="path")
        res[f"{arm}_seed{seed}"] = {
            "v3corr_max_abs_diff_all_states_all_steps": float(np.abs(a - ref).max()),
            "exact_vs_v3_max_abs_diff_GB": float(np.abs(e[:, 6] - ref[:, 6]).max()),
            "exact_vs_v3_max_rel_diff_all": float((np.abs(e - ref) / np.maximum(np.abs(ref), 1e-6)).max()),
            "GB_d365_v3": float(ref[-1, 6]), "GB_d365_exact": float(e[-1, 6]),
            "s_per_run_v3": t_ref, "s_per_run_new": t_new}
        print(arm, seed, res[f"{arm}_seed{seed}"], flush=True)
# lognormal multiplier: mean 1 and CV as specified (200k draws), and determinism
for cv in (0.10, 0.25, 0.50):
    m = np.array([nz.patient_multiplier(s, cv) for s in range(200000)])
    res[f"multiplier_cv{cv}"] = {"mean": float(m.mean()), "cv": float(m.std() / m.mean()),
                                 "seed0": nz.patient_multiplier(0, cv), "seed0_repeat": nz.patient_multiplier(0, cv)}
    print(cv, res[f"multiplier_cv{cv}"])
ok = all(v["v3corr_max_abs_diff_all_states_all_steps"] == 0.0 for k, v in res.items() if "seed" in k and "multiplier" not in k)
ok &= all(abs(v["mean"] - 1) < 0.01 and abs(v["cv"] / float(k[13:]) - 1) < 0.03 for k, v in res.items() if k.startswith("multiplier"))
res["passed"] = bool(ok)
print("PASSED" if ok else "FAILED")
if len(sys.argv) > 1:
    json.dump(res, open(sys.argv[1], "w"), indent=2)
sys.exit(0 if ok else 1)
