"""Step 1: independently verify the spurious first-order GM2 loss terms.

Imports the archived gm2_model_v2 unchanged, and builds an in-memory copy
of its source with ONLY '- 0.01 * G_B' and '- 0.05 * G_L' deleted (asserting
each replacement hits exactly once). Runs Tay-Sachs, 365 d, dt 0.2, seeds
0-19, untreated and tri-modal arms, and reports mean G_B at days 30/100/200/365.
"""
import json, os, sys, types, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import gm2_model_v2 as v2

src = open(v2.__file__).read()
for old in ("- brain_clear - 0.01 * G_B", "- liver_clear - 0.05 * G_L"):
    assert src.count(old) == 1, old
    src = src.replace(old, old.split(" - 0.0")[0])
nl = types.ModuleType("gm2_model_v2_noloss")
sys.modules[nl.__name__] = nl
exec(compile(src, "gm2_model_v2_noloss", "exec"), nl.__dict__)

DAYS = [0, 30, 100, 200, 365]
SEEDS = range(20)

def arm(mod, treated, seed):
    p = mod.make_base_params('tay-sachs')
    df = mod.simulate_milstein(mod.make_x0(p), 365.0, 0.2, p,
                               dose_mg_per_day=3.0 if treated else 0.0,
                               t4_admin_day=30.0, t4_dose_total=1.0 if treated else 0.0,
                               t4_pulse_width_days=1.0,
                               fus_events=mod.DEFAULT_FUS_EVENTS if treated else None, seed=seed)
    idx = [int(round(d / 0.2)) for d in DAYS]
    assert np.allclose(df['time_days'].values[idx], DAYS)
    return df['gm2_brain'].values[idx]

out = {}
t0 = time.time()
for name, mod in (("v2_as_coded", v2), ("loss_terms_removed", nl)):
    for a, tr in (("untreated", False), ("tri_modal", True)):
        m = np.mean([arm(mod, tr, s) for s in SEEDS], axis=0)
        out[f"{name}/{a}"] = dict(zip(map(str, DAYS), m.round(2).tolist()))
        print(f"{name:20s} {a:10s} " + "  ".join(f"d{d}={v:8.1f}" for d, v in zip(DAYS, m)), flush=True)
print(f"elapsed {time.time()-t0:.0f}s")
json.dump(out, open(os.path.join(HERE, "step1_verify_loss_terms.json"), "w"), indent=1)
