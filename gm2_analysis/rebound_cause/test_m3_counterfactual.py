"""pytest: the counterfactual loop with flags off is bit-identical to M3; the E hold is exact. Short horizon (150 d)."""
import numpy as np
import m3_counterfactual as cf

m3 = cf.m3


def _ref(seed, tmax):
    p = m3.make_base_params("tay-sachs")
    return m3.simulate_milstein(m3.make_x0(p), tmax, 0.2, p, dose_mg_per_day=3.0, t4_admin_day=30.0, t4_dose_total=1.0,
                                t4_pulse_width_days=1.0, fus_events=m3.DEFAULT_FUS_EVENTS, seed=seed).to_numpy()


def test_flag_off_bit_identical():
    for s in (0, 7):
        assert np.array_equal(cf.run_arm("a_BASE", s, tmax_days=150.0).to_numpy(), _ref(s, 150.0))


def test_hold_E_exact():
    h = cf.run_arm("b_HOLD_E_d100", 3, tmax_days=150.0).to_numpy()
    b = _ref(3, 150.0)
    assert np.array_equal(h[:501], b[:501])
    assert np.all(h[500:, cf.E_IDX] == h[500, cf.E_IDX])
    assert not np.array_equal(h[501:, 6], b[501:, 6])
