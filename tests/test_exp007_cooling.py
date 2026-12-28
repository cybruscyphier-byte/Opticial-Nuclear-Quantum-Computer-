import numpy as np
import pytest

from th229_qccd.exp007_cooling import (
    cooling_occupation,
    effective_mode_temperature,
    ld_rms,
    sideband_coupling_ratios,
    simulate_cooling_qutip,
)


def test_cooling_starts_at_initial_occupation():
    assert cooling_occupation(0.0, 20.0, 0.05, 2.0) == pytest.approx(20.0)


def test_cooling_approaches_target():
    assert cooling_occupation(100.0, 20.0, 0.05, 2.0) == pytest.approx(0.05)


def test_faster_cooling_gives_lower_occupation():
    slow = cooling_occupation(1.0, 20.0, 0.05, 0.5)
    fast = cooling_occupation(1.0, 20.0, 0.05, 5.0)
    assert fast < slow


def test_zero_rate_preserves_occupation():
    assert cooling_occupation(5.0, 20.0, 0.05, 0.0) == pytest.approx(20.0)


def test_target_must_not_exceed_initial():
    with pytest.raises(ValueError):
        cooling_occupation(1.0, 1.0, 2.0, 1.0)


def test_negative_time_rejected():
    with pytest.raises(ValueError):
        cooling_occupation(-1.0, 2.0, 0.1, 1.0)


def test_negative_rate_rejected():
    with pytest.raises(ValueError):
        cooling_occupation(1.0, 2.0, 0.1, -1.0)


def test_ld_rms_decreases_during_cooling():
    assert ld_rms(0.2, 0.1) < ld_rms(0.2, 10.0)


def test_ld_rms_ground_state_limit():
    assert ld_rms(0.2, 0.0) == pytest.approx(0.2)


def test_red_sideband_vanishes_at_zero_occupation():
    red, blue = sideband_coupling_ratios(0.2, 0.0)
    assert red == pytest.approx(0.0)
    assert blue == pytest.approx(0.2)


def test_effective_temperature_increases_with_occupation():
    assert effective_mode_temperature(10.0, 1e6) > effective_mode_temperature(1.0, 1e6)


def test_zero_occupation_has_zero_thermal_temperature():
    assert effective_mode_temperature(0.0, 1e6) == 0.0


def test_invalid_temperature_inputs_rejected():
    with pytest.raises(ValueError):
        effective_mode_temperature(-1.0, 1e6)
    with pytest.raises(ValueError):
        effective_mode_temperature(1.0, 0.0)


def test_qutip_cooling_matches_analytic_model():
    frame = simulate_cooling_qutip(
        initial_nbar=4.0, target_nbar=0.1, cooling_rate_per_s=1.5,
        duration_s=2.0, n_time_points=41, cutoff=40,
    )
    assert frame["nbar_qutip"].iloc[-1] < frame["nbar_qutip"].iloc[0]
    assert frame["absolute_error"].max() < 0.03


def test_qutip_zero_rate_is_constant():
    frame = simulate_cooling_qutip(
        initial_nbar=2.0, target_nbar=0.1, cooling_rate_per_s=0.0,
        duration_s=1.0, n_time_points=11, cutoff=30,
    )
    assert np.allclose(frame["nbar_qutip"], 2.0)
