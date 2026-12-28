import math
import numpy as np
import pytest

from th229_qccd.exp005_rabi import (
    calculate_summary, rabi_cyclic_hz_from_intensity,
    pi_pulse_duration_s, ideal_excited_probability, simulate_qutip,
    T1_S,
)

def test_reference_rabi_anchor():
    assert math.isclose(rabi_cyclic_hz_from_intensity(10.0), 1.0, rel_tol=1e-12)

def test_rabi_scales_as_sqrt_intensity():
    f1 = rabi_cyclic_hz_from_intensity(10.0)
    f4 = rabi_cyclic_hz_from_intensity(40.0)
    assert math.isclose(f4 / f1, 2.0, rel_tol=1e-12)

def test_pi_pulse_duration():
    assert math.isclose(pi_pulse_duration_s(1.0), 0.5, rel_tol=1e-12)
    assert math.isclose(pi_pulse_duration_s(2.0), 0.25, rel_tol=1e-12)

def test_resonant_pi_pulse_transfers_population():
    p = ideal_excited_probability(np.array([0.5]), 1.0, 0.0)
    assert math.isclose(float(p[0]), 1.0, rel_tol=0, abs_tol=1e-12)

def test_detuning_reduces_maximum_excitation():
    on = ideal_excited_probability(np.array([0.5]), 1.0, 0.0)[0]
    off = ideal_excited_probability(np.array([0.5]), 1.0, 0.5)[0]
    assert off < on

def test_ideal_probability_is_bounded():
    times = np.linspace(0, 10, 1001)
    p = ideal_excited_probability(times, 1.0, 0.25)
    assert np.all(p >= -1e-12)
    assert np.all(p <= 1.0 + 1e-12)

def test_summary_labels_literature_anchor_as_estimate():
    summary = calculate_summary()
    assert summary["literature_anchor"]["status"] == "theoretical_estimate_not_measurement"
    assert summary["intensity_sensitivity"][1]["intensity_mW_cm2"] == 10.0

def test_decay_lifetime_is_positive_and_longer_than_pi_pulse():
    assert T1_S > pi_pulse_duration_s(1.0)

def test_qutip_matches_ideal_short_pulse_with_small_decay():
    pytest.importorskip("qutip")
    times = np.linspace(0.0, 1.0, 201)
    sim = simulate_qutip(10.0, 0.0, times, include_population_decay=True)
    assert sim["isomer_population"][0] == pytest.approx(0.0, abs=1e-12)
    assert sim["isomer_population"][100] > 0.99
    assert np.max(np.abs(
        sim["isomer_population"] - sim["ideal_no_decay_population"]
    )) < 0.002

def test_invalid_intensity_rejected():
    with pytest.raises(ValueError):
        rabi_cyclic_hz_from_intensity(-1.0)
