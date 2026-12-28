import math
import numpy as np
import pytest

from th229_qccd.exp009_electron_bridge import (
    ELECTRONIC_COHERENCE_LIMIT_S,
    INTERMEDIATE_STATE_LIFETIME_S,
    LASER_1_WAVELENGTH_NM,
    LASER_2_WAVELENGTH_NM,
    NUCLEAR_TRANSITION_REFERENCE_EV,
    PI_PULSE_DURATION_S,
    SPONTANEOUS_EMISSION_PROBABILITY_PER_PI_PULSE,
    average_virtual_population_from_scattering_benchmark,
    effective_rabi_angular_frequency,
    energy_mismatch_ev,
    energy_mismatch_hz,
    ideal_excitation_probability,
    photon_energy_ev,
    scattering_probability,
    simulate_effective_dynamics,
    two_photon_energy_ev,
)


def test_single_photon_energies_are_positive():
    assert photon_energy_ev(LASER_1_WAVELENGTH_NM) > 0
    assert photon_energy_ev(LASER_2_WAVELENGTH_NM) > 0


@pytest.mark.parametrize("wavelength", [0, -1, float("inf"), float("nan")])
def test_invalid_wavelength_rejected(wavelength):
    with pytest.raises(ValueError):
        photon_energy_ev(wavelength)


def test_two_photon_energy_is_sum_of_both_photons():
    expected = photon_energy_ev(LASER_1_WAVELENGTH_NM) + photon_energy_ev(LASER_2_WAVELENGTH_NM)
    assert two_photon_energy_ev(LASER_1_WAVELENGTH_NM, LASER_2_WAVELENGTH_NM) == pytest.approx(expected)


def test_energy_mismatch_is_sum_minus_reference():
    expected = two_photon_energy_ev(LASER_1_WAVELENGTH_NM, LASER_2_WAVELENGTH_NM) - NUCLEAR_TRANSITION_REFERENCE_EV
    assert energy_mismatch_ev(LASER_1_WAVELENGTH_NM, LASER_2_WAVELENGTH_NM) == pytest.approx(expected)


def test_energy_mismatch_hz_conversion():
    assert energy_mismatch_hz(0.0) == 0.0
    assert energy_mismatch_hz(1.0) > 0
    assert energy_mismatch_hz(-1.0) < 0


@pytest.mark.parametrize("duration", [0, -1, float("inf"), float("nan")])
def test_invalid_pi_pulse_duration_rejected(duration):
    with pytest.raises(ValueError):
        effective_rabi_angular_frequency(duration)


def test_pi_pulse_calibration_gives_unit_resonant_excitation():
    omega = effective_rabi_angular_frequency(PI_PULSE_DURATION_S)
    assert omega == pytest.approx(math.pi / PI_PULSE_DURATION_S)
    assert ideal_excitation_probability(omega, 0.0, PI_PULSE_DURATION_S) == pytest.approx(1.0)


def test_detuning_reduces_benchmark_pi_pulse_probability():
    omega = effective_rabi_angular_frequency(PI_PULSE_DURATION_S)
    p0 = ideal_excitation_probability(omega, 0.0, PI_PULSE_DURATION_S)
    p1 = ideal_excitation_probability(omega, 50.0, PI_PULSE_DURATION_S)
    assert p1 < p0


def test_ideal_excitation_probability_is_bounded():
    omega = effective_rabi_angular_frequency(PI_PULSE_DURATION_S)
    for detuning in (0.0, 1.0, 50.0, 500.0, 1e6):
        p = ideal_excitation_probability(omega, detuning, PI_PULSE_DURATION_S)
        assert 0.0 <= p <= 1.0


def test_inverse_virtual_population_reproduces_scattering_benchmark():
    p_virtual = average_virtual_population_from_scattering_benchmark(
        SPONTANEOUS_EMISSION_PROBABILITY_PER_PI_PULSE,
        INTERMEDIATE_STATE_LIFETIME_S, PI_PULSE_DURATION_S,
    )
    recovered = scattering_probability(
        p_virtual, INTERMEDIATE_STATE_LIFETIME_S, PI_PULSE_DURATION_S
    )
    assert recovered == pytest.approx(SPONTANEOUS_EMISSION_PROBABILITY_PER_PI_PULSE)


def test_inferred_virtual_population_is_small():
    p_virtual = average_virtual_population_from_scattering_benchmark(
        SPONTANEOUS_EMISSION_PROBABILITY_PER_PI_PULSE,
        INTERMEDIATE_STATE_LIFETIME_S, PI_PULSE_DURATION_S,
    )
    assert 0.0 < p_virtual < 1e-6


def test_zero_virtual_population_gives_zero_scattering():
    assert scattering_probability(0.0, INTERMEDIATE_STATE_LIFETIME_S, PI_PULSE_DURATION_S) == 0.0


def test_invalid_scattering_inputs_rejected():
    with pytest.raises(ValueError):
        scattering_probability(-0.1, INTERMEDIATE_STATE_LIFETIME_S, PI_PULSE_DURATION_S)
    with pytest.raises(ValueError):
        average_virtual_population_from_scattering_benchmark(1.0, INTERMEDIATE_STATE_LIFETIME_S, PI_PULSE_DURATION_S)


def test_qutip_trajectory_has_valid_populations():
    result = simulate_effective_dynamics(points=101)
    assert result["ground_population"][0] == pytest.approx(1.0)
    assert result["isomer_population"][0] == pytest.approx(0.0, abs=1e-12)
    total = result["ground_population"] + result["isomer_population"] + result["loss_population"]
    assert np.allclose(total, 1.0, atol=1e-7)
    assert np.all(result["ground_population"] >= -1e-10)
    assert np.all(result["isomer_population"] >= -1e-10)
    assert np.all(result["loss_population"] >= -1e-10)


def test_electronic_lifetime_causes_small_loss_for_short_pulse():
    result = simulate_effective_dynamics(
        electronic_coherence_limit_s=ELECTRONIC_COHERENCE_LIMIT_S, points=101
    )
    assert 0.0 < result["loss_population"][-1] < 0.02
    assert result["isomer_population"][-1] > 0.98


def test_resonant_open_system_result_exceeds_detuned_result():
    resonant = simulate_effective_dynamics(two_photon_detuning_hz=0.0, points=101)
    detuned = simulate_effective_dynamics(two_photon_detuning_hz=50.0, points=101)
    assert resonant["isomer_population"][-1] > detuned["isomer_population"][-1]
