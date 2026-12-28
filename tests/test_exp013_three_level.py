import math
import numpy as np
import pytest

from th229_qccd.exp013_three_level import (
    ELECTRONIC_7S_LIFETIME_S,
    INTERMEDIATE_LIFETIME_NOMINAL_S,
    INTERMEDIATE_DECAY_RATE_LOW_S,
    INTERMEDIATE_DECAY_RATE_NOMINAL_S,
    ONE_PHOTON_DETUNING_HZ,
    PI_PULSE_DURATION_S,
    adiabatic_intermediate_population_estimate,
    build_rotating_frame_hamiltonian,
    effective_rabi_angular_frequency,
    make_drive_parameters,
    simulate_three_level_no_jump,
    single_photon_rabi_for_effective_drive,
    spontaneous_event_probability_from_average_population,
)


def test_effective_rabi_matches_pi_pulse_duration():
    omega = effective_rabi_angular_frequency(PI_PULSE_DURATION_S)
    assert omega == pytest.approx(math.pi / PI_PULSE_DURATION_S)


def test_single_photon_rabi_reconstructs_effective_two_photon_drive():
    drive = make_drive_parameters()
    delta = 2 * math.pi * ONE_PHOTON_DETUNING_HZ
    reconstructed = drive.omega_269_rad_s * drive.omega_330_rad_s / (2 * delta)
    assert reconstructed == pytest.approx(drive.effective_rabi_rad_s)


def test_equal_rabi_matching_is_used_for_both_legs():
    drive = make_drive_parameters()
    assert drive.omega_269_rad_s == pytest.approx(drive.omega_330_rad_s)


@pytest.mark.parametrize("duration", [0, -1, float("inf"), float("nan")])
def test_invalid_pi_pulse_duration_rejected(duration):
    with pytest.raises(ValueError):
        effective_rabi_angular_frequency(duration)


@pytest.mark.parametrize("detuning", [0.0, float("inf"), float("nan")])
def test_invalid_one_photon_detuning_rejected(detuning):
    with pytest.raises(ValueError):
        make_drive_parameters(one_photon_detuning_hz=detuning)


def test_nonfinite_two_photon_detuning_rejected():
    with pytest.raises(ValueError):
        make_drive_parameters(two_photon_detuning_hz=float("nan"))


def test_adiabatic_intermediate_population_is_very_small():
    drive = make_drive_parameters()
    p_e = adiabatic_intermediate_population_estimate(
        drive.omega_269_rad_s, ONE_PHOTON_DETUNING_HZ
    )
    assert p_e == pytest.approx(6.25e-9)
    assert p_e < 1e-7


def test_intermediate_population_estimate_increases_with_drive():
    drive = make_drive_parameters()
    first = adiabatic_intermediate_population_estimate(
        drive.omega_269_rad_s, ONE_PHOTON_DETUNING_HZ
    )
    second = adiabatic_intermediate_population_estimate(
        2 * drive.omega_269_rad_s, ONE_PHOTON_DETUNING_HZ
    )
    assert second == pytest.approx(4 * first)


def test_intermediate_population_estimate_decreases_with_detuning():
    drive = make_drive_parameters()
    first = adiabatic_intermediate_population_estimate(
        drive.omega_269_rad_s, 10e9
    )
    second = adiabatic_intermediate_population_estimate(
        drive.omega_269_rad_s, 20e9
    )
    assert second == pytest.approx(first / 4)


def test_spontaneous_event_probability_formula_is_bounded():
    p = spontaneous_event_probability_from_average_population(
        6.25e-9, 1e9, 4e-3
    )
    assert 0.0 < p < 1.0


def test_zero_population_or_zero_rate_gives_zero_spontaneous_probability():
    assert spontaneous_event_probability_from_average_population(0.0, 1e9, 0.004) == 0.0
    assert spontaneous_event_probability_from_average_population(1e-8, 0.0, 0.004) == 0.0


def test_invalid_spontaneous_probability_inputs_rejected():
    with pytest.raises(ValueError):
        spontaneous_event_probability_from_average_population(-1e-4, 1e9, 0.004)
    with pytest.raises(ValueError):
        spontaneous_event_probability_from_average_population(1e-4, -1.0, 0.004)
    with pytest.raises(ValueError):
        spontaneous_event_probability_from_average_population(1e-4, 1e9, -0.004)


def test_rotating_frame_hamiltonian_is_three_by_three_and_hermitian():
    drive = make_drive_parameters()
    hamiltonian = build_rotating_frame_hamiltonian(
        drive.omega_269_rad_s,
        drive.omega_330_rad_s,
        ONE_PHOTON_DETUNING_HZ,
        0.0,
    )
    assert hamiltonian.shape == (3, 3)
    assert np.allclose(hamiltonian, hamiltonian.conj().T)
    assert hamiltonian[0, 1] == pytest.approx(drive.omega_269_rad_s / 2)
    assert hamiltonian[1, 2] == pytest.approx(drive.omega_330_rad_s / 2)


def test_hamiltonian_contains_both_detunings_in_radians_per_second():
    hamiltonian = build_rotating_frame_hamiltonian(1e6, 2e6, 10e9, 50.0)
    assert hamiltonian[1, 1].real == pytest.approx(-2 * math.pi * 10e9)
    assert hamiltonian[2, 2].real == pytest.approx(-2 * math.pi * 50.0)


def test_zero_decay_full_three_level_model_completes_pi_transfer():
    result = simulate_three_level_no_jump(
        intermediate_decay_rate_s=0.0,
        electronic_7s_decay_rate_s=0.0,
        points=51,
    )
    assert result["final_isomer_no_jump"] > 0.99999
    assert result["final_spontaneous_event_probability"] == pytest.approx(0.0)
    assert result["final_electronic_leakage_probability"] == pytest.approx(0.0)


def test_population_and_event_probabilities_conserve_total_probability():
    result = simulate_three_level_no_jump(points=101)
    total = (
        result["ground_no_jump"]
        + result["intermediate_no_jump"]
        + result["isomer_no_jump"]
        + result["spontaneous_event_probability"]
        + result["electronic_leakage_probability"]
    )
    assert np.allclose(total, 1.0, atol=2e-8)


def test_intermediate_spontaneous_events_increase_with_decay_rate():
    low = simulate_three_level_no_jump(
        intermediate_decay_rate_s=INTERMEDIATE_DECAY_RATE_LOW_S,
        points=101,
    )
    nominal = simulate_three_level_no_jump(
        intermediate_decay_rate_s=INTERMEDIATE_DECAY_RATE_NOMINAL_S,
        points=101,
    )
    assert (
        nominal["final_spontaneous_event_probability"]
        > low["final_spontaneous_event_probability"]
    )


def test_nominal_intermediate_scattering_is_percent_scale():
    result = simulate_three_level_no_jump(points=101)
    probability = result["final_spontaneous_event_probability"]
    assert 0.015 < probability < 0.035


def test_electronic_7s_leakage_is_small_on_four_ms_pulse():
    result = simulate_three_level_no_jump(points=101)
    leakage = result["final_electronic_leakage_probability"]
    assert 0.0 < leakage < 0.02
    assert result["final_isomer_no_jump"] > 0.95


def test_average_intermediate_population_matches_adiabatic_scale():
    drive = make_drive_parameters()
    expected = adiabatic_intermediate_population_estimate(
        drive.omega_269_rad_s, ONE_PHOTON_DETUNING_HZ
    )
    result = simulate_three_level_no_jump(points=101)
    assert result["average_intermediate_population"] == pytest.approx(
        expected, rel=0.05
    )


def test_two_photon_detuning_reduces_final_isomer_population():
    resonant = simulate_three_level_no_jump(two_photon_detuning_hz=0.0, points=101)
    detuned = simulate_three_level_no_jump(two_photon_detuning_hz=50.0, points=101)
    assert resonant["final_isomer_no_jump"] > detuned["final_isomer_no_jump"]


def test_more_time_points_preserves_same_final_solution():
    coarse = simulate_three_level_no_jump(points=51)
    fine = simulate_three_level_no_jump(points=201)
    assert fine["final_isomer_no_jump"] == pytest.approx(
        coarse["final_isomer_no_jump"], abs=1e-10
    )


@pytest.mark.parametrize("rate", [-1.0, float("inf"), float("nan")])
def test_invalid_intermediate_decay_rate_rejected(rate):
    with pytest.raises(ValueError):
        simulate_three_level_no_jump(intermediate_decay_rate_s=rate)


@pytest.mark.parametrize("rate", [-1.0, float("inf"), float("nan")])
def test_invalid_electronic_decay_rate_rejected(rate):
    with pytest.raises(ValueError):
        simulate_three_level_no_jump(electronic_7s_decay_rate_s=rate)


@pytest.mark.parametrize("points", [0, 1, 1.5, True])
def test_invalid_point_count_rejected(points):
    with pytest.raises(ValueError):
        simulate_three_level_no_jump(points=points)


def test_simulation_returns_expected_final_probability_fields():
    result = simulate_three_level_no_jump(points=11)
    for key in (
        "final_ground_no_jump",
        "final_intermediate_no_jump",
        "final_isomer_no_jump",
        "final_spontaneous_event_probability",
        "final_electronic_leakage_probability",
        "final_no_jump_survival",
    ):
        assert key in result
        assert 0.0 <= result[key] <= 1.0


def test_published_benchmarks_are_encoded_as_benchmarks():
    assert INTERMEDIATE_LIFETIME_NOMINAL_S == pytest.approx(1e-9)
    assert ELECTRONIC_7S_LIFETIME_S == pytest.approx(0.60)
