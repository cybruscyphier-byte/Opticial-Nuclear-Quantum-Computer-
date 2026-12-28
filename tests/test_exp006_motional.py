import math
import numpy as np
import pytest

from th229_qccd.exp006_motional import (
    ion_mass_kg, single_photon_wavelength_m, zero_point_length_m,
    lamb_dicke_parameter, ld_rms_parameter, motional_energy_j,
    sideband_coupling_ratios_ld, thermal_bath_expected_nbar,
    calculate_summary, simulate_heating_qutip,
)

def test_ion_mass_is_positive_and_thorium_scale():
    mass = ion_mass_kg()
    assert 3.7e-25 < mass < 3.9e-25

def test_nuclear_wavelength_matches_exp001_reference():
    assert single_photon_wavelength_m() * 1e9 == pytest.approx(148.38218, abs=1e-4)

def test_zero_point_length_decreases_with_trap_frequency():
    x_low = zero_point_length_m(100_000.0)
    x_high = zero_point_length_m(1_000_000.0)
    assert x_high < x_low
    assert x_low / x_high == pytest.approx(math.sqrt(10.0), rel=1e-12)

def test_lamb_dicke_eta_scales_as_inverse_sqrt_frequency():
    eta_low = lamb_dicke_parameter(100_000.0, mode_angle_deg=0.0)
    eta_high = lamb_dicke_parameter(1_000_000.0, mode_angle_deg=0.0)
    assert eta_low / eta_high == pytest.approx(math.sqrt(10.0), rel=1e-12)

def test_perpendicular_wavevector_has_zero_projection():
    assert lamb_dicke_parameter(1_000_000.0, mode_angle_deg=90.0) == pytest.approx(0.0, abs=1e-15)

def test_ld_parameter_increases_with_phonon_occupation():
    eta = 0.05
    assert ld_rms_parameter(eta, 10.0) > ld_rms_parameter(eta, 0.0)

def test_motional_ground_state_energy_is_half_quantum():
    from th229_qccd.exp006_motional import HBAR_J_S
    f = 1_000_000.0
    energy = motional_energy_j(f, 0.0)
    assert energy == pytest.approx(0.5 * HBAR_J_S * 2 * math.pi * f, rel=1e-12)

def test_sideband_ratios_follow_ld_scaling():
    eta = 0.1
    ratios0 = sideband_coupling_ratios_ld(eta, 0)
    ratios4 = sideband_coupling_ratios_ld(eta, 4)
    assert ratios0["red_sideband_ratio"] == 0.0
    assert ratios0["blue_sideband_ratio"] == pytest.approx(eta)
    assert ratios4["red_sideband_ratio"] == pytest.approx(eta * 2.0)
    assert ratios4["blue_sideband_ratio"] == pytest.approx(eta * math.sqrt(5.0))

def test_thermal_bath_heating_starts_at_initial_nbar_and_increases():
    t = np.array([0.0, 0.5, 1.0])
    n = thermal_bath_expected_nbar(t, 0.0, 2.0, 1000.0)
    assert n[0] == pytest.approx(0.0)
    assert n[1] > n[0]
    assert n[2] > n[1]

def test_zero_heating_rate_keeps_nbar_constant():
    t = np.array([0.0, 0.5, 1.0])
    n = thermal_bath_expected_nbar(t, 2.5, 0.0, 1000.0)
    assert np.allclose(n, 2.5)

def test_summary_labels_assumptions():
    result = calculate_summary()
    assert "not measured" in result["sweep_assumptions"]["status"]
    assert "single-photon-equivalent" in result["nuclear_transition_reference"]["important_scope"]

def test_qutip_heating_matches_analytic_thermal_bath():
    pytest.importorskip("qutip")
    sim = simulate_heating_qutip(
        trap_frequency_hz=1_000_000.0,
        nbar_initial=0.0,
        initial_heating_rate_s=1.0,
        duration_s=0.5,
        n_time_points=51,
        cutoff=60,
    )
    assert sim["numeric_nbar"][0] == pytest.approx(0.0, abs=1e-10)
    assert np.max(np.abs(sim["numeric_nbar"] - sim["analytic_nbar"])) < 0.03
