import math

import pytest

from th229_qccd.exp008_two_colour import (
    doppler_shift_hz,
    effective_wavevector_magnitude,
    lamb_dicke_parameter,
    photon_energy_ev,
    projected_wavevector,
    thermal_lamb_dicke,
    wave_number,
    zero_point_position,
)


def test_photon_energy_and_wave_number_are_positive():
    assert photon_energy_ev(269.66e-9) > 0
    assert wave_number(269.66e-9) > 0


@pytest.mark.parametrize("wavelength", [0, -1, -1e-9])
def test_invalid_wavelength_rejected(wavelength):
    with pytest.raises(ValueError):
        photon_energy_ev(wavelength)


def test_two_absorbed_photons_co_propagating():
    k1, k2 = 10.0, 20.0
    assert effective_wavevector_magnitude(k1, k2, 0) == pytest.approx(30.0)


def test_absorb_emit_counter_propagating():
    k1, k2 = 10.0, 20.0
    assert effective_wavevector_magnitude(k1, k2, 180, "absorb_emit") == pytest.approx(30.0)


def test_two_absorbed_photons_counter_propagating():
    k1, k2 = 10.0, 20.0
    assert effective_wavevector_magnitude(k1, k2, 180) == pytest.approx(10.0)


def test_perpendicular_beam_geometry():
    result = effective_wavevector_magnitude(3.0, 4.0, 90)
    assert result == pytest.approx(5.0)


def test_projection_perpendicular_to_mode_is_zero():
    assert projected_wavevector(100.0, 90.0) == pytest.approx(0.0, abs=1e-12)


def test_lamb_dicke_parameter():
    assert lamb_dicke_parameter(10.0, 0.2) == pytest.approx(2.0)


def test_thermal_lamb_dicke_ground_state():
    assert thermal_lamb_dicke(0.2, 0.0) == pytest.approx(0.2)


def test_thermal_lamb_dicke_increases_with_occupation():
    assert thermal_lamb_dicke(0.2, 5.0) > thermal_lamb_dicke(0.2, 0.0)


def test_zero_point_position_positive():
    assert zero_point_position(3.8e-25, 1e6) > 0


def test_doppler_shift_formula():
    assert doppler_shift_hz(2.0 * math.pi * 100.0, 0.01) == pytest.approx(1.0)
