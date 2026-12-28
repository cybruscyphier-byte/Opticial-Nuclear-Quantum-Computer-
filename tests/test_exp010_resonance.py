import math
import pytest

from th229_qccd.exp010_resonance import (
    FIRST_LEG_GHZ,
    SECOND_LEG_GHZ,
    calibrated_laser_settings,
    combined_line_uncertainty_if_independent_ghz,
    frequency_ghz_to_wavelength_nm,
    get_pathway,
    hyperfine_resolved_nuclear_frequency_ghz,
    hyperfine_shift_ghz,
    available_pathways,
    wavelength_nm_to_frequency_ghz,
)


def test_frequency_wavelength_round_trip():
    frequency = 1_112_496.0
    wavelength = frequency_ghz_to_wavelength_nm(frequency)
    assert wavelength_nm_to_frequency_ghz(wavelength) == pytest.approx(frequency)


@pytest.mark.parametrize("value", [0.0, -1.0, float("inf"), float("nan")])
def test_invalid_frequency_rejected(value):
    with pytest.raises(ValueError):
        frequency_ghz_to_wavelength_nm(value)


@pytest.mark.parametrize("value", [0.0, -1.0, float("inf"), float("nan")])
def test_invalid_wavelength_rejected(value):
    with pytest.raises(ValueError):
        wavelength_nm_to_frequency_ghz(value)


def test_first_and_second_leg_tables_have_expected_entries():
    assert FIRST_LEG_GHZ[(3, 3)] == pytest.approx(1_112_496.0)
    assert SECOND_LEG_GHZ[(3, 2)] == pytest.approx(907_897.1)


def test_ground_7s_hyperfine_shifts_for_F2_and_F3():
    # A_g = 6111 MHz, I=5/2, J=1/2.
    assert hyperfine_shift_ghz(2, 2.5, 0.5, 6111.0) == pytest.approx(-10.69425)
    assert hyperfine_shift_ghz(3, 2.5, 0.5, 6111.0) == pytest.approx(7.63875)


def test_isomer_7s_hyperfine_shifts_for_F1_and_F2():
    # A_m = -10349 MHz, I=3/2, J=1/2.
    assert hyperfine_shift_ghz(1, 1.5, 0.5, -10349.0) == pytest.approx(12.93625)
    assert hyperfine_shift_ghz(2, 1.5, 0.5, -10349.0) == pytest.approx(-7.76175)


def test_invalid_F_rejected():
    with pytest.raises(ValueError):
        hyperfine_shift_ghz(4, 2.5, 0.5, 1000.0)


def test_only_J_half_is_supported():
    with pytest.raises(ValueError):
        hyperfine_shift_ghz(2, 2.5, 1.5, 1000.0)


def test_hyperfine_resolved_nuclear_frequency_contains_correct_shift_difference():
    target = hyperfine_resolved_nuclear_frequency_ghz(3, 2)
    expected = 2_020_408.351 - 7.76175 - 7.63875
    assert target == pytest.approx(expected)


def test_all_frequency_pairs_share_the_same_intermediate_F():
    paths = available_pathways()
    assert len(paths) == 6
    for path in paths:
        assert (path.initial_F, path.intermediate_F) in FIRST_LEG_GHZ
        assert (path.intermediate_F, path.final_F) in SECOND_LEG_GHZ


def test_recommended_route_matches_2026_paper_recommendation():
    route = get_pathway(3, 3, 2)
    assert route.laser_1_frequency_ghz == pytest.approx(1_112_496.0)
    assert route.laser_2_frequency_ghz == pytest.approx(907_897.1)
    assert route.two_photon_sum_ghz == pytest.approx(2_020_393.1)


def test_source_pair_sum_agrees_with_hyperfine_target_within_one_GHz():
    route = get_pathway(3, 3, 2)
    assert abs(route.residual_ghz) < 1.0


def test_nonexistent_pathway_rejected():
    with pytest.raises(ValueError):
        get_pathway(3, 3, 1)


def test_calibration_offsets_preserve_requested_detuning_from_hyperfine_target():
    route = get_pathway(3, 3, 2)
    settings = calibrated_laser_settings(
        route, one_photon_detuning_ghz=10.0, two_photon_detuning_ghz=0.125
    )
    assert settings["laser_1_frequency_ghz"] == pytest.approx(1_112_506.0)
    expected_laser_2 = route.hyperfine_target_ghz + 0.125 - 1_112_506.0
    assert settings["laser_2_frequency_ghz"] == pytest.approx(expected_laser_2)
    assert settings["two_photon_sum_ghz"] - route.hyperfine_target_ghz == pytest.approx(0.125)
    assert settings["laser_2_offset_from_tabulated_ghz"] == pytest.approx(-10.0245, abs=1e-9)


def test_zero_detuning_calibration_hits_hyperfine_resonance_exactly():
    route = get_pathway(3, 3, 2)
    settings = calibrated_laser_settings(route, 0.0, 0.0)
    assert settings["laser_1_frequency_ghz"] == pytest.approx(route.laser_1_frequency_ghz)
    assert settings["two_photon_sum_ghz"] == pytest.approx(route.hyperfine_target_ghz)
    assert settings["laser_2_frequency_ghz"] == pytest.approx(907_896.9505)
    assert route.laser_2_frequency_ghz - settings["laser_2_frequency_ghz"] == pytest.approx(0.1495, abs=1e-9)


def test_combined_uncertainty_is_independent_quadrature():
    assert combined_line_uncertainty_if_independent_ghz() == pytest.approx(math.sqrt(2) * 12.0)


def test_calibration_rejects_nonfinite_offsets():
    route = get_pathway(3, 3, 2)
    with pytest.raises(ValueError):
        calibrated_laser_settings(route, float("nan"), 0.0)
    with pytest.raises(ValueError):
        calibrated_laser_settings(route, 0.0, float("inf"))
