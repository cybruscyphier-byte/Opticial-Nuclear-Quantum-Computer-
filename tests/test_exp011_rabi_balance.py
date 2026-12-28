import math
import pytest

from th229_qccd.exp011_rabi_balance import (
    EB_MATRIX_ELEMENT_AU,
    EB_MATRIX_ELEMENT_UNCERTAINTY_AU,
    MATCH_DATA,
    ORDINARY_E1_REDUCED_MATRIX_ELEMENT_AU,
    PUBLISHED_MAX_EXCITATION_EFFICIENCY,
    effective_matrix_element_ratio_from_matching,
    get_rabi_match,
    matching_ratio_relative_uncertainty,
    relative_rabi_frequency,
    relative_rabi_frequency_uncertainty,
    required_330_intensity,
)


def test_table_viii_contains_three_reported_hyperfine_choices():
    assert len(MATCH_DATA) == 3
    assert (2, 2) in MATCH_DATA
    assert (3, 3) in MATCH_DATA
    assert (3, 2) in MATCH_DATA


def test_recommended_F3_MF2_ratio_matches_paper():
    match = get_rabi_match(3, 2)
    assert match.intensity_ratio_330_to_269 == pytest.approx(5.76e10)
    assert match.uncertainty_330_to_269 == pytest.approx(1.66e10)


def test_F2_MF2_ratio_matches_paper():
    match = get_rabi_match(2, 2)
    assert match.intensity_ratio_330_to_269 == pytest.approx(2.88e11)
    assert match.uncertainty_330_to_269 == pytest.approx(0.83e11)


def test_F3_MF3_ratio_matches_paper():
    match = get_rabi_match(3, 3)
    assert match.intensity_ratio_330_to_269 == pytest.approx(1.73e11)
    assert match.uncertainty_330_to_269 == pytest.approx(0.50e11)


def test_positive_and_negative_MF_share_same_ratio():
    assert get_rabi_match(3, 2) == get_rabi_match(3, -2)
    assert get_rabi_match(3, 3) == get_rabi_match(3, -3)


def test_recommended_route_has_smallest_equal_rabi_intensity_ratio():
    recommended = get_rabi_match(3, 2).intensity_ratio_330_to_269
    assert recommended < get_rabi_match(3, 3).intensity_ratio_330_to_269
    assert recommended < get_rabi_match(2, 2).intensity_ratio_330_to_269


@pytest.mark.parametrize("F,MF", [(1, 1), (2, 1), (3, 1), (4, 2), (3, 4)])
def test_unlisted_hyperfine_state_is_rejected(F, MF):
    with pytest.raises(ValueError):
        get_rabi_match(F, MF)


def test_required_330_intensity_uses_same_units_and_source_ratio():
    result = required_330_intensity(2.0, 3, 2)
    assert result == pytest.approx(2.0 * 5.76e10)


def test_required_330_intensity_scales_linearly_with_input_intensity():
    first = required_330_intensity(1.0, 3, 2)
    second = required_330_intensity(4.0, 3, 2)
    assert second == pytest.approx(4.0 * first)


@pytest.mark.parametrize("intensity", [0, -1, float("inf"), float("nan")])
def test_invalid_269_intensity_rejected(intensity):
    with pytest.raises(ValueError):
        required_330_intensity(intensity, 3, 2)


def test_equal_rabi_condition_returns_unity():
    match_ratio = get_rabi_match(3, 2).intensity_ratio_330_to_269
    assert relative_rabi_frequency(match_ratio, 3, 2) == pytest.approx(1.0)


def test_one_quarter_matching_intensity_ratio_gives_half_rabi_ratio():
    match_ratio = get_rabi_match(3, 2).intensity_ratio_330_to_269
    assert relative_rabi_frequency(0.25 * match_ratio, 3, 2) == pytest.approx(0.5)


def test_four_times_matching_intensity_ratio_gives_double_rabi_ratio():
    match_ratio = get_rabi_match(3, 2).intensity_ratio_330_to_269
    assert relative_rabi_frequency(4.0 * match_ratio, 3, 2) == pytest.approx(2.0)


@pytest.mark.parametrize("ratio", [0, -1, float("inf"), float("nan")])
def test_invalid_actual_intensity_ratio_rejected(ratio):
    with pytest.raises(ValueError):
        relative_rabi_frequency(ratio, 3, 2)


def test_relative_uncertainty_propagation_is_half_ratio_fraction():
    actual_fraction = matching_ratio_relative_uncertainty(3, 2)
    match_ratio = get_rabi_match(3, 2).intensity_ratio_330_to_269
    sigma_q = relative_rabi_frequency_uncertainty(match_ratio, 3, 2)
    assert actual_fraction == pytest.approx(1.66e10 / 5.76e10)
    assert sigma_q == pytest.approx(0.5 * actual_fraction)


def test_rabi_ratio_uncertainty_scales_with_rabi_ratio():
    match_ratio = get_rabi_match(3, 2).intensity_ratio_330_to_269
    sigma_one = relative_rabi_frequency_uncertainty(match_ratio, 3, 2)
    sigma_four = relative_rabi_frequency_uncertainty(4.0 * match_ratio, 3, 2)
    assert sigma_four == pytest.approx(2.0 * sigma_one)


def test_effective_matrix_element_ratio_is_inverse_sqrt_intensity_ratio():
    match_ratio = get_rabi_match(3, 2).intensity_ratio_330_to_269
    result = effective_matrix_element_ratio_from_matching(3, 2)
    assert result == pytest.approx(1.0 / math.sqrt(match_ratio))


def test_published_matrix_element_reference_values_are_positive():
    assert EB_MATRIX_ELEMENT_AU == pytest.approx(2.39e-6)
    assert EB_MATRIX_ELEMENT_UNCERTAINTY_AU == pytest.approx(0.34e-6)
    assert ORDINARY_E1_REDUCED_MATRIX_ELEMENT_AU == pytest.approx(2.4375)


def test_published_efficiency_is_labelled_as_fraction():
    assert PUBLISHED_MAX_EXCITATION_EFFICIENCY == pytest.approx(0.279)
    assert 0.0 < PUBLISHED_MAX_EXCITATION_EFFICIENCY < 1.0
