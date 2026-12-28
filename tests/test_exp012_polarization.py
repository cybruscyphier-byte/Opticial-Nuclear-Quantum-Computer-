import math
import pytest

from th229_qccd.exp012_polarization import (
    allowed_polarizations,
    angular_3j_coefficient,
    angular_line_strength_factor,
    polarization_label,
    rank1_transition_is_allowed,
    recommended_pathway_branch,
    wigner_3j_integer,
)


def test_wigner_3j_known_first_leg_value():
    assert wigner_3j_integer(3, 1, 3, -3, 1, 2) == pytest.approx(-1 / math.sqrt(28))


def test_wigner_3j_known_second_leg_value():
    assert wigner_3j_integer(2, 1, 3, -2, -1, 3) == pytest.approx(1 / math.sqrt(7))


def test_wigner_3j_returns_zero_when_m_sum_is_nonzero():
    assert wigner_3j_integer(3, 1, 3, -3, 1, 1) == 0.0


def test_wigner_3j_returns_zero_outside_m_range():
    assert wigner_3j_integer(3, 1, 2, -3, 1, 3) == 0.0


def test_wigner_3j_returns_zero_for_triangle_rule_violation():
    assert wigner_3j_integer(3, 1, 1, 0, 0, 0) == 0.0


@pytest.mark.parametrize("value", [1.5, float("nan"), float("inf"), True])
def test_wigner_3j_rejects_non_integer_arguments(value):
    with pytest.raises(ValueError):
        wigner_3j_integer(value, 1, 1, 0, 0, 0)


def test_wigner_3j_rejects_negative_angular_momentum():
    with pytest.raises(ValueError):
        wigner_3j_integer(-1, 1, 1, 0, 0, 0)


@pytest.mark.parametrize(
    "q,label",
    [(-1, "sigma-"), (0, "pi"), (1, "sigma+")],
)
def test_polarization_labels(q, label):
    assert polarization_label(q) == label


@pytest.mark.parametrize("q", [-2, 2, 1.5])
def test_invalid_polarization_index_rejected(q):
    with pytest.raises(ValueError):
        polarization_label(q)


def test_first_leg_delta_F_zero_is_allowed_for_selected_state():
    assert rank1_transition_is_allowed(3, 2, 3, 3, 1)


def test_second_leg_delta_F_minus_one_is_allowed_for_selected_state():
    assert rank1_transition_is_allowed(3, 3, 2, 2, -1)


def test_delta_F_two_is_forbidden_for_rank_one_operator():
    assert not rank1_transition_is_allowed(3, 2, 1, 1, -1)


def test_F_zero_to_F_zero_is_forbidden():
    assert not rank1_transition_is_allowed(0, 0, 0, 0, 0)


def test_wrong_q_for_magnetic_sublevel_change_is_forbidden():
    assert not rank1_transition_is_allowed(3, 2, 3, 3, 0)


def test_invalid_q_in_rank_one_transition_is_rejected():
    with pytest.raises(ValueError):
        rank1_transition_is_allowed(3, 2, 3, 3, 2)


def test_first_leg_positive_branch_selected_line_strength_is_one_over_28():
    assert angular_line_strength_factor(3, 2, 3, 3, 1) == pytest.approx(1 / 28)


def test_first_leg_negative_branch_has_equal_strength():
    positive = angular_line_strength_factor(3, 2, 3, 3, 1)
    negative = angular_line_strength_factor(3, -2, 3, -3, -1)
    assert negative == pytest.approx(positive)


def test_second_eb_leg_selected_line_strength_is_one_over_seven():
    assert angular_line_strength_factor(3, 3, 2, 2, -1) == pytest.approx(1 / 7)


def test_second_eb_leg_negative_branch_has_equal_strength():
    positive = angular_line_strength_factor(3, 3, 2, 2, -1)
    negative = angular_line_strength_factor(3, -3, 2, -2, 1)
    assert negative == pytest.approx(positive)


def test_first_leg_lists_three_possible_polarizations_from_M_plus_two():
    options = allowed_polarizations(3, 2, 3)
    assert [option.q for option in options] == [-1, 0, 1]
    assert [option.final_M for option in options] == [1, 2, 3]


def test_first_leg_polarization_strengths_are_correct():
    options = {option.q: option.line_strength_factor for option in allowed_polarizations(3, 2, 3)}
    assert options[-1] == pytest.approx(5 / 84)
    assert options[0] == pytest.approx(1 / 21)
    assert options[1] == pytest.approx(1 / 28)


def test_stretched_second_leg_has_only_sigma_minus_option_for_positive_branch():
    options = allowed_polarizations(3, 3, 2)
    assert len(options) == 1
    assert options[0].q == -1
    assert options[0].polarization == "sigma-"
    assert options[0].final_M == 2


def test_stretched_second_leg_has_only_sigma_plus_option_for_negative_branch():
    options = allowed_polarizations(3, -3, 2)
    assert len(options) == 1
    assert options[0].q == 1
    assert options[0].polarization == "sigma+"
    assert options[0].final_M == -2


def test_positive_branch_uses_opposite_circular_components_and_net_q_zero():
    branch = recommended_pathway_branch(+1)
    assert branch.laser_269_q == 1
    assert branch.laser_330_q == -1
    assert branch.net_photon_q == 0


def test_negative_branch_uses_reversed_opposite_circular_components():
    branch = recommended_pathway_branch(-1)
    assert branch.laser_269_q == -1
    assert branch.laser_330_q == 1
    assert branch.net_photon_q == 0


def test_branch_strengths_match_expected_angular_factors():
    for sign in (-1, 1):
        branch = recommended_pathway_branch(sign)
        assert branch.laser_269_strength_factor == pytest.approx(1 / 28)
        assert branch.laser_330_strength_factor == pytest.approx(1 / 7)


@pytest.mark.parametrize("sign", [0, 2, -2])
def test_invalid_branch_sign_rejected(sign):
    with pytest.raises(ValueError):
        recommended_pathway_branch(sign)


def test_angular_coefficient_obeys_expected_first_leg_value():
    assert abs(angular_3j_coefficient(3, 2, 3, 3, 1)) == pytest.approx(1 / math.sqrt(28))
