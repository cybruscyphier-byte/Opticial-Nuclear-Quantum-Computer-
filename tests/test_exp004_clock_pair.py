import math
import pytest

from th229_qccd.exp004_clock_pair import (
    calculate, branch_frequency_shifts_hz, hyperfine_shift_mhz,
    I_G, I_M, J, F_G, F_M, A_G_MHZ, B_G_MHZ, A_M_MHZ, B_M_MHZ,
)

def test_candidate_F_values_are_stretched_levels():
    assert F_G == I_G + J
    assert F_M == I_M + J

def test_stretched_mf_values_are_valid():
    assert abs(5) == F_G
    assert abs(4) == F_M

def test_hyperfine_offset_matches_manifold_shifts():
    result = calculate()
    expected = (
        hyperfine_shift_mhz(I_M, J, F_M, A_M_MHZ, B_M_MHZ)
        - hyperfine_shift_mhz(I_G, J, F_G, A_G_MHZ, B_G_MHZ)
    )
    assert math.isclose(
        result["hyperfine_transition_offset"]["value_MHz"],
        expected, rel_tol=0, abs_tol=1e-12
    )

def test_opposite_branches_cancel_for_same_field():
    for field in (-0.1, -0.01, 0.0, 0.01, 0.1):
        result = branch_frequency_shifts_hz(field, field)
        assert abs(result["averaged_first_order_residual_Hz"]) < 1e-12

def test_opposite_branches_have_opposite_shifts():
    field = 0.05
    result = branch_frequency_shifts_hz(field, field)
    assert math.isclose(
        result["plus_branch_zeeman_shift_Hz"],
        -result["minus_branch_zeeman_shift_Hz"],
        rel_tol=0, abs_tol=1e-12
    )

def test_unequal_alternating_fields_leave_residual():
    result = branch_frequency_shifts_hz(0.010, 0.011)
    expected = 0.5 * 4_000.0 * (0.010 - 0.011)
    assert math.isclose(
        result["averaged_first_order_residual_Hz"],
        expected, rel_tol=0, abs_tol=1e-12
    )

def test_isomer_constants_are_marked_as_derived():
    result = calculate()
    assert result["isomer_state"]["constants_status"] == "derived_by_ratio_transfer_not_direct_5f_measurement"
    assert "averages two opposite" in result["limitations"][2]

def test_invalid_F_rejected():
    with pytest.raises(ValueError):
        hyperfine_shift_mhz(2.5, 2.5, 6, 82.0, 2270.3)
