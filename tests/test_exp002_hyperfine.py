import math
from th229_qccd.exp002_hyperfine import (
    calculate, hyperfine_shift_mhz, inferred_isomer_5f_constants
)

def test_ground_manifold_has_six_levels():
    result = calculate()
    assert [row["F"] for row in result["ground_levels"]] == [0, 1, 2, 3, 4, 5]

def test_isomer_manifold_has_four_levels():
    result = calculate()
    assert [row["F"] for row in result["isomer_levels"]] == [1, 2, 3, 4]

def test_ground_state_matches_published_hyperfine_shifts():
    # Published/independently tabulated shifts for 5F5/2:
    # F=0 ~871.7, F=1 ~408.8, F=2 ~-312.6, F=3 ~-883.9,
    # F=4 ~-692.1, F=5 ~1080.1 MHz.
    result = calculate()
    observed = [row["shift_MHz"] for row in result["ground_levels"]]
    expected = [871.71, 408.838, -312.579, -883.887, -692.105, 1080.075]
    for actual, target in zip(observed, expected):
        assert math.isclose(actual, target, rel_tol=0, abs_tol=0.002)

def test_isomer_constants_are_marked_as_derived():
    result = calculate()
    assert result["isomer_constants_5f"]["status"].startswith("derived")
    assert -143 < result["isomer_constants_5f"]["A_m_5f_MHz"] < -139
    assert 1270 < result["isomer_constants_5f"]["B_m_5f_MHz"] < 1310

def test_center_of_gravity_is_zero():
    result = calculate()
    for rows in (result["ground_levels"], result["isomer_levels"]):
        weighted = sum(r["degeneracy_2F_plus_1"] * r["shift_MHz"] for r in rows)
        norm = sum(r["degeneracy_2F_plus_1"] for r in rows)
        assert abs(weighted / norm) < 1e-8

def test_invalid_F_is_rejected():
    try:
        hyperfine_shift_mhz(2.5, 2.5, 6, 82.0, 2270.3)
    except ValueError:
        pass
    else:
        raise AssertionError("Invalid F must raise ValueError")
