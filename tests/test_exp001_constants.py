import math
from th229_qccd.exp001_constants import calculate

def test_frequency_and_wavelength_are_physical():
    result = calculate()
    assert 2.0e15 < result["frequency_Hz"] < 2.2e15
    assert 140.0 < result["wavelength_nm"] < 155.0

def test_half_life_conversion():
    result = calculate()
    assert math.isclose(
        result["population_decay_rate_s_inv_central"],
        math.log(2) / 1400.0,
        rel_tol=1e-12
    )
    assert math.isclose(
        result["mean_population_lifetime_s_central"],
        1400.0 / math.log(2),
        rel_tol=1e-12
    )

def test_does_not_label_half_life_as_qubit_coherence():
    result = calculate()
    assert "not automatically qubit T1 or T2" in result["interpretation_warning"]
