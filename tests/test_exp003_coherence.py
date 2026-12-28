import math
import numpy as np
import pytest

from th229_qccd.exp003_coherence import (
    calculate_summary, analytic_curves, simulate_qutip_scenario,
    t1_from_half_life, t2_from_t1_tphi
)

def test_half_life_conversion():
    assert math.isclose(t1_from_half_life(1400.0), 1400.0 / math.log(2), rel_tol=1e-12)

def test_ideal_t2_limit():
    t1 = t1_from_half_life(1400.0)
    assert math.isclose(t2_from_t1_tphi(t1, None), 2.0 * t1, rel_tol=1e-12)

def test_dephasing_reduces_t2():
    t1 = t1_from_half_life(1400.0)
    assert t2_from_t1_tphi(t1, 100.0) < t2_from_t1_tphi(t1, 1000.0)
    assert t2_from_t1_tphi(t1, 1000.0) < t2_from_t1_tphi(t1, None)

def test_plus_state_starts_with_half_isomer_population():
    times = np.array([0.0, 1.0, 10.0])
    _, population, _, _ = analytic_curves(times, 1400.0, 1000.0)
    assert math.isclose(population[0], 0.5, rel_tol=0, abs_tol=1e-14)

def test_analytic_population_and_coherence():
    times = np.array([0.0, 100.0, 1000.0])
    coh, pop, t1, t2 = analytic_curves(times, 1400.0, 1000.0)
    assert coh[0] == 1.0
    assert pop[0] == 0.5
    assert math.isclose(pop[2], 0.5 * math.exp(-1000.0 / t1), rel_tol=1e-12)
    assert math.isclose(coh[2], math.exp(-1000.0 / t2), rel_tol=1e-12)

def test_summary_marks_assumed_tphi():
    summary = calculate_summary()
    finite = [x for x in summary["pure_dephasing_scenarios"] if x["Tphi_s"] is not None]
    assert all(x["Tphi_status"] == "illustrative_assumption_not_measured" for x in finite)
    assert summary["basis_convention"]["hyperfine_pair"].startswith("not yet selected")

def test_qutip_matches_analytic_curves():
    pytest.importorskip("qutip")
    times = np.linspace(0.0, 50.0, 101)
    sim = simulate_qutip_scenario(1000.0, times_s=times)
    assert np.max(np.abs(sim["coherence"] - sim["analytic_coherence"])) < 1e-6
    assert np.max(np.abs(sim["excited_population"] - sim["analytic_excited_population"])) < 1e-6

def test_invalid_lifetime_rejected():
    for bad in (0, -1, float("nan")):
        with pytest.raises(ValueError):
            t1_from_half_life(bad)
