import math
from dataclasses import replace

import numpy as np
import pytest
from scipy.integrate import quad

from th229_qccd import exp022_entanglement as m

G=m.Gate()
IDEAL=m.Noise(nbar=0.,electronic_loss_s=0.,scattering_loss_s=0.,nuclear_decay_s=0.)
RHO=np.outer(m.GG,m.GG.conj())


def test_collective_frequencies():
    modes=m.collective_modes()
    assert modes["com"]["frequency_hz"]==1e6
    assert modes["stretch"]["frequency_hz"]==pytest.approx(math.sqrt(3)*1e6)


def test_collective_vectors_orthonormal():
    modes=m.collective_modes()
    b=np.column_stack([modes[k]["participation"] for k in ("com","stretch")])
    assert np.allclose(b.T@b,np.eye(2))


def test_collective_lamb_dicke_scaling():
    modes=m.collective_modes()
    assert modes["com"]["eta1"]==pytest.approx(.198916/math.sqrt(2),rel=5e-6)
    assert modes["stretch"]["eta2"]==pytest.approx(-modes["com"]["eta1"]/3**.25)


def test_calibration_gate_phase():
    p=m.gate_parameters()
    assert p["delta_rad_s"]==pytest.approx(4*p["g1_rad_s"])
    assert p["delta_rad_s"]*p["gate_time_s"]==pytest.approx(2*math.pi)
    assert m.gate_metrics(G,IDEAL)["ideal_loop_phase_rad"]==pytest.approx(math.pi/4)


@pytest.mark.parametrize("delta",[0.,1e-8,1.,-5.,100.])
def test_phase_space_integral_against_quadrature(delta):
    t=.03
    a,ph,integ=m.phase_space(t,delta)
    def displacement(u):
        return -1j*u*np.exp(-1j*delta*u/2)*np.sinc(delta*u/(2*math.pi))
    expected=quad(lambda u:abs(displacement(u))**2,0,t,epsabs=1e-15)[0]
    assert a==pytest.approx(displacement(t),abs=1e-13)
    assert integ==pytest.approx(expected,rel=1e-8,abs=1e-15)
    assert ph*delta>=0


@pytest.mark.parametrize("nbar",[0.,.05,1.,5.,10.])
def test_closed_loop_thermal_independence(nbar):
    r=m.gate_metrics(G,replace(IDEAL,nbar=nbar))
    assert r["conditional_average_gate_fidelity"]==pytest.approx(1,abs=1e-12)
    assert r["conditional_bell_fidelity"]==pytest.approx(1,abs=1e-12)


def test_target_bell_phase_and_populations():
    rho=m.reduced_spin(RHO,G,IDEAL)
    assert np.allclose(rho,np.outer(m.BELL,m.BELL.conj()),atol=1e-12)
    r=m.bell_metrics(rho,1.)
    assert r["Pgg_conditional"]==pytest.approx(.5)
    assert r["Pmm_conditional"]==pytest.approx(.5)
    assert r["coherence_gg_mm_imag"]==pytest.approx(-.5)


def test_ideal_concurrence_and_negativity():
    r=m.gate_metrics(G,IDEAL)
    assert r["conditional_concurrence"]==pytest.approx(1,abs=1e-7)
    assert r["conditional_negativity"]==pytest.approx(.5)


def test_separable_state_entanglement_zero():
    assert m.concurrence(RHO)==pytest.approx(0)
    assert m.negativity(RHO)==pytest.approx(0)


def test_phase_correction_to_phi_plus():
    z=np.kron(np.diag([1.,-1j]),m.I)
    assert np.allclose(z@m.BELL,np.array([1,0,0,1])/math.sqrt(2))


@pytest.mark.parametrize("mode",["com","stretch"])
def test_closed_loop_compensated_modes(mode):
    r=m.gate_metrics(replace(G,selected_mode=mode),IDEAL)
    assert r["conditional_bell_fidelity"]==pytest.approx(1)
    assert r["max_residual_displacement"]<1e-12


def test_counter_propagation_slows_gate():
    a=m.gate_parameters(G)["gate_time_s"]
    b=m.gate_parameters(replace(G,beam_angle_deg=180))["gate_time_s"]
    assert b/a>9


def test_stretch_gate_slower():
    a=m.gate_parameters(G)["gate_time_s"]
    b=m.gate_parameters(replace(G,selected_mode="stretch"))["gate_time_s"]
    assert b/a==pytest.approx(3**.25)


@pytest.mark.parametrize("gate",[replace(G,amplitude2=.9),replace(G,detuning_error_hz=1.),
                                replace(G,phase2_rad=.3),replace(G,duration_scale=.95)])
def test_control_errors_reduce_gate_fidelity(gate):
    r=m.gate_metrics(gate,IDEAL)
    assert 0<r["conditional_average_gate_fidelity"]<1


def test_zero_amplitude_one_ion_no_entanglement():
    r=m.gate_metrics(replace(G,amplitude2=0.),IDEAL)
    assert r["conditional_concurrence"]==pytest.approx(0,abs=1e-7)
    assert r["conditional_bell_fidelity"]==pytest.approx(.5)


def test_detuning_error_breaks_closure():
    r=m.gate_metrics(replace(G,detuning_error_hz=1.),IDEAL)
    assert r["max_residual_displacement"]>0


def test_heating_reduces_coherence_despite_loop_closure():
    h=m.gate_metrics(G,replace(IDEAL,heating_quanta_s=10.))
    assert h["max_residual_displacement"]<1e-12
    assert h["conditional_bell_fidelity"]<1
    assert h["mean_phonons_gg"]==pytest.approx(10*h["gate_time_s"])


def test_temperature_sensitivity_at_nonclosure():
    gate=replace(G,detuning_error_hz=5.)
    assert m.gate_metrics(gate,replace(IDEAL,nbar=5.))["conditional_bell_fidelity"]<m.gate_metrics(gate,IDEAL)["conditional_bell_fidelity"]


def test_erasure_weight_in_unconditional_fidelity():
    n=replace(IDEAL,electronic_loss_s=2.,scattering_loss_s=3.)
    r=m.gate_metrics(G,n)
    expected=math.exp(-10*r["gate_time_s"])
    assert r["logical_survival"]==pytest.approx(expected)
    assert r["unconditional_bell_fidelity"]==pytest.approx(expected)
    assert r["unconditional_average_gate_fidelity"]==pytest.approx(expected)
    assert r["conditional_average_gate_fidelity"]==pytest.approx(1)


def test_attempt_rate_not_fidelity():
    r=m.gate_metrics(G,replace(IDEAL,electronic_loss_s=3.))
    assert r["surviving_attempt_rate_upper_bound_hz"]==pytest.approx(r["logical_survival"]/r["gate_time_s"])


@pytest.mark.parametrize("g,n",[(G,IDEAL),(replace(G,phase2_rad=.2),replace(IDEAL,nbar=.2,heating_quanta_s=10.)),
                               (replace(G,detuning_error_hz=1.),replace(IDEAL,heating_quanta_s=1.))])
def test_entanglement_fidelity_independent_matrix_units(g,n):
    fe=0j
    for i in range(4):
        for j in range(4):
            unit=np.zeros((4,4),complex);unit[i,j]=1
            out=m.TARGET.conj().T@m.reduced_spin(unit,g,n)@m.TARGET
            fe+=out[i,j]/16
    a=m.gate_metrics(g,n)
    assert a["conditional_entanglement_fidelity"]==pytest.approx(fe.real,abs=1e-12)
    assert a["conditional_average_gate_fidelity"]==pytest.approx((4*fe.real+1)/5)


def test_gaussian_channel_cptp():
    c,_,_=m.gaussian_multiplier(replace(G,detuning_error_hz=2.),replace(IDEAL,nbar=2.,heating_quanta_s=10.))
    assert np.allclose(np.diag(c),1)
    assert np.min(np.linalg.eigvalsh(c))>=-1e-10


def test_finite_hamiltonian_hermitian():
    h,_=m.finite_hamiltonian(G,6)
    assert np.allclose(h.toarray(),h.toarray().conj().T)


@pytest.mark.parametrize("g,n",[(G,IDEAL),
    (G,replace(IDEAL,nbar=.05,heating_quanta_s=10.)),
    (replace(G,detuning_error_hz=1.),replace(IDEAL,nbar=.05)),
    (replace(G,phase2_rad=.2),replace(IDEAL,nbar=.1))])
def test_independent_finite_solver_matches_gaussian(g,n):
    a=m.reduced_spin(RHO,g,n)
    r=m.finite_bell(g,n,cutoff=24)
    assert np.allclose(r["final_spin"],a,atol=3e-6)


def test_ideal_spin_motion_disentangles_at_completion():
    r=m.finite_bell(G,IDEAL,cutoff=16,points=5)
    assert r["rows"][-1]["spin_motion_product_distance"]<1e-6
    assert r["rows"][2]["spin_motion_product_distance"]>.1


def test_finite_dephasing_reduces_bell_fidelity():
    n=replace(IDEAL,pure_dephasing_s=5.)
    r=m.finite_bell(G,n,cutoff=16)["rows"][-1]
    assert r["conditional_bell_fidelity"]<.99


def test_finite_nuclear_decay_reduces_bell_fidelity():
    n=replace(IDEAL,nuclear_decay_s=5.)
    r=m.finite_bell(G,n,cutoff=16)["rows"][-1]
    assert r["conditional_bell_fidelity"]<.99


def test_finite_density_trace_positive():
    r=m.finite_bell(G,replace(IDEAL,heating_quanta_s=10.),cutoff=12)
    a=r["final_density"]
    assert np.trace(a)==pytest.approx(1)
    assert np.allclose(a,a.conj().T,atol=1e-9)
    assert np.linalg.eigvalsh(a).min()>-1e-9


def test_strong_heating_cutoff_converges():
    n=replace(IDEAL,nbar=.05,heating_quanta_s=100.)
    a=m.finite_bell(G,n,cutoff=20)["rows"][-1]
    b=m.finite_bell(G,n,cutoff=28)["rows"][-1]
    assert a["conditional_bell_fidelity"]==pytest.approx(b["conditional_bell_fidelity"],abs=.001)
    assert b["top_probability"]<a["top_probability"]


def test_initial_time_identity():
    r=m.finite_bell(G,IDEAL,cutoff=8,time_s=0.)["rows"][-1]
    assert r["Pgg_conditional"]==pytest.approx(1)
    assert r["logical_survival"]==pytest.approx(1)


def test_spectator_far_detuned():
    s=m.spectator_estimate()
    assert abs(s["detuning_hz"])>700000
    assert s["max_residual_displacement_bound"]<.001


@pytest.mark.parametrize("kwargs",[{"axial_hz":0.},{"selected_mode":"invalid"},{"carrier_pi_s":-1.},
                                  {"duration_scale":0},{"amplitude1":-1},{"amplitude2":float("inf")},
                                  {"phase1_rad":float("nan")},{"detuning_error_hz":float("inf")},
                                  {"beam_angle_deg":200},{"mode_angle_deg":90}])
def test_bad_gate(kwargs):
    with pytest.raises(ValueError):m.Gate(**kwargs)


@pytest.mark.parametrize("kwargs",[{"nbar":-1},{"heating_quanta_s":-1},{"electronic_loss_s":-1},
                                  {"scattering_loss_s":float("nan")},{"nuclear_decay_s":-1},
                                  {"pure_dephasing_s":-1}])
def test_bad_noise(kwargs):
    with pytest.raises(ValueError):m.Noise(**kwargs)


def test_bad_time():
    with pytest.raises(ValueError):m.phase_space(-1,1.)


def test_bad_cutoff():
    with pytest.raises(ValueError):m.finite_hamiltonian(G,1)


def test_outputs(tmp_path):
    s=m.run(tmp_path)
    assert len(s["analytic_cases"])==14
    assert len(s["numerical_checks"])==4
    assert len(s["cutoff_checks"])==3
    for name in ("entanglement_summary.json","ms_gate_sweep.csv","ms_bell_traces.csv","ms_cutoff_checks.csv"):
        assert (tmp_path/name).stat().st_size>0
