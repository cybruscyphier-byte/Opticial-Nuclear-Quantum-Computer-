import json
from dataclasses import replace
import numpy as np
import pytest
from scipy.linalg import expm

from th229_qccd.exp014_branching import (
    G,E,M,LOSS,N,Branching,Parameters,ket,projector,transition,
    hamiltonian,collapse_operators,liouvillian,vec,unvec,propagator,
    propagate,state_metrics,gate_metrics,run)
from th229_qccd.exp013_three_level import simulate_three_level_no_jump

TOL = 3e-7

@pytest.mark.parametrize("fractions", [(-.1,1.1), (.1,.1), (float("nan"),1),
                                       (float("inf"),0), (1.01,0)])
def test_bad_branch_fractions(fractions):
    with pytest.raises(ValueError): Branching(*fractions)

@pytest.mark.parametrize("field,value", [
    ("gamma_p",-1),("gamma_s",-1),("gamma_phi",-1),("gamma_phi",float("nan")),
    ("pulse_s",0),("pulse_s",float("inf")),("one_photon_detuning_hz",0),
    ("two_photon_detuning_hz",float("nan"))])
def test_bad_parameters(field,value):
    with pytest.raises(ValueError): replace(Parameters(), **{field:value})

@pytest.mark.parametrize("points",[0,1,2.5,True])
def test_invalid_points(points):
    with pytest.raises(ValueError): propagate(points=points)

def test_hamiltonian_hermitian_and_sink_uncoupled():
    h=hamiltonian(Parameters())
    assert h.shape==(4,4)
    assert np.array_equal(h,h.conj().T)
    assert np.all(h[LOSS]==0)

def test_branch_collapse_rates_sum_to_gamma():
    p=Parameters(branching=Branching(.2,.8))
    c=collapse_operators(p)
    assert np.allclose(sum(c[k].conj().T@c[k] for k in ("e_to_g","e_to_loss")),
                       p.gamma_p*transition(E,E),rtol=1e-12,atol=1e-12)

def test_generator_matches_direct_matrix_equation():
    p=Parameters(branching=Branching(.2,.8),gamma_phi=10)
    h=hamiltonian(p)
    cs=collapse_operators(p).values()
    psi=np.array([1,2j,3,4j])/np.sqrt(30)
    rho=projector(psi)
    expected=-1j*(h@rho-rho@h)
    for c in cs:
        d=c.conj().T@c
        expected+=c@rho@c.conj().T-(d@rho+rho@d)/2
    actual=unvec(liouvillian(h,cs)@vec(rho))
    assert np.allclose(actual,expected,rtol=1e-10,atol=5e-6)
    assert abs(np.trace(actual))<1e-5

@pytest.mark.parametrize("branch",[Branching(0,1),Branching(1,0),Branching(.9,.1)])
def test_density_validity_across_trajectory(branch):
    r=propagate(Parameters(branching=branch),points=101)
    rho=r["rho"]
    assert np.max(abs(np.trace(rho,axis1=1,axis2=2)-1))<TOL
    assert np.max(abs(rho-rho.conj().transpose(0,2,1)))<TOL
    assert np.min(np.linalg.eigvalsh(rho))>-TOL
    assert np.max(r["populations"])<1+TOL
    assert np.min(np.diff(r["expected_p_events"]))>-1e-10
    assert np.min(np.diff(r["expected_s_events"]))>-1e-10

def test_exact_initial_state_and_zero_initial_counts():
    r=propagate(points=11)
    assert np.array_equal(r["rho"][0],projector(ket(G)))
    assert r["expected_p_events"][0]==r["expected_s_events"][0]==0

def test_sink_is_absorbing():
    r=propagate(psi=ket(LOSS),points=51)
    assert np.allclose(r["rho"],projector(ket(LOSS)),atol=TOL,rtol=0)

def test_absorbing_limit_matches_exp013():
    p=Parameters(branching=Branching(0,1))
    a=propagate(p,points=101)
    b=simulate_three_level_no_jump(points=101)
    for index,key in [(G,"ground_no_jump"),(E,"intermediate_no_jump"),(M,"isomer_no_jump")]:
        assert np.allclose(a["populations"][:,index],b[key],atol=TOL,rtol=0)
    assert np.allclose(a["expected_p_events"],b["spontaneous_event_probability"],atol=TOL,rtol=0)
    assert np.allclose(a["expected_s_events"],b["electronic_leakage_probability"],atol=TOL,rtol=0)

@pytest.mark.parametrize("branch",[Branching(0,1),Branching(1,0),Branching(.9,.1)])
def test_sink_equals_integrated_loss_flux(branch):
    p=Parameters(branching=branch)
    r=propagate(p)
    assert np.allclose(r["populations"][:,LOSS],
                       branch.to_loss*r["expected_p_events"]+r["expected_s_events"],atol=TOL,rtol=0)

def test_ground_return_enables_reexcitation():
    a=propagate(Parameters(branching=Branching(0,1)))
    b=propagate(Parameters(branching=Branching(1,0)))
    assert b["populations"][-1,M]>a["populations"][-1,M]
    assert b["expected_p_events"][-1]>a["expected_p_events"][-1]
    assert b["populations"][-1,LOSS]<a["populations"][-1,LOSS]

def test_no_decay_ideal_pi_transfer_and_gate():
    p=Parameters(gamma_p=0,gamma_s=0,gamma_phi=0)
    r=propagate(p)
    assert r["populations"][-1,M]>0.99999
    assert r["expected_p_events"][-1]==r["expected_s_events"][-1]==0
    assert gate_metrics(p)["average_x_fidelity"]>0.99999

def test_dephasing_operator_has_correct_coherence_rate():
    p=Parameters(gamma_p=0,gamma_s=0,gamma_phi=10)
    l=liouvillian(np.zeros((N,N)),collapse_operators(p).values())
    state=projector((ket(G)+ket(M))/np.sqrt(2))
    out=unvec(expm(l*.1)@vec(state))
    assert out[G,M].real==pytest.approx(.5*np.exp(-1),abs=1e-12)
    assert out[G,G].real==pytest.approx(.5,abs=1e-12)

def test_dephasing_reduces_gate_fidelity():
    p=Parameters()
    assert gate_metrics(replace(p,gamma_phi=10))["average_x_fidelity"] < gate_metrics(p)["average_x_fidelity"]

def test_gate_fidelity_penalizes_leakage():
    met=gate_metrics()
    assert 0<met["average_x_fidelity"]<=met["average_logical_survival"]+TOL<1
    assert met["average_gate_infidelity"]==pytest.approx(1-met["average_x_fidelity"])
    assert len(met["six_input_fidelities"])==6

def test_six_state_gate_metric_matches_choi_formula():
    p=Parameters()
    s=np.linalg.matrix_power(propagator(p,101),100)[:16,:16]
    xs=[ket(M),ket(G)]
    survival=0
    overlap=0j
    for i,a in enumerate([G,M]):
        for j,b in enumerate([G,M]):
            rho=unvec(s@vec(transition(a,b)))
            overlap+=np.vdot(xs[i],rho@xs[j])
            if i==j: survival+=rho[G,G].real+rho[M,M].real
    assert gate_metrics(p,101)["average_x_fidelity"]==pytest.approx((overlap.real+survival)/6,abs=1e-12)

def test_plus_input_coherence_and_purity_reported():
    r=propagate(psi=(ket(G)+ket(M))/np.sqrt(2))
    a=state_metrics(r["rho"][0]); b=state_metrics(r["rho"][-1])
    assert a["logical_coherence_abs"]==pytest.approx(.5)
    assert a["full_purity"]==pytest.approx(1)
    assert 0<=b["conditional_logical_purity"]<=1+TOL
    assert b["full_purity"]<1

def test_grid_convergence():
    a=propagate(points=51); b=propagate(points=301)
    assert np.allclose(a["rho"][-1],b["rho"][-1],atol=TOL,rtol=0)
    assert a["expected_p_events"][-1]==pytest.approx(b["expected_p_events"][-1],abs=TOL,rel=0)

def test_detuning_reduces_transfer():
    assert propagate(Parameters(two_photon_detuning_hz=50))["populations"][-1,M]<propagate()["populations"][-1,M]

def test_full_channel_choi_positive_and_trace_preserving():
    p=Parameters()
    s=np.linalg.matrix_power(propagator(p,101),100)[:16,:16]
    choi=np.block([[unvec(s@vec(transition(i,j))) for j in range(N)] for i in range(N)])
    assert np.max(np.abs(choi-choi.conj().T))<TOL
    assert np.min(np.linalg.eigvalsh(choi))>-TOL
    assert np.max(abs(vec(np.eye(N))@s-vec(np.eye(N))))<TOL

def test_output_files(tmp_path):
    r=run(tmp_path)
    assert len(r["scenarios"])==7
    assert abs(r["exp013_comparison"]["difference"])<TOL
    assert json.loads((tmp_path/"branching_summary.json").read_text())==r
    assert len((tmp_path/"branching_traces.csv").read_text().splitlines())==1+7*201


def test_no_uphill_spontaneous_isomer_channel():
    assert "e_to_m" not in collapse_operators(Parameters())
