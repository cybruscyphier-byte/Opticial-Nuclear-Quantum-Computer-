import math
from dataclasses import replace

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.linalg import expm

from th229_qccd import exp023_photonic as m

BASE=m.Branch()
IDEAL=replace(BASE,source_loss_s=0.,excited_loss_s=0.,kappa_internal_s=0.)


def test_hamiltonian_hermitian_and_units():
    b=replace(BASE,drive_phase_rad=.3,excited_detuning_hz=10.,cavity_detuning_hz=-20.)
    h=m.hamiltonian(b)
    assert np.allclose(h,h.conj().T)
    assert h[m.E,m.S]==pytest.approx(math.pi*b.drive_hz*np.exp(.3j))
    assert h[m.C,m.E]==pytest.approx(2*math.pi*b.cavity_g_hz)
    assert h[m.E,m.E]==pytest.approx(20*math.pi)
    assert h[m.C,m.C]==pytest.approx(-40*math.pi)


def test_amplitude_generator_loss_identity():
    a=m.amplitude_generator(BASE)
    assert np.allclose(a+a.conj().T,-np.diag([BASE.source_loss_s,BASE.excited_loss_s,
                                              BASE.kappa_external_s+BASE.kappa_internal_s]))


@pytest.mark.parametrize("b",[BASE,IDEAL,replace(BASE,excited_loss_s=1e9),
                               replace(BASE,drive_hz=0.),replace(BASE,cavity_g_hz=0.)])
def test_probability_balance(b):
    trace=m.branch_integrals(b,.04,41)
    for row in trace:
        assert row["probability_balance"]==pytest.approx(1,abs=2e-7)
        assert all(row[k]>=-1e-9 for k in ("source","intermediate","cavity","source_loss","excited_loss","external_photon","internal_loss"))


@pytest.mark.parametrize("b",[BASE,replace(BASE,drive_hz=30.),replace(BASE,cavity_detuning_hz=500.)])
def test_integrated_states_match_amplitude_propagation(b):
    t,v=m.amplitude_trace(b,.02,31)
    r=m.branch_integrals(b,.02,31)
    for a,q in zip(v,r):
        assert np.abs(a)**2==pytest.approx([q["source"],q["intermediate"],q["cavity"]],abs=1e-10)


def test_flux_integral_independent_quadrature():
    a=m.amplitude_generator(BASE)
    def f(t):return BASE.kappa_external_s*abs(expm(a*t)[m.C,m.S])**2
    expected=quad(f,0,.01,epsabs=1e-9,limit=200)[0]
    assert m.branch_integrals(BASE,.01,2)[-1]["external_photon"]==pytest.approx(expected,abs=1e-8)


def test_cross_overlap_independent_quadrature():
    b=replace(BASE,drive_hz=90.,drive_phase_rad=.2,output_offset_hz=23.)
    a0=m.amplitude_generator(BASE);a1=m.amplitude_generator(b)
    def f(t):
        return math.sqrt(BASE.kappa_external_s*b.kappa_external_s)*expm(a0*t)[m.C,m.S]*np.conj(expm(a1*t)[m.C,m.S])*np.exp(2j*math.pi*23*t)
    expected=quad(lambda t:f(t).real,0,.015,epsabs=1e-9,limit=200)[0]+1j*quad(lambda t:f(t).imag,0,.015,epsabs=1e-9,limit=200)[0]
    assert m.integrated_overlap(BASE,b,.015,2)[-1]==pytest.approx(expected,abs=1e-8)


@pytest.mark.parametrize("t",[0.,.001,.01,.04,.08])
def test_matched_overlap_equals_success(t):
    p=m.branch_integrals(BASE,t,2)[-1]["collected_photon"]
    c=m.integrated_overlap(BASE,BASE,t,2)[-1]
    assert c==pytest.approx(p,abs=1e-9)


def test_zero_drive_no_emission():
    b=replace(BASE,drive_hz=0.)
    r=m.branch_integrals(b,.04,2)[-1]
    assert r["external_photon"]==0
    assert r["source"]==pytest.approx(math.exp(-BASE.source_loss_s*.04))


def test_zero_cavity_coupling_no_emission():
    r=m.branch_integrals(replace(BASE,cavity_g_hz=0.),.04,2)[-1]
    assert r["external_photon"]==0


def test_zero_external_port_no_collection():
    b=replace(BASE,kappa_external_s=0.)
    r=m.evaluate(m.Interface(b,b),2)["metrics"]
    assert r["mean_success"]==0
    assert r["survival_weighted_conditional_fidelity"] is None


def test_zero_collection_no_success():
    b=replace(BASE,collection_efficiency=0.)
    r=m.evaluate(m.Interface(b,b),2)["metrics"]
    assert r["mean_success"]==0
    assert r["conditional_reference_negativity"] is None


def test_short_lived_auxiliary_suppresses_emission():
    b=replace(BASE,excited_loss_s=1e9)
    p=m.evaluate(m.Interface(b,b),2)["metrics"]
    assert 0<p["mean_success"]<1e-6
    assert p["survival_weighted_conditional_fidelity"]==pytest.approx(1,abs=1e-6)


def test_loss_free_near_complete_long_window():
    r=m.evaluate(m.Interface(IDEAL,IDEAL,duration_s=.2),2)["metrics"]
    assert r["mean_success"]>.9999


def test_nominal_loss_reduces_unconditional_fidelity():
    a=m.evaluate(m.Interface(IDEAL,IDEAL),2)["metrics"]
    b=m.evaluate(m.Interface(),2)["metrics"]
    assert b["unconditional_average_fidelity"]<a["unconditional_average_fidelity"]


def test_matched_nominal_conditional_reference_preserved():
    r=m.evaluate(m.Interface(),2)["metrics"]
    assert r["survival_weighted_conditional_fidelity"]==pytest.approx(1)
    assert r["conditional_reference_bell_fidelity"]==pytest.approx(1)
    assert r["conditional_reference_negativity"]==pytest.approx(.5)
    assert r["unconditional_average_fidelity"]==pytest.approx(r["mean_success"])


@pytest.mark.parametrize("v",[0.,.3,.9,1.])
def test_residual_ion_which_path_coherence(v):
    r=m.evaluate(m.Interface(residual_ion_overlap=v),2)["metrics"]
    assert r["normalized_photonic_mode_overlap"]==pytest.approx(1)
    assert r["normalized_mode_and_ion_overlap"]==pytest.approx(v)
    assert r["survival_weighted_conditional_fidelity"]==pytest.approx((2+v)/3)
    assert r["conditional_reference_negativity"]==pytest.approx(v/2)


def test_distinct_final_ion_no_reference_entanglement():
    r=m.evaluate(m.Interface(residual_ion_overlap=0.),2)["metrics"]
    assert r["conditional_reference_negativity"]==0
    assert r["conditional_reference_bell_fidelity"]==pytest.approx(.5)


@pytest.mark.parametrize("phase",[.1,.3,math.pi])
def test_drive_phase_error_and_correction(phase):
    b=replace(BASE,drive_phase_rad=phase)
    r=m.evaluate(m.Interface(BASE,b),2)["metrics"]
    assert r["survival_weighted_conditional_fidelity"]==pytest.approx((2+math.cos(phase))/3)
    r=m.evaluate(m.Interface(BASE,b,phase_correction_rad=-phase),2)["metrics"]
    assert r["survival_weighted_conditional_fidelity"]==pytest.approx(1)


def test_output_frequency_mismatch_changes_overlap_not_efficiency():
    r=m.evaluate(m.Interface(BASE,replace(BASE,output_offset_hz=100.)),2)["metrics"]
    a=m.evaluate(m.Interface(),2)["metrics"]
    assert r["mean_success"]==pytest.approx(a["mean_success"])
    assert r["normalized_photonic_mode_overlap"]<.2
    assert r["conditional_reference_negativity"]<.1


def test_common_carrier_offset_irrelevant():
    b=replace(BASE,output_offset_hz=100.)
    a=m.evaluate(m.Interface(b,b),2)["metrics"]
    assert a["normalized_photonic_mode_overlap"]==pytest.approx(1)


def test_collection_equal_loss_preserves_conditional_fidelity():
    b=replace(BASE,collection_efficiency=.5)
    a=m.evaluate(m.Interface(),2)["metrics"]
    r=m.evaluate(m.Interface(b,b),2)["metrics"]
    assert r["mean_success"]==pytest.approx(a["mean_success"]/2)
    assert r["survival_weighted_conditional_fidelity"]==pytest.approx(1)


def test_unequal_collection_filters_unknown_amplitudes():
    r=m.evaluate(m.Interface(BASE,replace(BASE,collection_efficiency=.5)),2)["metrics"]
    assert r["branch_success_imbalance"]>0
    assert r["normalized_photonic_mode_overlap"]==pytest.approx(1)
    assert r["survival_weighted_conditional_fidelity"]<1


@pytest.mark.parametrize("b",[replace(BASE,drive_hz=90.),replace(BASE,cavity_g_hz=800.),
                             replace(BASE,excited_detuning_hz=500.),replace(BASE,cavity_detuning_hz=500.)])
def test_branch_mismatch_degrades_conditional_mapping(b):
    r=m.evaluate(m.Interface(BASE,b),2)["metrics"]
    assert r["survival_weighted_conditional_fidelity"]<1
    assert 0<=r["normalized_photonic_mode_overlap"]<=1+1e-9


@pytest.mark.parametrize("conf",[m.Interface(),m.Interface(residual_ion_overlap=0.),
                               m.Interface(BASE,replace(BASE,output_offset_hz=100.)),
                               m.Interface(BASE,replace(BASE,collection_efficiency=.2))])
def test_channel_cptp_and_reference_negativity(conf):
    g,*_=m.success_gram(conf,2)
    r=m.reference_state(g)
    assert np.trace(r)==pytest.approx(1)
    assert np.allclose(r,r.conj().T)
    assert np.linalg.eigvalsh(r).min()>=-1e-9
    ref=np.trace(r.reshape(2,3,2,3),axis1=1,axis2=3)
    assert np.allclose(ref,np.eye(2)/2)
    pt=r.reshape(2,3,2,3).transpose(2,1,0,3).reshape(6,6)
    eig=np.linalg.eigvalsh(pt)
    assert -eig[eig<0].sum()==pytest.approx(m.channel_metrics(g)["unconditional_reference_negativity"],abs=1e-9)


def test_six_state_average_matches_formula():
    g,*_=m.success_gram(m.Interface(BASE,replace(BASE,drive_phase_rad=.3,collection_efficiency=.6)),2)
    states=[np.array([1,0]),np.array([0,1])]+[np.array([1,p])/math.sqrt(2) for p in (1,-1,1j,-1j)]
    vals=[]
    for u in states:
        r=m.output_channel(np.outer(u,u.conj()),g)
        vals.append(np.vdot(u,r[:2,:2]@u).real)
    assert np.mean(vals)==pytest.approx(m.channel_metrics(g)["unconditional_average_fidelity"])


def test_basis_success_matches_output():
    g,*_=m.success_gram(m.Interface(BASE,replace(BASE,collection_efficiency=.3)),2)
    for i in (0,1):
        x=np.zeros((2,2));x[i,i]=1
        r=m.output_channel(x,g)
        assert r[i,i]==pytest.approx(g[i,i])
        assert r[2,2]==pytest.approx(1-g[i,i])


def test_analytic_flux_independent_of_grid():
    a=m.evaluate(m.Interface(),2)["metrics"]
    b=m.evaluate(m.Interface(),201)["metrics"]
    assert a["mean_success"]==pytest.approx(b["mean_success"],abs=1e-10)
    assert a["coherence_real"]==pytest.approx(b["coherence_real"],abs=1e-10)


def test_cooperativity_convention():
    expected=4*(2*math.pi*BASE.cavity_g_hz)**2/((BASE.kappa_external_s+BASE.kappa_internal_s)*BASE.excited_loss_s)
    assert m.cooperativity_proxy(BASE)==pytest.approx(expected)
    assert m.cooperativity_proxy(IDEAL) is None


@pytest.mark.parametrize("kwargs",[{"drive_hz":-1},{"cavity_g_hz":-1},{"excited_loss_s":-1},
 {"source_loss_s":float("inf")},{"kappa_external_s":-1},{"kappa_internal_s":-1},
 {"collection_efficiency":1.1},{"collection_efficiency":-.1},{"drive_phase_rad":float("nan")},
 {"output_offset_hz":float("inf")},{"excited_detuning_hz":float("nan")}])
def test_bad_branch(kwargs):
    with pytest.raises(ValueError):m.Branch(**kwargs)


@pytest.mark.parametrize("kwargs",[{"duration_s":0},{"duration_s":float("nan")},{"residual_ion_overlap":1.1},
                                  {"phase_correction_rad":float("inf")},{"branch0":None}])
def test_bad_interface(kwargs):
    with pytest.raises(ValueError):m.Interface(**kwargs)


@pytest.mark.parametrize("gram",[np.array([[1.,2.],[2.,1.]]),np.diag([1.2,.5]),np.array([[.8,.2],[.4,.8]])])
def test_bad_gram(gram):
    with pytest.raises(ValueError):m.output_channel(np.eye(2)/2,gram)


def test_bad_time():
    with pytest.raises(ValueError):m.branch_integrals(BASE,-1.)


def test_outputs(tmp_path):
    s=m.run(tmp_path)
    assert len(s["cases"])==15
    assert len(s["duration_sweep"])==7
    for name in ("photonic_summary.json","photonic_sweep.csv","photon_wavepackets.csv","emission_duration_sweep.csv"):
        assert (tmp_path/name).stat().st_size>0
