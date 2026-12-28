import math
from dataclasses import replace

import numpy as np
import pytest

from th229_qccd import exp019_storage as m

IDEAL=m.Rates(control_loss_s=0.,nuclear_decay_s=0.)
BASE=m.Transfer()
PLUS=(m.ket(m.CG)+m.ket(m.CM))/math.sqrt(2)


def apply(c,rho):
    return m.unvec(c@m.vec(rho))


def test_hamiltonian_hermitian():
    h=m.transfer_hamiltonian(m.Transfer(m_relative_phase_rad=.3,m_detuning_hz=100.))
    assert np.allclose(h,h.conj().T)


def test_fixed_nuclear_label_no_cross_coupling():
    h=m.transfer_hamiltonian()
    assert np.all(h[np.ix_([m.CG,m.SG],[m.CM,m.SM])]==0)
    assert np.all(h[m.LOSS]==0)


@pytest.mark.parametrize("source,target",[(m.CG,m.SG),(m.CM,m.SM)])
def test_ideal_write_population(source,target):
    out=apply(m.transfer_channel(rates=IDEAL),m.projector(m.ket(source)))
    assert out[target,target].real==pytest.approx(1,abs=1e-12)


def test_ideal_write_preserves_plus():
    out=apply(m.transfer_channel(rates=IDEAL),m.projector(PLUS))
    target=(m.ket(m.SG)+m.ket(m.SM))/math.sqrt(2)
    assert np.allclose(out,m.projector(target),atol=1e-12)


@pytest.mark.parametrize("t",[0.,.05,1.,1000.])
def test_ideal_roundtrip_identity(t):
    assert m.logical_channel_metrics(m.roundtrip_channel(t,rates=IDEAL))["average_fidelity"]==pytest.approx(1,abs=1e-12)


@pytest.mark.parametrize("phase",[.1,.3,math.pi])
def test_matched_phase_cancels(phase):
    p=replace(BASE,m_relative_phase_rad=phase)
    assert m.logical_channel_metrics(m.roundtrip_channel(1.,p,p,rates=IDEAL))["average_fidelity"]==pytest.approx(1,abs=1e-12)


@pytest.mark.parametrize("phase",[.1,.3,math.pi])
def test_phase_mismatch_matches_rotation_formula(phase):
    p=replace(BASE,m_relative_phase_rad=phase)
    c=m.roundtrip_channel(0.,p,BASE,rates=IDEAL)
    assert m.logical_channel_metrics(c)["average_fidelity"]==pytest.approx((2+math.cos(phase))/3,abs=1e-12)


def test_phase_correction_recovers_identity():
    p=replace(BASE,m_relative_phase_rad=.4)
    c=m.roundtrip_channel(.2,p,BASE,rates=IDEAL,correction_rad=-.4)
    assert m.logical_channel_metrics(c)["average_fidelity"]==pytest.approx(1,abs=1e-12)


@pytest.mark.parametrize("v",[0.,.3,.99,1.])
def test_environment_overlap_changes_coherence_not_population(v):
    p=replace(BASE,which_path_visibility=v)
    c=m.roundtrip_channel(0.,p,p,rates=IDEAL)
    r=m.logical_channel_metrics(c)
    assert r["target_manifold_survival"]==pytest.approx(1)
    assert r["logical_zero_transfer"]==pytest.approx(1)
    assert r["logical_one_transfer"]==pytest.approx(1)
    assert r["plus_state_coherence"]==pytest.approx(v*v)
    assert r["average_fidelity"]==pytest.approx((2+v*v)/3)


def test_one_leg_transfer_amplitude_error():
    p=replace(BASE,m_amplitude=.8)
    r=m.logical_channel_metrics(m.transfer_channel(p,IDEAL),m.CONTROL,m.STORAGE)
    assert r["logical_one_transfer"]==pytest.approx(math.sin(.8*math.pi/2)**2)
    assert r["logical_zero_transfer"]==pytest.approx(1)


def test_one_leg_detuning_matches_rabi_formula():
    p=replace(BASE,m_detuning_hz=150.)
    omega=math.pi/p.pi_time_s
    d=2*math.pi*p.m_detuning_hz
    effective=math.hypot(omega,d)
    expected=omega**2/effective**2*math.sin(effective*p.pi_time_s/2)**2
    r=m.logical_channel_metrics(m.transfer_channel(p,IDEAL),m.CONTROL,m.STORAGE)
    assert r["logical_one_transfer"]==pytest.approx(expected)


def test_zero_drive_keeps_population():
    p=replace(BASE,g_amplitude=0.,m_amplitude=0.)
    r=m.logical_channel_metrics(m.transfer_channel(p,IDEAL),m.CONTROL,m.STORAGE)
    assert r["target_manifold_survival"]==pytest.approx(0)
    assert r["wrong_manifold_population"]==pytest.approx(1)
    assert r["survival_weighted_conditional_fidelity"] is None


def test_spontaneous_loss_absorbing():
    rho=m.projector(m.ket(m.LOSS))
    assert np.allclose(apply(m.roundtrip_channel(1.),rho),rho)


def test_idle_control_loss_matches_exponential():
    p=m.Rates(nuclear_decay_s=0.)
    r=m.logical_channel_metrics(m.idle_channel(.6,rates=p))
    assert r["target_manifold_survival"]==pytest.approx(math.exp(-1))
    assert r["outside_population"]==pytest.approx(1-math.exp(-1))


def test_idle_storage_loss_matches_exponential():
    p=replace(IDEAL,storage_loss_s=.2)
    r=m.logical_channel_metrics(m.idle_channel(2.,rates=p),m.STORAGE,m.STORAGE)
    assert r["target_manifold_survival"]==pytest.approx(math.exp(-.4))


@pytest.mark.parametrize("code",[m.CONTROL,m.STORAGE])
def test_nuclear_relaxation_preserves_manifold_survival(code):
    r=apply(m.idle_channel(1.,rates=replace(IDEAL,nuclear_decay_s=1.)),m.projector(m.ket(code[1])))
    assert r[code[0],code[0]].real==pytest.approx(1-math.exp(-1))
    assert r[code[1],code[1]].real==pytest.approx(math.exp(-1))


def test_storage_dephasing_envelope():
    rate=.4; t=.7
    s=(m.ket(m.SG)+m.ket(m.SM))/math.sqrt(2)
    r=apply(m.idle_channel(t,rates=replace(IDEAL,storage_dephasing_s=rate)),m.projector(s))
    assert 2*abs(r[m.SG,m.SM])==pytest.approx(math.exp(-rate*t))


def test_static_phase_noise_envelope():
    n=m.FrequencyNoise("static",.1)
    c=m.roundtrip_channel(2.,storage=m.Storage(noises=(n,)),rates=IDEAL)
    r=m.logical_channel_metrics(c)
    factor=math.exp(-(2*math.pi*.1*2)**2/2)
    assert r["plus_state_coherence"]==pytest.approx(factor)
    assert r["average_fidelity"]==pytest.approx((2+factor)/3)


def test_storage_detuning_recovery():
    c=m.roundtrip_channel(2.,storage=m.Storage(storage_detuning_hz=.1),rates=IDEAL,
                          correction_rad=-2*math.pi*.1*2)
    assert m.logical_channel_metrics(c)["average_fidelity"]==pytest.approx(1)


def test_extra_transfer_loss_lowers_fidelity():
    p=replace(BASE,extra_loss_s=10.)
    a=m.logical_channel_metrics(m.roundtrip_channel(0.,rates=IDEAL))
    b=m.logical_channel_metrics(m.roundtrip_channel(0.,p,p,rates=IDEAL))
    assert b["average_fidelity"]<a["average_fidelity"]


@pytest.mark.parametrize("case",["write","retrieve","idle","roundtrip","dephasing"])
def test_cptp(case):
    p=m.Transfer(m_amplitude=.94,m_detuning_hz=22.,m_relative_phase_rad=.4,which_path_visibility=.91)
    s=m.Storage(noises=(m.FrequencyNoise("ou",.2,.3),))
    c={"write":lambda:m.transfer_channel(p),"retrieve":lambda:m.transfer_channel(p,reverse=True),
       "idle":lambda:m.idle_channel(.4,s),"roundtrip":lambda:m.roundtrip_channel(.4,p,p,s),
       "dephasing":lambda:m.visibility_channel(.2)}[case]()
    assert np.allclose(m.vec(np.eye(m.N))@c,m.vec(np.eye(m.N)),atol=1e-9)
    choi=np.zeros((m.N*m.N,m.N*m.N),complex)
    for i in range(m.N):
        for j in range(m.N):
            choi[i*m.N:(i+1)*m.N,j*m.N:(j+1)*m.N]=apply(c,m.transition(i,j))
    assert np.allclose(choi,choi.conj().T,atol=1e-9)
    assert np.linalg.eigvalsh((choi+choi.conj().T)/2).min()>=-1e-9


@pytest.mark.parametrize("target,channel_func",[
    (m.STORAGE,lambda:m.transfer_channel(m.Transfer(m_amplitude=.9))),
    (m.CONTROL,lambda:m.roundtrip_channel(.6,m.Transfer(which_path_visibility=.8))),
])
def test_entanglement_fidelity_relation_with_leakage(target,channel_func):
    r=m.logical_channel_metrics(channel_func(),m.CONTROL,target)
    assert r["average_fidelity"]==pytest.approx((2*r["entanglement_fidelity"]+r["target_manifold_survival"])/3)
    assert r["target_manifold_survival"]+r["wrong_manifold_population"]+r["outside_population"]==pytest.approx(1)


def test_repeated_zero_is_identity():
    assert m.repeated_cycles(m.roundtrip_channel(1.),0)["average_fidelity"]==pytest.approx(1)


def test_repeated_ideal_identity():
    assert m.repeated_cycles(m.roundtrip_channel(1.,rates=IDEAL),100)["average_fidelity"]==pytest.approx(1)


def test_repeated_nominal_loss_accumulates():
    c=m.roundtrip_channel(.01)
    assert m.repeated_cycles(c,100)["target_manifold_survival"]<m.repeated_cycles(c,1)["target_manifold_survival"]


def test_repeated_phase_error_accumulates_coherently():
    p=replace(BASE,m_relative_phase_rad=.03)
    c=m.roundtrip_channel(0.,p,BASE,rates=IDEAL)
    assert m.repeated_cycles(c,32)["average_fidelity"]==pytest.approx((2+math.cos(32*.03))/3)


def test_repeated_visibility_independent_channels():
    p=replace(BASE,which_path_visibility=.99)
    c=m.roundtrip_channel(0.,p,p,rates=IDEAL)
    assert m.repeated_cycles(c,32)["average_fidelity"]==pytest.approx((2+.99**64)/3)


def test_nominal_storage_beats_control_at_equal_elapsed_time():
    t=.6
    s=m.logical_channel_metrics(m.roundtrip_channel(t))["average_fidelity"]
    direct=m.logical_channel_metrics(m.idle_channel(t+2*BASE.pi_time_s))["average_fidelity"]
    assert s>direct


@pytest.mark.parametrize("kwargs",[{"pi_time_s":0.},{"pi_time_s":float("nan")},{"g_amplitude":-1.},
 {"m_amplitude":float("inf")},{"m_relative_phase_rad":float("nan")},{"g_detuning_hz":float("inf")},
 {"which_path_visibility":-1.},{"which_path_visibility":1.1},{"extra_loss_s":-1.}])
def test_bad_transfer_parameters(kwargs):
    with pytest.raises(ValueError): m.Transfer(**kwargs)


@pytest.mark.parametrize("kwargs",[{"control_loss_s":-1.},{"storage_loss_s":float("inf")},
 {"nuclear_decay_s":-1.},{"storage_dephasing_s":-1.}])
def test_bad_rates(kwargs):
    with pytest.raises(ValueError): m.Rates(**kwargs)


@pytest.mark.parametrize("t",[-1.,float("nan"),float("inf")])
def test_bad_idle_time(t):
    with pytest.raises(ValueError): m.idle_channel(t)


@pytest.mark.parametrize("n",[-1,1.5,True])
def test_bad_repetition(n):
    with pytest.raises(ValueError): m.repeated_cycles(np.eye(m.N*m.N),n)


def test_output_files(tmp_path):
    summary=m.run(tmp_path)
    assert len(summary["cases"])==15
    assert len(summary["repeated_cycles"])==21
    for name in ("storage_summary.json","storage_sweep.csv","repeated_storage.csv"):
        assert (tmp_path/name).stat().st_size>0
