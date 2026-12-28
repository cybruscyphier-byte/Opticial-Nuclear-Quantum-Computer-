import csv
import json
import math
from dataclasses import replace
import numpy as np
import pytest

from th229_qccd.exp014_branching import (G,E,M,LOSS,N,Parameters,ket,projector,transition,
    vec,unvec,hamiltonian,gate_metrics,propagate)
from th229_qccd.exp015_laser_noise import (Noise,Shot,shot_from_normal,positive_intensity,
    noisy_hamiltonian,shot_channel,channel_metrics,ensemble,run)

TOL=5e-7

@pytest.mark.parametrize("field,value",[
    ("intensity_cv_269",-1),("intensity_cv_330",float("nan")),
    ("phase_rms_269_rad",-1),("phase_rms_330_rad",float("inf")),
    ("intensity_log_correlation",1.01),("phase_correlation",-1.01),
    ("two_photon_detuning_rms_hz",-1),("extra_dephasing_s",-1)])
def test_invalid_noise_rejected(field,value):
    with pytest.raises(ValueError): Noise(**{field:value})

@pytest.mark.parametrize("field,value",[("intensity_269",0),("intensity_330",-1),
    ("phase_269_rad",float("nan")),("detuning_error_hz",float("inf"))])
def test_invalid_shot_rejected(field,value):
    with pytest.raises(ValueError): Shot(**{field:value})

@pytest.mark.parametrize("samples",[0,1,2.5,True])
def test_invalid_sample_count(samples):
    with pytest.raises(ValueError): ensemble(samples=samples)

def test_wrong_normal_shape():
    with pytest.raises(ValueError): shot_from_normal(Noise(),[1,2])
    with pytest.raises(ValueError): ensemble(samples=3,normals=np.zeros((2,5)))

def test_log_normal_positive_and_moments():
    z=np.random.default_rng(12).standard_normal(100000)
    values=np.array([positive_intensity(.1,x) for x in z])
    assert min(values)>0
    assert np.mean(values)==pytest.approx(1,abs=.001)
    assert np.std(values)/np.mean(values)==pytest.approx(.1,abs=.001)

def test_phase_correlation_and_sum():
    noise=Noise(phase_rms_269_rad=.1,phase_rms_330_rad=.1,phase_correlation=-1)
    s=shot_from_normal(noise,[0,0,1,2,0])
    assert s.phase_269_rad+s.phase_330_rad==0

def test_correlated_intensity_equal():
    n=Noise(intensity_cv_269=.1,intensity_cv_330=.1,intensity_log_correlation=1)
    s=shot_from_normal(n,[1,2,0,0,0])
    assert s.intensity_269==s.intensity_330

def test_noise_free_hamiltonian_exact():
    assert np.array_equal(noisy_hamiltonian(Parameters(),Shot()),hamiltonian(Parameters()))

def test_hamiltonian_hermitian_and_scaling():
    p=Parameters(); base=hamiltonian(p)
    h=noisy_hamiltonian(p,Shot(4,.25,.2,.3,50))
    assert np.array_equal(h,h.conj().T)
    assert h[E,G]/base[E,G]==pytest.approx(2*np.exp(.2j))
    assert h[M,E]/base[M,E]==pytest.approx(.5*np.exp(.3j))
    assert h[M,M]-base[M,M]==pytest.approx(-2*np.pi*50)
    assert np.all(h[LOSS]==0)

def test_no_noise_matches_exp014_gate_and_transfer():
    p=Parameters()
    m=ensemble(p,samples=4)["metrics"]
    assert m["average_x_fidelity"]==pytest.approx(gate_metrics(p)["average_x_fidelity"],abs=TOL,rel=0)
    assert m["ground_input_isomer_population"]==pytest.approx(propagate(p)["populations"][-1,M],abs=TOL,rel=0)
    assert m["mc_standard_error"]<1e-14

def test_fast_dephasing_proxy_matches_exp014():
    p=Parameters()
    m=ensemble(p,Noise(extra_dephasing_s=10),samples=4)["metrics"]
    assert m["average_x_fidelity"]==pytest.approx(gate_metrics(replace(p,gamma_phi=10))["average_x_fidelity"],abs=TOL,rel=0)

@pytest.mark.parametrize("phase",[0,.2,math.pi/2,math.pi])
def test_phase_only_ideal_gate_analytic(phase):
    p=Parameters(gamma_p=0,gamma_s=0,gamma_phi=0)
    m=channel_metrics(shot_channel(p,Shot(phase_269_rad=phase)))
    expected=(1+2*math.cos(phase)**2)/3
    assert m["average_x_fidelity"]==pytest.approx(expected,abs=TOL,rel=0)
    assert m["ground_input_isomer_population"]>0.99999

def test_two_absorbed_phases_add_not_subtract():
    p=Parameters()
    a=shot_channel(p,Shot(phase_269_rad=.3,phase_330_rad=.4))
    b=shot_channel(p,Shot(phase_330_rad=.7))
    # Intermediate phase gauge differs; logical metrics must agree.
    for k,v in channel_metrics(a).items():
        assert v==pytest.approx(channel_metrics(b)[k],abs=TOL,rel=0)

def test_phase_only_does_not_reduce_population_but_reduces_fidelity():
    a=ensemble(samples=32)["metrics"]
    b=ensemble(noise=Noise(phase_rms_269_rad=.3),samples=32)["metrics"]
    assert b["ground_input_isomer_population"]==pytest.approx(a["ground_input_isomer_population"],abs=TOL,rel=0)
    assert b["average_x_fidelity"]<a["average_x_fidelity"]-.01

def test_amplitude_and_detuning_reduce_fidelity_in_selected_case():
    a=ensemble(samples=32)["metrics"]["average_x_fidelity"]
    b=ensemble(noise=Noise(intensity_cv_269=.1,intensity_cv_330=.1),samples=32)["metrics"]["average_x_fidelity"]
    c=ensemble(noise=Noise(two_photon_detuning_rms_hz=50),samples=32)["metrics"]["average_x_fidelity"]
    assert b<a and c<a

def test_reproducible_seed():
    n=Noise(phase_rms_269_rad=.2,two_photon_detuning_rms_hz=10)
    a=ensemble(noise=n,samples=16,seed=12)
    b=ensemble(noise=n,samples=16,seed=12)
    assert np.array_equal(a["shot_fidelities"],b["shot_fidelities"])
    assert a["metrics"]==b["metrics"]

def test_ensemble_channel_positive_trace_preserving():
    n=Noise(.05,.05,0,.2,.2,0,20)
    s=ensemble(noise=n,samples=32)["channel"]
    choi=np.block([[unvec(s@vec(transition(i,j))) for j in range(N)] for i in range(N)])
    assert np.max(abs(choi-choi.conj().T))<TOL
    assert np.min(np.linalg.eigvalsh(choi))>-TOL
    assert np.max(abs(vec(np.eye(N))@s-vec(np.eye(N))))<TOL

def test_ensemble_fidelity_linearity_and_mc_error():
    r=ensemble(noise=Noise(phase_rms_269_rad=.2),samples=32)
    m=r["metrics"]
    a=r["shot_fidelities"]
    assert m["average_x_fidelity"]==pytest.approx(np.mean(a),abs=1e-12)
    assert m["mc_standard_error"]==pytest.approx(np.std(a,ddof=1)/np.sqrt(len(a)))
    assert m["average_x_fidelity"]<=m["average_logical_survival"]+TOL

def test_matrix_exponential_grid_consistency():
    p=Parameters()
    s=Shot(1.1,.95,.1,.2,12)
    a=shot_channel(p,s,steps=100)
    b=shot_channel(p,s,steps=400)
    assert np.allclose(a,b,atol=TOL,rtol=0)

def test_outputs(tmp_path):
    r=run(tmp_path,samples=8,seed=1)
    assert len(r["scenarios"])==9
    assert json.loads((tmp_path/"laser_noise_summary.json").read_text())==r
    with (tmp_path/"laser_noise_sweep.csv").open() as f:
        assert len(list(csv.DictReader(f)))==9
