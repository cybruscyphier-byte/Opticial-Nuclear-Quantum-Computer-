import csv
import json
import math
from dataclasses import replace
import numpy as np
import pytest
from scipy.stats import poisson

from th229_qccd.exp014_branching import G,E,M,LOSS,N,ket,projector,vec,unvec,transition
from th229_qccd.exp015_laser_noise import ensemble
from th229_qccd.exp016_spam import (Reset,Readout,reset_target,reset_channel,initialize,means,
    count_assignment,optimal_threshold,assignment_matrix,readout_probabilities,
    detector_metrics,experiment,run)

TOL=5e-7

@pytest.mark.parametrize("kw",[{"rate_s":-1},{"duration_s":float("inf")},
    {"residual_isomer":-1},{"residual_outside":float("nan")},
    {"residual_isomer":.9,"residual_outside":.2}])
def test_invalid_reset(kw):
    with pytest.raises(ValueError): Reset(**kw)

@pytest.mark.parametrize("kw",[{"duration_s":-1},{"bright_rate_s":0},{"dark_rate_s":-2},
    {"outside_rate_s":float("nan")},{"intermediate_rate_s":float("inf")},
    {"map_g_to_dark":.6},{"map_m_to_bright":-.1}])
def test_invalid_readout(kw):
    with pytest.raises(ValueError): Readout(**kw)

def test_reset_target():
    p=Reset()
    assert np.diag(reset_target(p)).real==pytest.approx([.995,0,.002,.003])
    assert np.trace(reset_target(p))==pytest.approx(1)

def test_reset_zero_time_identity():
    assert np.array_equal(reset_channel(Reset(duration_s=0)),np.eye(16))
    assert np.array_equal(initialize(Reset(rate_s=0)),projector(ket(M)))

def test_reset_analytic_initial_m():
    p=Reset()
    out=initialize(p)
    s=math.exp(-p.rate_s*p.duration_s)
    assert out[G,G].real==pytest.approx((1-s)*.995)
    assert out[M,M].real==pytest.approx(s+(1-s)*.002)
    assert out[LOSS,LOSS].real==pytest.approx((1-s)*.003)

def test_reset_improves_with_time():
    assert initialize(Reset(duration_s=.01))[G,G]>initialize(Reset(duration_s=.001))[G,G]

def test_outside_cannot_be_recovered_by_reset():
    assert np.allclose(initialize(Reset(),projector(ket(LOSS))),projector(ket(LOSS)))

def test_reset_channel_cptp():
    s=reset_channel()
    choi=np.block([[unvec(s@vec(transition(i,j))) for j in range(N)] for i in range(N)])
    assert np.min(np.linalg.eigvalsh(choi))>-1e-12
    assert np.max(abs(vec(np.eye(N))@s-vec(np.eye(N))))<1e-12

def test_reset_preserves_trace_for_superposition():
    rho=projector((ket(G)+1j*ket(M))/np.sqrt(2))
    out=initialize(Reset(),rho)
    assert np.trace(out)==pytest.approx(1)
    assert abs(out[G,M])==pytest.approx(.5*math.exp(-5))

def test_poisson_mean_rate_time():
    assert means(Readout())==pytest.approx([20,2,.2,.2])

def test_zero_count_is_dark():
    assert count_assignment(0,0,1)==pytest.approx([0,1,0])

def test_threshold_probs_match_poisson():
    r=count_assignment(5,2,5)
    assert r[0]==pytest.approx(poisson.sf(4,5))
    assert r[1]==pytest.approx(poisson.cdf(2,5))
    assert sum(r)==pytest.approx(1)
    assert r[2]>0

@pytest.mark.parametrize("args",[(-1,0,1),(1,-1,2),(1,2,2),(1,1,1.5)])
def test_invalid_count_arguments(args):
    with pytest.raises(ValueError): count_assignment(*args)

@pytest.mark.parametrize("p",[Readout(),Readout(duration_s=.0005),Readout(duration_s=.005),
    Readout(dark_rate_s=0)])
def test_threshold_maximizes_balanced_correct(p):
    k=optimal_threshold(p)
    f=detector_metrics(p,k)["balanced_correct_unconditional"]
    assert f>=max(detector_metrics(p,i)["balanced_correct_unconditional"]
                  for i in range(1,100))-1e-12

def test_zero_duration_no_readout_information():
    p=Readout(duration_s=0)
    assert detector_metrics(p)["balanced_correct_unconditional"]==pytest.approx(.5)

def test_mapping_error_floor():
    p=Readout(duration_s=.1,map_g_to_dark=.02,map_m_to_bright=.03)
    assert detector_metrics(p)["balanced_correct_unconditional"]==pytest.approx(.975,abs=1e-8)

def test_assignment_matrix_valid_and_no_free_heralding():
    a=assignment_matrix()
    assert a.shape==(4,3)
    assert np.all(a>=0)
    assert np.allclose(a.sum(axis=1),1)
    assert a[LOSS,1]>.99
    assert detector_metrics()["outside_false_accept"]==pytest.approx(1)

def test_reject_gap_changes_acceptance():
    a=detector_metrics()
    b=detector_metrics(reject_gap=3)
    assert b["balanced_reject"]>0
    assert b["balanced_correct_unconditional"]<=a["balanced_correct_unconditional"]
    assert b["balanced_correct_given_accepted"]>=b["balanced_correct_unconditional"]
    assert b["balanced_correct_unconditional"]+b["balanced_wrong"]+b["balanced_reject"]==pytest.approx(1)

@pytest.mark.parametrize("rho",[np.eye(2),np.zeros((4,4)),np.diag([1.2,0,-.2,0])])
def test_bad_density_rejected(rho):
    with pytest.raises(ValueError): readout_probabilities(rho)

def test_readout_is_diagonal_povm():
    a=readout_probabilities(projector((ket(G)+ket(M))/np.sqrt(2)))
    b=readout_probabilities((projector(ket(G))+projector(ket(M)))/2)
    assert np.allclose(a,b)

def test_ideal_reset_x_and_detector():
    x=transition(M,G)+transition(G,M)+transition(E,E)+transition(LOSS,LOSS)
    gate=np.kron(x.conj(),x)
    r=experiment(Reset(rate_s=1e6,duration_s=.01,residual_isomer=0,residual_outside=0),
                 Readout(duration_s=.01,dark_rate_s=0,map_g_to_dark=0,map_m_to_bright=0),gate)
    assert r["states"]["0"]["preparation_fidelity"]==pytest.approx(1)
    assert r["states"]["1"]["preparation_fidelity"]==pytest.approx(1)
    assert r["balanced_true_and_reported_correct"]==pytest.approx(1)

def test_gate_integration_and_leakage_mislabel():
    r=experiment(gate=ensemble(samples=2)["channel"])
    for label,v in r["states"].items():
        assert sum(v["reports"])==pytest.approx(1,abs=TOL)
        assert v["reported_correct"]>=v["true_and_reported_correct"]
    assert r["states"]["1"]["leakage_mislabeled_as_correct"]>.01
    assert r["balanced_reported_correct"]>r["balanced_true_and_reported_correct"]

def test_gate_shape_validation():
    with pytest.raises(ValueError): experiment(gate=np.eye(2))

def test_outputs(tmp_path):
    r=run(tmp_path)
    assert len(r["scenarios"])==8
    assert json.loads((tmp_path/"spam_summary.json").read_text())==r
    with (tmp_path/"spam_sweep.csv").open() as f:
        assert len(list(csv.DictReader(f)))==8
