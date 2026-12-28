from dataclasses import replace
import json
import math

import numpy as np
import pytest

from th229_qccd.exp024_receiver import Link, Transfer
from th229_qccd.exp025_teleportation import (
    I,X,Z,PHI,BELLS,BELL_PROJECTORS,Memory,Protocol, memory_factors,
    idle_channel,local_idle,resource_from_gram,bell_weights,pauli_weights,
    teleport_channel,teleport_explicit,choi,fidelity,herald_rates,
    retry_statistics,conditional_wait_factor,evaluate,run,
)


@pytest.mark.parametrize("field",["true_herald_efficiency","false_herald_probability",
    "false_resource_output_fraction","local_depolarizing_probability","x_bit_error",
    "z_bit_error","postcommit_erasure"])
@pytest.mark.parametrize("value",[-.1,1.1,np.nan,np.inf])
def test_invalid_probability(field,value):
    with pytest.raises(ValueError): Protocol(**{field:value})


@pytest.mark.parametrize("value",[0,-1,1.5,True])
def test_attempts_invalid(value):
    with pytest.raises(ValueError): Protocol(max_attempts=value)


@pytest.mark.parametrize("field",["attempt_overhead_s","commit_s","resource_hold_s"])
@pytest.mark.parametrize("value",[-1,np.inf,np.nan])
def test_invalid_time(field,value):
    with pytest.raises(ValueError): Protocol(**{field:value})


@pytest.mark.parametrize("field",["relaxation_s_inv","pure_dephasing_s_inv"])
@pytest.mark.parametrize("value",[-1,np.inf,np.nan])
def test_invalid_memory_rate(field,value):
    with pytest.raises(ValueError): Memory(**{field:value})


def test_wrong_link():
    with pytest.raises(ValueError): Protocol(link=None)


@pytest.mark.parametrize("field",["data_memory","resource_memory"])
def test_wrong_memory(field):
    with pytest.raises(ValueError): Protocol(**{field:None})


def test_bell_orthonormal():
    assert np.stack(BELLS)@np.stack(BELLS).conj().T==pytest.approx(np.eye(4))


def test_memory_physical():
    mem=Memory(.4,.2);b,c=memory_factors(mem,2.)
    j=choi(lambda x:idle_channel(x,b,c))
    assert np.trace(j)==pytest.approx(1.)
    assert np.linalg.eigvalsh(j).min()>-1e-12
    assert b==pytest.approx(math.exp(-.8))
    assert c==pytest.approx(math.exp(-.8))


def test_memory_ground_stable():
    assert idle_channel(np.diag([1,0]),.2,.3)==pytest.approx(np.diag([1,0]))


def test_memory_excited_relaxes():
    assert idle_channel(np.diag([0,1]),.2,.3)==pytest.approx(np.diag([.8,.2]))


def test_nonphysical_factors():
    with pytest.raises(ValueError): idle_channel(I,.1,.8)


def test_two_local_idles_preserve_trace():
    r=local_idle(local_idle(BELL_PROJECTORS[0],.9,.8,0),.7,.6,1)
    assert np.trace(r)==pytest.approx(1.)
    assert np.linalg.eigvalsh(r).min()>=-1e-12


def test_resource_from_gram():
    r=resource_from_gram(np.ones((2,2))*.3)
    assert np.trace(r)==pytest.approx(.3)
    assert r/.3==pytest.approx(BELL_PROJECTORS[0])


@pytest.mark.parametrize("g",[np.eye(3),np.array([[1,2],[2,1]]),np.eye(2)*2,np.array([[1,1j],[1j,1]])])
def test_bad_gram(g):
    with pytest.raises(ValueError): resource_from_gram(g)


@pytest.mark.parametrize("i",range(4))
def test_bell_resource_weights(i):
    assert bell_weights(BELL_PROJECTORS[i])==pytest.approx(np.eye(4)[i])


@pytest.mark.parametrize("rho",[np.diag([1.,0.]),np.diag([0.,1.]),np.ones((2,2))/2,np.array([[.5,-.5j],[.5j,.5]])])
@pytest.mark.parametrize("i",range(4))
def test_explicit_three_qubit_matches_pauli_channel(rho,i):
    assert teleport_explicit(rho,BELL_PROJECTORS[i])==pytest.approx(teleport_channel(rho,np.eye(4)[i]))


@pytest.mark.parametrize("xb,zb",[(0,0),(1,0),(0,1),(1,1)])
def test_classical_bit_errors(xb,zb):
    rho=np.array([[.7,.1+.2j],[.1-.2j,.3]])
    # Non-Bell-diagonal resource tests the Bell twirl, not just pure Bell states.
    r=local_idle(BELL_PROJECTORS[0],.7,.6,1)
    w=pauli_weights(bell_weights(r),xb,zb)
    assert teleport_explicit(rho,r,xb,zb)==pytest.approx(teleport_channel(rho,w))


def test_depolarization_convention():
    assert pauli_weights([1,0,0,0],depolarize=1)==pytest.approx([.25]*4)


def test_pure_identity_fidelity():
    assert fidelity(lambda x:x)["average_fidelity"]==pytest.approx(1.)


def test_fully_mixed_fidelity():
    assert fidelity(lambda x:np.trace(x)*I/2)["average_fidelity"]==pytest.approx(.5)


def test_herald_rates():
    assert herald_rates(.2,.9,.01)==pytest.approx((.18,.008,.188))


@pytest.mark.parametrize("h",[0.,1e-14,.01,.2,.99,1.])
@pytest.mark.parametrize("n",[1,10,100])
def test_retry_stats_independent_sum(h,n):
    s=retry_statistics(h,n)
    q=1-h
    expected=sum(q**k for k in range(n))
    assert s["expected_attempts"]==pytest.approx(expected,rel=1e-10)
    assert s["commit_probability"]+s["timeout_probability"]==pytest.approx(1.)


@pytest.mark.parametrize("h",[.01,.2,.99,1.])
@pytest.mark.parametrize("rate",[0.,.1,10.])
def test_wait_factor_against_explicit_geometric(h,rate):
    n=10;dt=.05;extra=.01
    w=np.array([h*(1-h)**k for k in range(n)])
    exact=np.dot(w,np.exp(-rate*(dt*np.arange(1,n+1)+extra)))/w.sum()
    assert conditional_wait_factor(h,n,rate,dt,extra)==pytest.approx(exact)


def test_no_herald_wait_factor_undefined():
    assert conditional_wait_factor(0,10,.1,.05) is None


def ideal_config():
    return replace(Protocol(),true_herald_efficiency=1.,false_herald_probability=0.,
        data_memory=Memory(0,0),resource_memory=Memory(0,0),local_depolarizing_probability=0.,
        x_bit_error=0.,z_bit_error=0.,postcommit_erasure=0.)


def test_ideal_precommit_retries():
    r=evaluate(ideal_config())
    p=r["link_resource_success"]
    assert r["delivery_probability"]==pytest.approx(1-(1-p)**10)
    assert r["conditional_delivery_average_fidelity"]==pytest.approx(1.)
    assert r["conditional_delivery_reference_negativity"]==pytest.approx(.5)
    assert r["timeout_retained_source_average_fidelity"]==pytest.approx(1.)


def test_probability_balance():
    r=evaluate()
    assert r["timeout_probability"]+r["delivery_probability"]+r["postcommit_flagged_failure_probability"]==pytest.approx(1.)
    assert r["true_commit_probability"]+r["false_commit_probability"]==pytest.approx(r["commit_probability"])
    assert r["true_delivery_probability"]+r["false_unflagged_delivery_probability"]==pytest.approx(r["delivery_probability"])


def test_more_precommit_retries_trade_wait_against_delivery():
    a=evaluate(replace(Protocol(),max_attempts=1));b=evaluate()
    assert b["delivery_probability"]>a["delivery_probability"]
    assert b["conditional_delivery_average_fidelity"]<a["conditional_delivery_average_fidelity"]


def test_postcommit_erasure_never_retries():
    a=evaluate();b=evaluate(replace(Protocol(),postcommit_erasure=1.))
    assert b["commit_probability"]==pytest.approx(a["commit_probability"])
    assert b["expected_attempts"]==pytest.approx(a["expected_attempts"])
    assert b["delivery_probability"]==0
    assert b["postcommit_flagged_failure_probability"]==pytest.approx(b["commit_probability"])


def test_no_true_or_false_herald_retains_data():
    l=Link(transmission=0.)
    r=evaluate(replace(Protocol(),link=Transfer(l,l),false_herald_probability=0.))
    assert r["timeout_probability"]==1
    assert r["commit_probability"]==0
    assert r["conditional_delivery_average_fidelity"] is None
    assert r["timeout_retained_source_average_fidelity"]<1


def test_false_herald_alone_cannot_teleport():
    l=Link(transmission=0.)
    r=evaluate(replace(Protocol(),link=Transfer(l,l)))
    assert r["true_delivery_probability"]==0
    assert r["conditional_delivery_average_fidelity"]==pytest.approx(.5)
    assert r["conditional_delivery_reference_negativity"]==pytest.approx(0.)


def test_false_heralds_lower_conditional_fidelity():
    assert evaluate(replace(Protocol(),false_herald_probability=.05))["conditional_delivery_average_fidelity"]<evaluate()["conditional_delivery_average_fidelity"]


def test_false_flagged_late_still_consumes_data():
    r=evaluate(replace(Protocol(),false_resource_output_fraction=0.))
    assert r["false_commit_probability"]>0.
    assert r["false_unflagged_delivery_probability"]==0.
    assert r["postcommit_flagged_failure_probability"]>=r["false_commit_probability"]


def test_data_dephasing_hurts_fidelity_not_attempts():
    a=evaluate();b=evaluate(replace(Protocol(),data_memory=Memory(0,10)))
    assert b["delivery_probability"]==pytest.approx(a["delivery_probability"])
    assert b["conditional_delivery_average_fidelity"]<a["conditional_delivery_average_fidelity"]


def test_resource_hold_counts_time():
    a=evaluate(replace(Protocol(),resource_hold_s=0.));b=evaluate(replace(Protocol(),resource_hold_s=.1))
    assert b["mean_elapsed_s"]-a["mean_elapsed_s"]==pytest.approx(.1*b["commit_probability"])
    assert b["resource_bell_fidelity_after_hold"]<a["resource_bell_fidelity_after_hold"]


def test_distinguishable_residual_ions_break_teleport_entanglement():
    r=evaluate(replace(ideal_config(),link=Transfer(residual_ion_overlap=0.)))
    assert r["conditional_delivery_reference_negativity"]==pytest.approx(0.)
    assert r["conditional_delivery_average_fidelity"]==pytest.approx(2/3)


def test_unconditional_fidelity_includes_timeout():
    r=evaluate()
    assert r["unconditional_destination_fidelity"]==pytest.approx(r["delivery_probability"]*r["conditional_delivery_average_fidelity"])


def test_output_files(tmp_path):
    result=run(tmp_path)
    assert len(result["cases"])==15
    assert len(result["retry_sweep"])==32
    assert set(p.name for p in tmp_path.iterdir())=={"teleportation_summary.json","teleportation_cases.csv","retry_sweep.csv"}
    assert json.loads((tmp_path/"teleportation_summary.json").read_text())["cases"]["no_link_no_false_heralds"]["conditional_delivery_average_fidelity"] is None
