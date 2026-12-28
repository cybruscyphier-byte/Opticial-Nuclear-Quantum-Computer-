from dataclasses import replace
import json

import numpy as np
import pytest
from scipy.integrate import quad
from th229_qccd.exp024_receiver import Link, Transfer
from th229_qccd.exp025_teleportation import (
    Memory,Protocol,PHI,teleport_channel,idle_channel,fidelity,memory_factors,
)
from th229_qccd.exp026_resource_bank import Bank,Resource
from th229_qccd.exp027_register_handoff import (
    Register,TrialModel,ghz_state,local_coefficients,phase_factor,ghz_metrics,
    register_process_fidelity,dense_channel,choose_resources,trial,replicate,run,
)


@pytest.mark.parametrize("bad",[0,1,-1,1.5,True,33])
def test_invalid_size(bad):
    with pytest.raises(ValueError):Register(qubits=bad)


@pytest.mark.parametrize("bad",[-1,np.inf,np.nan])
def test_invalid_phase_sigma(bad):
    with pytest.raises(ValueError):Register(common_phase_sigma_rad=bad)


def test_invalid_bank():
    with pytest.raises(ValueError):Register(bank=None)


def test_invalid_mode():
    with pytest.raises(ValueError):Register(mode="other")


def test_atomic_parallel_workers_required():
    with pytest.raises(ValueError):Register(bank=Bank(commit_workers=1),qubits=4)


def test_streaming_can_use_one_commit_worker():
    assert Register(mode="streaming",bank=Bank(commit_workers=1)).qubits==4


@pytest.mark.parametrize("n",[2,3,4,8])
def test_ghz_normalized(n):
    v=ghz_state(n)
    assert len(v)==2**n
    assert np.vdot(v,v)==pytest.approx(1.)
    assert np.count_nonzero(v)==2


def test_dense_size_limit():
    with pytest.raises(ValueError):ghz_state(11)


@pytest.mark.parametrize("n",[2,4,8,16,32])
def test_ideal_ghz_and_process(n):
    c=[local_coefficients([1,0,0,0])]*n
    assert ghz_metrics(c)["ghz_fidelity"]==pytest.approx(1.)
    assert ghz_metrics(c)["normalized_ghz_coherence"]==pytest.approx(1.)
    assert register_process_fidelity(c)["average_register_fidelity"]==pytest.approx(1.)


@pytest.mark.parametrize("n",[2,3,4,5])
@pytest.mark.parametrize("sigma",[0.,.1,.7])
def test_ghz_formula_matches_dense(n,sigma):
    cs=[local_coefficients([.7,.1,.15,.05],pre=(.9,.8),post=(.8,.7))]
    cs += [local_coefficients([.92,.01,.03,.04],pre=(.8,.7),post=(.95,.9))]*(n-1)
    v=ghz_state(n)
    r=dense_channel(np.outer(v,v.conj()),cs)
    r[0,-1]*=phase_factor(sigma,n);r[-1,0]*=phase_factor(sigma,n)
    assert ghz_metrics(cs,sigma)["ghz_fidelity"]==pytest.approx(np.vdot(v,r@v).real)
    assert ghz_metrics(cs,sigma)["normalized_ghz_coherence"]==pytest.approx(2*abs(r[0,-1]))
    assert np.trace(r)==pytest.approx(1.)


@pytest.mark.parametrize("n",[2,3,4])
def test_dense_product_channel_random_state(n):
    rng=np.random.default_rng(1);v=rng.normal(size=2**n)+1j*rng.normal(size=2**n);v/=np.linalg.norm(v)
    cs=[local_coefficients([.8,.1,.05,.05],pre=(.9,.8),post=(.8,.7))]*n
    r=dense_channel(np.outer(v,v.conj()),cs)
    assert np.trace(r)==pytest.approx(1.)
    assert np.allclose(r,r.conj().T)
    assert np.linalg.eigvalsh(r).min()>=-1e-12


@pytest.mark.parametrize("n",[2,4,8,32])
def test_independent_reference_entanglement_fidelity(n):
    w=[.8,.1,.04,.06];pre=(.9,.8);post=(.8,.7)
    local=fidelity(lambda x:idle_channel(teleport_channel(idle_channel(x,*pre),w),*post))["entanglement_fidelity"]
    c=[local_coefficients(w,pre,post)]*n
    assert register_process_fidelity(c)["entanglement_fidelity"]==pytest.approx(local**n)


@pytest.mark.parametrize("n",[2,4,8])
@pytest.mark.parametrize("sigma",[.1,.7])
def test_shared_phase_process_integral(n,sigma):
    cs=[local_coefficients([.8,.1,.04,.06],(.9,.8),(.8,.7))]*n
    p00,p01,p10,p11,u,v=cs[0]
    a=(p00+p11)/4;b=u/2
    expected=quad(lambda x:(a+b*np.cos(sigma*x))**n*np.exp(-x*x/2)/np.sqrt(2*np.pi),-12,12,epsabs=1e-12)[0]
    assert register_process_fidelity(cs,sigma)["entanglement_fidelity"]==pytest.approx(expected,abs=1e-10)


def test_phase_quadratic_scaling():
    assert phase_factor(.2,4)==pytest.approx(phase_factor(.2,2)**4)
    assert phase_factor(1e300,32)==0
    assert phase_factor(1e300,0)==1


def test_partial_receiver_phase_count():
    cs=[local_coefficients([1,0,0,0])]*4
    assert ghz_metrics(cs,.2,2)["ghz_fidelity"]==pytest.approx((1+phase_factor(.2,2))/2)
    with pytest.raises(ValueError):ghz_metrics(cs,.2,5)


def test_fully_depolarized_register():
    for n in (2,4,8):
        cs=[local_coefficients([.25]*4)]*n
        assert ghz_metrics(cs)["ghz_fidelity"]==pytest.approx(1/2**n)
        assert register_process_fidelity(cs)["entanglement_fidelity"]==pytest.approx(1/4**n)


def test_full_x_preserves_ghz_not_process():
    cs=[local_coefficients([0,1,0,0])]*4
    assert ghz_metrics(cs)["ghz_fidelity"]==pytest.approx(1.)
    assert register_process_fidelity(cs)["entanglement_fidelity"]==pytest.approx(0.)


def test_selection_no_oracle():
    a=[Resource(0,True),Resource(1,False),Resource(2,False)]
    b=[Resource(0,False),Resource(1,True),Resource(2,True)]
    for policy in ("fifo","freshest"):
        assert [r.born for r in choose_resources(a.copy(),2,policy)]==[r.born for r in choose_resources(b.copy(),2,policy)]


def test_insufficient_reservation_rejected():
    with pytest.raises(ValueError):choose_resources([],1,"fifo")


def ideal():
    p=replace(Protocol(),true_herald_efficiency=1,false_herald_probability=0,
        data_memory=Memory(0,0),resource_memory=Memory(0,0),local_depolarizing_probability=0,
        x_bit_error=0,z_bit_error=0,postcommit_erasure=0)
    return Register(bank=Bank(protocol=p,capacity=4,workers=4,commit_workers=4,warmup_slots=1,requests=1))


def perfect_link():
    return {"gram":np.ones((2,2),complex),"metrics":{"attempt_rate_upper_bound_hz":25.}}


def test_perfect_atomic_all_arrive():
    r=trial(ideal(),link_result=perfect_link(),trace=True)
    assert r["outcome"]=="full_delivery"
    assert r["committed_qubits"]==4
    assert r["ghz_fidelity"]==pytest.approx(1.)
    assert r["first_commit_wait_s"]==0
    assert r["trace"][0]["committed"]==0


def test_insufficient_atomic_bank_never_consumes():
    c=ideal();c=replace(c,bank=replace(c.bank,capacity=2))
    r=trial(c,link_result=perfect_link())
    assert r["outcome"]=="precommit_timeout"
    assert r["committed_qubits"]==0
    assert r["uncommitted_qubits"]==4
    assert r["timeout_retained_source_ghz_fidelity"]==pytest.approx(1.)


def test_streaming_partial_timeout_preserves_distributed_ideal():
    c=ideal();c=replace(c,mode="streaming",bank=replace(c.bank,capacity=2,deadline_slots=0))
    r=trial(c,link_result=perfect_link())
    assert r["outcome"]=="partial_commit_timeout"
    assert r["committed_qubits"]==2
    assert r["delivered_qubits"]==2
    assert r["ghz_fidelity"] is None
    assert r["distributed_ghz_fidelity"]==pytest.approx(1.)
    assert r["unconditional_destination_ghz_fidelity"]==0.


def test_streaming_destination_storage_noise():
    c=ideal();c=replace(c,mode="streaming",bank=replace(c.bank,capacity=2,deadline_slots=2,
                    protocol=replace(c.bank.protocol,data_memory=Memory(0,2.))))
    r=trial(c,link_result=perfect_link())
    assert r["outcome"]=="full_delivery"
    assert r["ghz_fidelity"]<1.
    assert r["request_elapsed_s"]>c.bank.protocol.commit_s


def test_postcommit_failure_no_retry():
    c=ideal();c=replace(c,bank=replace(c.bank,protocol=replace(c.bank.protocol,postcommit_erasure=1)))
    r=trial(c,link_result=perfect_link())
    assert r["outcome"]=="full_commit_no_delivery"
    assert r["committed_qubits"]==4
    assert r["flagged_qubits"]==4
    assert r["attempts"]==4
    assert r["distributed_ghz_fidelity"] is None


def test_false_only_unflagged_is_not_correct_transfer():
    c=ideal();p=replace(c.bank.protocol,false_herald_probability=1,false_resource_output_fraction=1)
    c=replace(c,bank=replace(c.bank,protocol=p,minimum_quality=.49))
    fake={"gram":np.zeros((2,2),complex),"metrics":{"attempt_rate_upper_bound_hz":25.}}
    r=trial(c,link_result=fake)
    assert r["outcome"]=="full_delivery"
    assert r["true_delivered_qubits"]==0
    assert r["false_delivered_qubits"]==4
    assert r["ghz_fidelity"]==pytest.approx(1/16)


@pytest.mark.parametrize("mode",["atomic","streaming"])
@pytest.mark.parametrize("seed",[10,27,100])
def test_balance_and_outcome_invariants(mode,seed):
    c=replace(Register(),mode=mode)
    r=trial(c,seed,trace=True)
    assert r["committed_qubits"]+r["uncommitted_qubits"]==c.qubits
    assert r["delivered_qubits"]+r["flagged_qubits"]==r["committed_qubits"]
    assert r["true_heralds"]+r["false_heralds"]==r["committed_qubits"]+r["expired"]+r["quality_discarded"]+r["end_stock"]
    assert max(x["ready_next_slot"] for x in r["trace"])<=c.bank.capacity
    if mode=="atomic": assert r["committed_qubits"] in (0,c.qubits)


def test_reproducible():
    assert trial(seed=10,trace=True)==trial(seed=10,trace=True)


def test_no_herald_timeout_memory_loss():
    l=Link(transmission=0)
    p=replace(Protocol(),link=Transfer(l,l),false_herald_probability=0)
    c=replace(Register(),bank=replace(Register().bank,protocol=p))
    r=trial(c)
    assert r["outcome"]=="precommit_timeout"
    assert r["timeout_retained_source_ghz_fidelity"]<1


def test_model_mismatch():
    m=TrialModel(Register())
    with pytest.raises(ValueError):trial(replace(Register(),mode="streaming"),model=m)


@pytest.mark.parametrize("bad",[0,-1,1.5,True])
def test_bad_runs(bad):
    with pytest.raises(ValueError):replicate(runs=bad)


def test_invalid_seed():
    with pytest.raises(ValueError):trial(seed=-1)


def test_replicate_wilson_and_counts():
    r=replicate(runs=10)
    assert sum(r["counts"].values())==10
    assert r["full_delivery_wilson95_low"]<=r["full_delivery_fraction"]<=r["full_delivery_wilson95_high"]
    assert r["mean_unconditional_destination_ghz_fidelity"]==pytest.approx(r["full_delivery_fraction"]*r["mean_ghz_fidelity"])


def test_output_files(tmp_path):
    r=run(tmp_path,runs=2)
    assert len(r["cases"])==14
    assert len(r["size_sweep"])==10
    assert set(p.name for p in tmp_path.iterdir())=={"register_summary.json","register_cases.csv","register_size_sweep.csv","nominal_trials.csv","nominal_timeline.csv"}
    assert json.loads((tmp_path/"register_summary.json").read_text())["cases"]["insufficient_bank_4"]["mean_ghz_fidelity"] is None
