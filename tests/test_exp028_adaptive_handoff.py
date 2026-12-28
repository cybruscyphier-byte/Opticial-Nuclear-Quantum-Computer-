from dataclasses import replace
import json
import math

import numpy as np
import pytest

from th229_qccd.exp024_receiver import Link,Transfer
from th229_qccd.exp025_teleportation import Protocol,Memory,memory_factors
from th229_qccd.exp026_resource_bank import Bank,Resource
from th229_qccd.exp027_register_handoff import Register,local_coefficients,ghz_metrics,register_process_fidelity
from th229_qccd.exp028_adaptive_handoff import (
    Schedule,SchedulerModel,binomial_probabilities,scaled_memory,
    launch_count,forecast,decision,take_ages,trial,replicate,run,
)


@pytest.mark.parametrize("field",["latency_penalty_per_s","assumed_memory_rate_scale","forecast_herald_scale"])
@pytest.mark.parametrize("bad",[-1,np.inf,np.nan])
def test_invalid_nonnegative(field,bad):
    with pytest.raises(ValueError):Schedule(**{field:bad})


@pytest.mark.parametrize("bad",[-.1,1.1,np.nan,np.inf])
def test_invalid_target(bad):
    with pytest.raises(ValueError):Schedule(target_fidelity=bad)


def test_invalid_strategy():
    with pytest.raises(ValueError):Schedule(strategy="unknown")


def test_invalid_objective():
    with pytest.raises(ValueError):Schedule(objective="unknown")


def test_invalid_refresh():
    with pytest.raises(ValueError):Schedule(allow_refresh=1)


def test_requires_atomic():
    with pytest.raises(ValueError):Schedule(register=Register(mode="streaming"))


def test_wrong_register():
    with pytest.raises(ValueError):Schedule(register=None)


@pytest.mark.parametrize("n",[0,1,4,32])
@pytest.mark.parametrize("p",[0.,.01,.5,.99,1.])
def test_binomial_weights(n,p):
    w=binomial_probabilities(n,p)
    assert len(w)==n+1
    assert sum(w)==pytest.approx(1.)
    assert np.dot(np.arange(n+1),w)==pytest.approx(n*p)


def test_scale_memory():
    m=scaled_memory(Memory(.1,.2),.5)
    assert m.relaxation_s_inv==pytest.approx(.05)
    assert m.pure_dephasing_s_inv==pytest.approx(.1)


def test_forecast_clipped_probability():
    m=SchedulerModel(Schedule(forecast_herald_scale=100))
    assert m.forecast_p==1.
    assert m.actual.herald<1


def ideal():
    p=replace(Protocol(),true_herald_efficiency=1.,false_herald_probability=0.,
        data_memory=Memory(0,0),resource_memory=Memory(0,0),local_depolarizing_probability=0.,
        x_bit_error=0.,z_bit_error=0.,postcommit_erasure=0.)
    reg=Register(bank=Bank(protocol=p,capacity=4,workers=4,commit_workers=4,warmup_slots=1,requests=1))
    return Schedule(register=reg)


def perfect_link():
    return {"gram":np.ones((2,2),complex),"metrics":{"attempt_rate_upper_bound_hz":25.}}


def test_predictor_matches_ideal():
    m=SchedulerModel(ideal(),perfect_link())
    r=m.estimate([0]*4,0)
    assert r["conditional_fidelity"]==pytest.approx(1.)
    assert r["full_probability"]==pytest.approx(1.)
    assert r["score"]==pytest.approx(1.)


def test_predicted_mixture_matches_explicit_hidden_branch_sum():
    m=SchedulerModel(Schedule())
    p=m.prior.config.protocol
    pre=memory_factors(p.data_memory,p.commit_s)
    # Explicit 16 branches of the true/false mixture, conditional on all valid.
    t=m.t/(m.t+m.f)
    a=local_coefficients(m.prior.weights(0),pre)
    b=local_coefficients(np.full(4,.25),pre)
    expected=0.
    for mask in range(16):
        k=mask.bit_count()
        coeff=[a if mask&(1<<i) else b for i in range(4)]
        expected+=t**k*(1-t)**(4-k)*ghz_metrics(coeff)["ghz_fidelity"]
    assert m.estimate([0]*4,0)["conditional_fidelity"]==pytest.approx(expected)


def test_process_objective():
    m=SchedulerModel(Schedule(objective="process"))
    r=m.estimate([0,1,2,3],1)
    pre=memory_factors(m.prior.config.protocol.data_memory,m.slot_s+m.prior.config.protocol.commit_s)
    cs=[local_coefficients(m.estimated_weights(a),pre) for a in range(4)]
    assert r["conditional_fidelity"]==pytest.approx(register_process_fidelity(cs)["entanglement_fidelity"])


def test_aging_and_wait_affect_estimate():
    m=SchedulerModel()
    assert m.estimate([5]*4,0)["score"]<m.estimate([0]*4,0)["score"]
    assert m.estimate([0]*4,5)["score"]<m.estimate([0]*4,0)["score"]


def test_subset_choice():
    m=SchedulerModel()
    ages=[0,1,2,3,4,5,6,7]
    assert m.candidate(ages,0,"fifo")["ages"]==(4,5,6,7)
    assert m.candidate(ages,0,"freshest")["ages"]==(0,1,2,3)
    assert m.candidate(ages,0,"predictive")["score"]>=m.candidate(ages,0,"freshest")["score"]-1e-12


def test_target_infeasible():
    m=SchedulerModel(Schedule(target_fidelity=1.))
    assert m.candidate([0]*4,0) is None


def test_insufficient_candidate():
    assert SchedulerModel().candidate([0,1],0) is None


def test_launch_capacity_and_on_demand():
    b=Bank(capacity=5,workers=9)
    assert launch_count(b,3,4)==2
    b=replace(b,replenish="on_demand")
    assert launch_count(b,0,4,False)==0
    assert launch_count(b,3,4)==1


def test_forecast_perfect_births():
    m=SchedulerModel(ideal(),perfect_link())
    f=forecast(m,[],0,0)
    assert f["launches"]==4
    assert f["ready_probability"]==pytest.approx(1.)
    assert f["expected_score"]==pytest.approx(1.)


def test_forecast_binomial_independent():
    m=SchedulerModel()
    f=forecast(m,[],0,0)
    p=m.forecast_p
    assert f["ready_probability"]==pytest.approx(p**4)
    assert f["expected_score"]==pytest.approx(p**4*m.estimate([0]*4,1)["score"])


def test_forecast_invalid_eviction():
    with pytest.raises(ValueError):forecast(SchedulerModel(),[0],0,2)


def test_prediction_no_future_oracle():
    m=SchedulerModel(ideal(),perfect_link())
    assert decision(m,[0]*4,0)["action"]=="commit"
    assert decision(m,[],0)["action"]=="wait"


def test_deadline_never_waits():
    m=SchedulerModel()
    last=m.reg.bank.deadline_slots
    assert decision(m,[],last)["action"]=="timeout"
    assert decision(m,[0]*4,last)["action"]=="commit"


def test_high_latency_penalty_commits():
    m=SchedulerModel(Schedule(latency_penalty_per_s=1000.))
    assert decision(m,[8]*4,0)["action"]=="commit"


def test_refresh_can_free_full_stale_bank():
    m=SchedulerModel(Schedule(target_fidelity=.9))
    ages=[8]*8
    r=decision(m,ages,0)
    assert r["action"]=="wait"
    assert r["evict"]>0


def test_no_refresh():
    m=SchedulerModel(Schedule(target_fidelity=.9,allow_refresh=False))
    assert decision(m,[8]*8,0)["evict"]==0


def test_selection_non_oracular():
    a=[Resource(2,True),Resource(1,False),Resource(2,False)]
    b=[Resource(2,False),Resource(1,True),Resource(2,True)]
    assert [x.born for x in take_ages(a.copy(),3,[1,2])]==[x.born for x in take_ages(b.copy(),3,[1,2])]


def test_take_unavailable_age():
    with pytest.raises(RuntimeError):take_ages([],0,[0])


def test_perfect_trial():
    r=trial(ideal(),link_result=perfect_link(),trace=True)
    assert r["outcome"]=="full_delivery"
    assert r["committed_qubits"]==4
    assert r["ghz_fidelity"]==pytest.approx(1.)
    assert r["wait_s"]==0


def test_precommit_timeout_preserves_source():
    c=ideal();reg=replace(c.register,bank=replace(c.register.bank,capacity=2))
    r=trial(replace(c,register=reg),link_result=perfect_link())
    assert r["outcome"]=="precommit_timeout"
    assert r["committed_qubits"]==0
    assert r["timeout_source_ghz_fidelity"]==pytest.approx(1.)


def test_postcommit_erasure_consumes_qubits():
    c=ideal();b=c.register.bank
    # All erasures imply zero predicted utility, so use a deterministic flag
    # case at high but nonunit loss to verify no retries on actual failure.
    c=replace(c,register=replace(c.register,bank=replace(b,protocol=replace(b.protocol,postcommit_erasure=.99))))
    r=trial(c,seed=1,link_result=perfect_link())
    assert r["outcome"]=="postcommit_failure"
    assert r["committed_qubits"]==4
    assert r["flagged_qubits"]>0
    assert r["unconditional_destination_ghz_fidelity"]==0.


def test_no_possible_delivery_never_commits():
    c=ideal();b=c.register.bank
    c=replace(c,register=replace(c.register,bank=replace(b,protocol=replace(b.protocol,postcommit_erasure=1))))
    r=trial(c,link_result=perfect_link())
    assert r["outcome"]=="precommit_timeout"


def test_false_heralds_not_certified_by_target():
    c=ideal();b=c.register.bank
    p=replace(b.protocol,false_herald_probability=1,false_resource_output_fraction=1)
    c=replace(c,register=replace(c.register,bank=replace(b,protocol=p,minimum_quality=0)))
    fake={"gram":np.zeros((2,2),complex),"metrics":{"attempt_rate_upper_bound_hz":25.}}
    r=trial(c,link_result=fake)
    assert r["outcome"]=="full_delivery"
    assert r["false_delivered_qubits"]==4
    assert r["ghz_fidelity"]==pytest.approx(1/16)


@pytest.mark.parametrize("strategy",["fifo","freshest","threshold","predictive"])
@pytest.mark.parametrize("seed",[1,28,100])
def test_resource_conservation_and_unique_commit(strategy,seed):
    c=Schedule(strategy=strategy);r=trial(c,seed,trace=True)
    assert r["committed_qubits"] in (0,c.register.qubits)
    assert r["committed_qubits"]==r["true_delivered_qubits"]+r["false_delivered_qubits"]+r["flagged_qubits"]
    assert r["true_heralds"]+r["false_heralds"]==r["committed_qubits"]+r["expired"]+r["quality_discarded"]+r["refresh_discarded"]+r["end_stock"]
    assert max(t["ready_next_slot"] for t in r["trace"])<=c.register.bank.capacity


def test_miscalibration_changes_prediction_not_actual_memory():
    nominal=SchedulerModel();optimistic=SchedulerModel(Schedule(assumed_memory_rate_scale=.2))
    assert optimistic.estimate([5]*4,5)["score"]>nominal.estimate([5]*4,5)["score"]
    assert optimistic.actual_coefficients(5,5,True)==pytest.approx(nominal.actual_coefficients(5,5,True))


def test_reproducibility():
    assert trial(seed=28,trace=True)==trial(seed=28,trace=True)


def test_model_mismatch():
    with pytest.raises(ValueError):trial(Schedule(strategy="fifo"),model=SchedulerModel())


def test_replicate_stats():
    r=replicate(runs=5)
    assert r["full_delivery_fraction"]+r["precommit_timeout_fraction"]+r["postcommit_failure_fraction"]==pytest.approx(1.)
    assert r["full_delivery_wilson95_low"]<=r["full_delivery_fraction"]<=r["full_delivery_wilson95_high"]
    assert r["mean_unconditional_destination_ghz_fidelity"]==pytest.approx(r["full_delivery_fraction"]*r["mean_ghz_fidelity"])


@pytest.mark.parametrize("bad",[0,-1,1.5,True])
def test_bad_runs(bad):
    with pytest.raises(ValueError):replicate(runs=bad)


def test_output_files(tmp_path):
    r=run(tmp_path,runs=1)
    assert len(r["cases"])==14
    assert len(r["size_sweep"])==15
    assert len(r["target_sweep"])==6
    assert set(p.name for p in tmp_path.iterdir())=={"adaptive_summary.json","adaptive_cases.csv","adaptive_size_sweep.csv","adaptive_target_sweep.csv","nominal_trials.csv","nominal_timeline.csv"}
    assert json.loads((tmp_path/"adaptive_summary.json").read_text())["runs_per_case"]==1
