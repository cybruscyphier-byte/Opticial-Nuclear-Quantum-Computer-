from dataclasses import replace
import json

import numpy as np
import pytest

from th229_qccd.exp024_receiver import Link, Transfer
from th229_qccd.exp025_teleportation import (
    Protocol, Memory, fidelity, idle_channel, teleport_channel,
    resource_from_gram, bell_weights, pauli_weights,
)
from th229_qccd.exp026_resource_bank import (
    Bank, Resource, ResourceModel, average_fidelity, eligible,
    select_resource, simulate, replicate, run,
)


@pytest.mark.parametrize("field",["capacity","workers","commit_workers","requests","arrival_interval_slots"])
@pytest.mark.parametrize("bad",[0,-1,1.5,True])
def test_bad_positive_integer(field,bad):
    with pytest.raises(ValueError): Bank(**{field:bad})


@pytest.mark.parametrize("field",["deadline_slots","warmup_slots","max_age_slots"])
@pytest.mark.parametrize("bad",[-1,1.5,True])
def test_bad_nonnegative_integer(field,bad):
    with pytest.raises(ValueError): Bank(**{field:bad})


@pytest.mark.parametrize("bad",[-.1,1.1,float("nan"),float("inf")])
def test_bad_quality(bad):
    with pytest.raises(ValueError): Bank(minimum_quality=bad)


def test_invalid_policy():
    with pytest.raises(ValueError): Bank(policy="other")


def test_invalid_replenish():
    with pytest.raises(ValueError): Bank(replenish="other")


def test_invalid_protocol():
    with pytest.raises(ValueError): Bank(protocol=None)


@pytest.mark.parametrize("w",[[1,0,0,0],[0,1,0,0],[0,0,1,0],[0,0,0,1],[.7,.1,.12,.08],[.25]*4])
@pytest.mark.parametrize("b,c",[(1,1),(.7,.6),(.1,.2)])
def test_fast_fidelity_matches_choi(w,b,c):
    expected=fidelity(lambda x:teleport_channel(idle_channel(x,b,c),w))["average_fidelity"]
    assert average_fidelity(w,b,c)==pytest.approx(expected)


def test_invalid_factors():
    with pytest.raises(ValueError): average_fidelity([1,0,0,0],.1,.8)


def test_invalid_weights():
    with pytest.raises(ValueError): average_fidelity([1,1,0,0])


def test_resource_model_matches_link():
    m=ResourceModel(Bank())
    assert m.p==pytest.approx(.22437392423196498)
    assert m.herald==pytest.approx(.21393085409613474)
    assert m.slot_s==pytest.approx(.055)
    assert np.sum(m.weights(0))==pytest.approx(1.)


def test_age_reduces_nominal_quality():
    m=ResourceModel(Bank())
    assert m.quality(10)<m.quality(0)
    assert m.quality(20)<m.quality(10)


def test_zero_memory_noise_no_age_dependency():
    p=replace(Protocol(),resource_memory=Memory(0,0))
    m=ResourceModel(Bank(protocol=p))
    assert m.weights(20)==pytest.approx(m.weights(0))


def test_false_herald_prior_reduces_quality():
    a=ResourceModel(Bank());b=ResourceModel(Bank(protocol=replace(Protocol(),false_herald_probability=.1)))
    assert b.quality(0)<a.quality(0)


def test_scheduler_is_not_oracular():
    a=[Resource(0,False),Resource(1,True)]
    b=[Resource(0,True),Resource(1,False)]
    for policy in ("fifo","freshest"):
        assert select_resource(a,policy)==select_resource(b,policy)


def test_fifo_freshest_and_ties():
    items=[Resource(5,True),Resource(1,False),Resource(5,False)]
    assert select_resource(items,"fifo")==1
    assert select_resource(items,"freshest")==0


def test_empty_stock_selection_rejected():
    with pytest.raises(ValueError): select_resource([],"fifo")


def test_expiration_boundary_inclusive():
    m=ResourceModel(Bank(max_age_slots=1,minimum_quality=0))
    assert eligible(m,0) and eligible(m,1)
    assert not eligible(m,2)


def test_quality_threshold():
    m=ResourceModel(Bank(minimum_quality=1))
    assert not eligible(m,0)


def test_long_commit_invalid():
    with pytest.raises(ValueError): ResourceModel(Bank(protocol=replace(Protocol(),commit_s=.1)))


def ideal_protocol():
    return replace(Protocol(),true_herald_efficiency=1.,false_herald_probability=0.,
                   resource_memory=Memory(0,0),data_memory=Memory(0,0),
                   local_depolarizing_probability=0.,x_bit_error=0.,z_bit_error=0.,
                   postcommit_erasure=0.)


def perfect_link():
    # Synthetic ideal success Gram used only as deterministic scheduler oracle.
    return {"gram":np.ones((2,2),complex),"metrics":{"attempt_rate_upper_bound_hz":20.}}


def test_perfect_prefilled_bank_all_immediate():
    c=Bank(protocol=ideal_protocol(),requests=10,warmup_slots=2,arrival_interval_slots=1)
    r=simulate(c,link_result=perfect_link(),trace=True)
    m=r["metrics"]
    assert m["true_deliveries"]==10
    assert m["immediate_commits"]==10
    assert m["mean_wait_s"]==0
    assert m["conditional_delivery_fidelity"]==pytest.approx(1.)
    assert all(e["resource_age_s"]>=0 for e in r["events"])


def test_no_same_slot_resource_use():
    c=Bank(protocol=ideal_protocol(),requests=1,capacity=1,workers=1,warmup_slots=0,
           replenish="on_demand",deadline_slots=1)
    r=simulate(c,link_result=perfect_link(),trace=True)
    assert r["metrics"]["true_deliveries"]==1
    assert r["events"][0]["end_slot"]==1
    assert r["events"][0]["waiting_s"]==pytest.approx(r["metrics"]["slot_s"])


def test_deadline_zero_no_prep_cold_start():
    c=Bank(protocol=ideal_protocol(),requests=1,warmup_slots=0,deadline_slots=0,replenish="on_demand")
    r=simulate(c,link_result=perfect_link())["metrics"]
    assert r["timeouts"]==1
    assert r["commits"]==0
    assert r["attempts"]==0


def test_parallel_launch_capacity_reservation():
    c=Bank(protocol=ideal_protocol(),requests=10,capacity=2,workers=10,warmup_slots=3)
    r=simulate(c,link_result=perfect_link(),trace=True)
    assert max(t["launched"] for t in r["timeline"])<=2
    assert max(t["ready_at_next_boundary"] for t in r["timeline"])<=2


@pytest.mark.parametrize("policy",["fifo","freshest"])
@pytest.mark.parametrize("replenish",["proactive","on_demand"])
def test_balance_and_no_duplicate_requests(policy,replenish):
    c=Bank(requests=30,policy=policy,replenish=replenish,max_age_slots=2)
    r=simulate(c,trace=True)
    m=r["metrics"]
    assert m["commits"]+m["timeouts"]==c.requests
    assert m["true_deliveries"]+m["false_deliveries"]+m["postcommit_failures"]==m["commits"]
    assert m["true_heralds"]+m["false_heralds"]==m["commits"]+m["expired"]+m["quality_discarded"]+m["end_stock"]
    assert sorted(x["request"] for x in r["events"])==list(range(c.requests))
    assert all(t["ready_at_next_boundary"]<=c.capacity for t in r["timeline"])
    assert all(t["launched"]<=c.workers for t in r["timeline"])


def test_reproducible_seed():
    c=Bank(requests=10)
    assert simulate(c,15,trace=True)==simulate(c,15,trace=True)


def test_no_heralds_all_timeout():
    l=Link(transmission=0)
    p=replace(Protocol(),link=Transfer(l,l),false_herald_probability=0)
    r=simulate(Bank(protocol=p,requests=5))["metrics"]
    assert r["timeouts"]==5
    assert r["conditional_delivery_fidelity"] is None
    assert r["timeout_source_fidelity"]<1
    assert r["unconditional_destination_fidelity"]==0


def test_false_heralds_are_not_identified_by_scheduler():
    l=Link(transmission=0)
    p=replace(Protocol(),link=Transfer(l,l),false_herald_probability=1,
              false_resource_output_fraction=1,postcommit_erasure=0)
    c=Bank(protocol=p,minimum_quality=.49,requests=5)
    r=simulate(c)["metrics"]
    assert r["false_deliveries"]==5
    assert r["true_deliveries"]==0
    assert r["conditional_delivery_fidelity"]==pytest.approx(.5)


def test_false_quality_filter_blocks_commit_by_prior():
    l=Link(transmission=0)
    p=replace(Protocol(),link=Transfer(l,l),false_herald_probability=1,false_resource_output_fraction=1)
    r=simulate(Bank(protocol=p,minimum_quality=.9,requests=5))["metrics"]
    assert r["false_heralds"]>0
    assert r["quality_discarded"]>0
    assert r["commits"]==0


def test_postcommit_never_retries_request():
    p=replace(ideal_protocol(),postcommit_erasure=1)
    r=simulate(Bank(protocol=p,requests=5),link_result=perfect_link())["metrics"]
    assert r["commits"]==5
    assert r["postcommit_failures"]==5
    assert r["timeouts"]==0
    assert r["true_deliveries"]==0


def test_aggressive_expiration_counts_waste():
    c=Bank(protocol=ideal_protocol(),requests=3,warmup_slots=5,max_age_slots=0,arrival_interval_slots=5)
    r=simulate(c,link_result=perfect_link())["metrics"]
    assert r["expired"]>0


def test_commit_worker_limit():
    # Seeded high-demand run can have backlog; verify per-slot cap.
    c=Bank(requests=50,arrival_interval_slots=1,commit_workers=1,capacity=4,workers=4)
    r=simulate(c)
    slots=[e["end_slot"] for e in r["events"] if e["outcome"]!="timeout"]
    assert len(slots)==len(set(slots))


def test_time_and_rate_account_warmup():
    c=Bank(protocol=ideal_protocol(),requests=2,warmup_slots=5)
    m=simulate(c,link_result=perfect_link())["metrics"]
    assert m["wall_elapsed_s"]-m["workload_elapsed_s"]==pytest.approx(c.warmup_slots*m["slot_s"])
    assert m["delivery_rate_including_warmup_hz"]==pytest.approx(2/m["wall_elapsed_s"])


@pytest.mark.parametrize("bad",[0,-1,1.5,True])
def test_invalid_runs(bad):
    with pytest.raises(ValueError): replicate(Bank(requests=1),bad)


def test_invalid_seed():
    with pytest.raises(ValueError): simulate(Bank(),-1)


def test_replicate_stats():
    r=replicate(Bank(requests=10),3,15)
    vals=[x["delivery_fraction"] for x in r["replicates"]]
    assert r["means"]["delivery_fraction"]==pytest.approx(np.mean(vals))
    assert r["statistics"]["delivery_fraction"]["sd"]==pytest.approx(np.std(vals,ddof=1))
    assert r["statistics"]["delivery_fraction"]["standard_error"]==pytest.approx(np.std(vals,ddof=1)/np.sqrt(3))


def test_single_run_uncertainty_undefined():
    r=replicate(Bank(requests=1),1)
    assert r["statistics"]["delivery_fraction"]["sd"] is None


def test_model_configuration_mismatch():
    c=Bank(requests=1);m=ResourceModel(c)
    with pytest.raises(ValueError): simulate(replace(c,requests=2),model=m)


def test_output_files(tmp_path):
    r=run(tmp_path,runs=1)
    assert len(r["cases"])==16
    assert len(r["capacity_worker_sweep"])==12
    assert set(p.name for p in tmp_path.iterdir())=={"bank_summary.json","bank_cases.csv","capacity_worker_sweep.csv","nominal_requests.csv","nominal_timeline.csv"}
    assert json.loads((tmp_path/"bank_summary.json").read_text())["runs_per_case"]==1
