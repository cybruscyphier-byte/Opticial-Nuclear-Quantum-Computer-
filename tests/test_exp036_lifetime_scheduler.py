from dataclasses import replace
import json
import numpy as np
import pytest
from th229_qccd.exp034_flag_ancilla import FlagCircuit,NS
from th229_qccd.exp035_circuit_temporal import D,transition_matrices,initial_prior
from th229_qccd.exp036_lifetime_scheduler import (
    Schedule,POLICIES,ACTIONS,SPECIES,source_prior,make_actions,expected_next,choose_next,simulate,run)

IDEAL=FlagCircuit(p_prep=0,p_single=0,p_two=0,p_readout=0,flag_readout_error=0,
    nuclear_decay_s_inv=0,pure_dephasing_s_inv=0,control_loss_s_inv=0,storage_loss_s_inv=0)

@pytest.fixture(scope="module")
def nominal():
    return make_actions(Schedule())

@pytest.fixture(scope="module")
def ideal():
    return make_actions(Schedule(IDEAL))

def test_species():
    assert SPECIES=="229Th3+"

def test_clean_source():
    p,x=source_prior()
    assert p==pytest.approx(initial_prior())
    assert x["source_success_probability"]==1

def test_handoff_source_independent_prior_and_loss():
    p,r=source_prior({"pauli":(1,0,0,0),"distribution":[.2,0,0,0,0,.8],"erasure_probability":.1,"depth":2})
    assert p==pytest.approx(initial_prior())
    assert r["precommit_ready_probability"]==pytest.approx(.8)
    assert r["source_success_probability"]==pytest.approx(.8*.9**5)

def test_uniform_handoff():
    p,r=source_prior({"pauli":(.25,)*4,"distribution":[0,0,0,0,0,1],"erasure_probability":0})
    assert p==pytest.approx(np.full(D,1/D))

@pytest.mark.parametrize("w",[(.8,.1,.2,.1),(-1,1,1,0),(1,0,0,float("nan"))])
def test_invalid_handoff_pauli(w):
    with pytest.raises(ValueError):source_prior({"pauli":w,"distribution":[1],"erasure_probability":0})

@pytest.mark.parametrize("d",[[],[.1,.2],[-.1,1.1],[float("nan")]])
def test_invalid_handoff_distribution(d):
    with pytest.raises(ValueError):source_prior({"pauli":(1,0,0,0),"distribution":d,"erasure_probability":0})

@pytest.mark.parametrize("name",ACTIONS)
def test_action_forecast_matches_explicit_sum(nominal,name):
    a=nominal[name]
    p=np.random.default_rng(1).dirichlet(np.ones(D),size=3)
    expected=np.array([sum(max(q@m) for m in a["matrices"].reshape(-1,D,D)) for q in p])
    assert expected_next(p,a)==pytest.approx(expected)
    assert np.all(expected<=1+1e-12)

@pytest.mark.parametrize("name",ACTIONS)
def test_ideal_action_forecast(ideal,name):
    assert expected_next(initial_prior(),ideal[name])[0]==pytest.approx(1)

def test_ideal_no_increase_stops(ideal):
    assert choose_next(initial_prior(),[.1],Schedule(IDEAL),ideal,"lifetime_mixed")[0]==-1

def test_nominal_lifetime_stops_from_high_confidence(nominal):
    p=initial_prior()
    assert choose_next(p,[0.],Schedule(),nominal,"lifetime_mixed")[0]==-1

def test_mixed_action_uses_observable_expected_value():
    # Synthetic matrices reveal a hidden class perfectly (or not).
    # Check action choice without consulting any simulated true hidden state.
    f=np.zeros((D,D*2));f[0,0]=1;f[1,D+1]=1
    g=np.eye(D)
    a={"bare":{"forecast":f,"records":2,"exposure":{"elapsed_s":.1,"assumed_survival_probability":.9}},
       "flag":{"forecast":g,"records":1,"exposure":{"elapsed_s":.1,"assumed_survival_probability":1}}}
    p=np.zeros(D);p[:2]=.5
    assert choose_next(p,[0.],Schedule(),a,"lifetime_mixed")[0]==0
    assert choose_next(p,[0.],Schedule(),a,"lifetime_same")[0]==-1

def test_time_boundary(nominal):
    t=nominal["flag"]["exposure"]["elapsed_s"]
    c=Schedule(time_budget_s=t)
    assert choose_next(initial_prior(),[0.],c,nominal,"fixed_max")[0]==1
    assert choose_next(initial_prior(),[.001],c,nominal,"fixed_max")[0]==-1

@pytest.mark.parametrize("policy",POLICIES)
def test_ideal_perfect_state(policy,ideal):
    c=Schedule(IDEAL,max_rounds=2)
    r=simulate(c,policy,100,10,ideal)
    assert r["unconditional_strict_success"]==1
    assert r["unconditional_average_fidelity"]==1
    expected=0 if policy=="no_extract" else 2 if policy=="fixed_max" else 1
    assert r["mean_planned_rounds"]==expected

def test_fixed_rounds_lifetime(nominal):
    c=Schedule(max_rounds=3)
    r=simulate(c,"fixed_max",100,1,nominal)
    s=nominal["flag"]["exposure"]["assumed_survival_probability"]
    t=nominal["flag"]["exposure"]["elapsed_s"]
    assert r["success_probability"]==pytest.approx(s**3)
    assert r["mean_attempted_qec_seconds_per_source_attempt"]==pytest.approx(t*(1+s+s*s))
    assert r["mean_planned_qec_seconds"]==pytest.approx(3*t)

def test_mandatory_action_unaffordable(nominal):
    r=simulate(Schedule(time_budget_s=.001),"fixed_max",50,1,nominal)
    assert r["mean_planned_rounds"]==0

def test_handoff_zero_availability(ideal):
    h={"pauli":(1,0,0,0),"distribution":[1],"erasure_probability":0}
    r=simulate(Schedule(IDEAL,max_rounds=2),"fixed_max",50,1,ideal,h)
    assert r["success_probability"]==0
    assert r["unconditional_average_fidelity"]==0
    assert r["average_fidelity_given_survival"] is None
    assert r["mean_attempted_qec_seconds_per_source_attempt"]==0

def test_adaptive_nominal_avoids_loss(nominal):
    cfg=Schedule()
    r=simulate(cfg,"lifetime_mixed",2000,1,nominal)
    f=simulate(cfg,"fixed_max",2000,1,nominal)
    assert r["mean_planned_rounds"]<f["mean_planned_rounds"]
    assert r["unconditional_strict_success"]>f["unconditional_strict_success"]

def test_reproducibility(nominal):
    assert simulate(Schedule(),"lifetime_mixed",100,1,nominal)==simulate(Schedule(),"lifetime_mixed",100,1,nominal)

@pytest.mark.parametrize("kwargs",[{"circuit":None},{"max_rounds":0},{"max_rounds":True},{"max_rounds":1.1},{"time_budget_s":0},{"time_budget_s":float("inf")},{"confidence_target":1.1},{"first_action":"bad"},{"handoff_depth":-1}])
def test_invalid_schedule(kwargs):
    with pytest.raises(ValueError):Schedule(**kwargs)

def test_invalid_policy(nominal):
    with pytest.raises(ValueError):simulate(Schedule(),"oracle",10,1,nominal)

def test_output_files(tmp_path):
    s=run(tmp_path,100,1)
    assert s["species"]=="229Th3+"
    assert len(s["cases"])==6
    assert {p.name for p in tmp_path.iterdir()}=={"scheduler_comparison.csv","lifetime_scheduler_summary.json"}
    assert json.loads((tmp_path/"lifetime_scheduler_summary.json").read_text())["species"]==SPECIES
