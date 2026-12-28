import csv
import json
from dataclasses import replace
import numpy as np
import pytest
from th229_qccd.exp049_integrated_workflows import (
    Configuration, Cooling, DIRECT, SYMPATHETIC, Engine, GROUND,
    cooled, passive_wait, reset_characterization, simulate, aggregate, run,
    analog_model, anneal_model, state_metrics, apply, idle_map, temperature,
    resource_model, SPECIES, ENCODING,
)
from th229_qccd.exp045_reference_comparison import TH

@pytest.mark.parametrize("key,value",[
    ("sites",1),("sites",True),("jobs",0),("jobs",1.5),("mode","bad"),
    ("workers",0),("bank_capacity",1),("reset_attempts",0),
    ("anneal_steps",4),("anneal_steps",0),("network_ticks",-1),
    ("deadline_s",-1),("max_age_s",float("nan")),("ready_nbar",-1),
    ("initial_nbar",float("inf")),("commit_s",-1),("local_transport_s",-1),
    ("local_transport_kick",-1),("analog_s",0),("anneal_s",0),
    ("readout_s",-1),("reset_ready_prob",1.1),("repump_prob",-1),
    ("min_quality",1.01),("interface_success",-1),("interface_depolarization",2),
    ("readout_flip",float("nan")),("network_enabled",1),("interface_enabled",0),
    ("ideal",1),("cooling",None),("environment",None),("reset",None),
])
def test_bad_config(key,value):
    with pytest.raises(ValueError):Configuration(**{key:value})

@pytest.mark.parametrize("key,value",[
    ("name","bad"),("duration_s",-1),("rate_s",-1),("target_nbar",-1),
    ("contrast",1.1),("loss",-1),("rate_s",float("inf")),
])
def test_bad_cooling(key,value):
    with pytest.raises(ValueError):Cooling(**{key:value})

def test_species():
    assert SPECIES=="229Th3+"
    assert ENCODING=="nuclear ground/isomer"

@pytest.mark.parametrize("cool",[DIRECT,SYMPATHETIC])
def test_cooling_analytic(cool):
    assert cool.target_nbar < cooled(3,0,cool) < 3
    assert cooled(3,5,cool)>cooled(3,0,cool)

def test_no_cooling():
    assert cooled(2,3,replace(DIRECT,rate_s=0,duration_s=2))==8

def test_equilibrium():
    eq=DIRECT.target_nbar+2/DIRECT.rate_s
    assert cooled(eq,2,DIRECT)==pytest.approx(eq)

def test_passive_reset():
    t=passive_wait(TH.t1_s,.99)
    assert t>9000 and 1-np.exp(-t/TH.t1_s)==pytest.approx(.99)

@pytest.mark.parametrize("p",[0,1,-1,float("nan")])
def test_invalid_target(p):
    with pytest.raises(ValueError):passive_wait(TH.t1_s,p)

def test_reset_probability():
    r=reset_characterization(Configuration().reset)
    assert r["ground"]+r["isomer"]+r["outside_or_intermediate"]==pytest.approx(1)
    assert 0<r["conditional_ground"]<=1
    assert r["logical_survival"]==pytest.approx(r["ground"]+r["isomer"])

def test_temperature():
    assert temperature(0,1e6)==0
    assert 0<temperature(.5,1e6)<temperature(2,1e6)

@pytest.fixture(scope="module")
def ideal():
    return simulate(Configuration(ideal=True),229)

@pytest.fixture(scope="module")
def nominal():
    return simulate(Configuration(),229)

def test_ideal_complete(ideal):
    assert ideal["completed_jobs"]==4
    assert ideal["mean_unconditional_fidelity"]==pytest.approx(1,abs=1e-9)
    assert ideal["mean_survival"]==pytest.approx(1,abs=1e-9)
    assert ideal["counts"]["handoffs"]==8
    assert ideal["counts"]["network_pairs_consumed"]==4
    assert ideal["counts"]["reuses"]>0

def test_nominal_bounds(nominal):
    assert 0<=nominal["mean_unconditional_fidelity"]<=nominal["mean_survival"]<=1
    assert 0<=nominal["completion_fraction"]<=1
    assert nominal["wall_s"]>0
    assert nominal["fidelity_weighted_throughput_hz"]<=nominal["completion_throughput_hz"]+1e-12

@pytest.mark.parametrize("res",["ideal","nominal"])
def test_bank_conservation(res,request):
    r=request.getfixturevalue(res);q=r["counts"]
    assert q["true_heralds"]+q["false_heralds"]==q["consumed"]+q["expired"]+q["quality_discarded"]+r["bank_remaining"]
    assert r["peak_bank"]<=Configuration().bank_capacity
    ids=[i for e in r["events"] if e["kind"]=="handoff_commit" for i in e["ids"]]
    assert len(ids)==len(set(ids))==q["consumed"]

@pytest.mark.parametrize("res",["ideal","nominal"])
def test_reset_exclusion(res,request):
    r=request.getfixturevalue(res)
    resets=[e for e in r["events"] if e["kind"]=="reset_and_cool_scheduled"]
    assert resets
    assert all(e["active"]!=e["site"] for e in resets)
    maintenance=resets+[e for e in r["events"] if e["kind"]=="live_recooling"]
    maintenance.sort(key=lambda e:e["start_s"])
    assert all(a["end_s"]<=b["start_s"]+1e-10 for a,b in zip(maintenance,maintenance[1:]))
    q=r["counts"]
    assert q["reset_attempts"]==q["reset_successes"]+q["reset_failures"]

def test_live_reset_rejected():
    e=Engine(Configuration(ideal=True),229)
    e.recycle(0);assert e.acquire()
    with pytest.raises(RuntimeError):e.recycle(e.active)

def test_pending_reset_rejected():
    e=Engine(Configuration(),229);e.recycle(0)
    with pytest.raises(RuntimeError):e.recycle(0)

def test_live_cooling(ideal):
    es=[e for e in ideal["events"] if e["kind"]=="live_cooling_result"]
    assert es
    assert all(e["site"]==e["active"] for e in es)
    assert all(e["survival_after"]==pytest.approx(e["survival_before"]) for e in es)
    assert all(e["nbar_after"]<=e["nbar_before"]+1e-12 for e in es)

def test_no_reset_readiness():
    r=simulate(Configuration(reset_ready_prob=0),229)
    assert r["completed_jobs"]==0
    assert r["counts"]["quarantined"]==2
    assert r["counts"]["reset_failures"]==4
    assert r["counts"]["handoffs"]==0

def test_interface_unavailable():
    r=simulate(Configuration(ideal=True,interface_enabled=False,jobs=2),229)
    assert r["completed_jobs"]==0
    assert r["mean_survival"]==0
    assert r["counts"]["network_pairs_consumed"]==0
    assert all(j["outcome"]=="interface_blocked" for j in r["jobs"])

def test_stationary():
    r=simulate(Configuration(mode="stationary",sites=1,ideal=True,jobs=2),229)
    assert r["completed_jobs"]==2
    assert r["counts"]["handoffs"]==r["counts"]["consumed"]==0
    assert r["mean_unconditional_fidelity"]==pytest.approx(1,abs=1e-9)

def test_local_only():
    r=simulate(Configuration(network_enabled=False,ideal=True,jobs=2),229)
    assert r["completed_jobs"]==2
    assert r["counts"]["network_attempts"]==0
    assert all(j["outcome"]=="local_only" for j in r["jobs"])

def test_anneal_not_claimed_perfect_solution(ideal):
    jobs=[j for j in ideal["jobs"] if j["type"]=="anneal"]
    for j in jobs:
        assert 0<=j["ideal_ground_probability"]<=1+1e-10
        assert j["unconditional_ground_probability"]==pytest.approx(j["ideal_ground_probability"],abs=1e-9)
        assert j["reported_ground_probability"]==pytest.approx(j["unconditional_ground_probability"],abs=1e-9)

def test_readout_mass(nominal):
    for j in nominal["jobs"]:
        if j["reported_probabilities"] is not None:
            assert sum(j["reported_probabilities"])==pytest.approx(j["survival"],abs=1e-9)

def test_ideal_maps():
    c=Configuration(ideal=True)
    _,L,U=analog_model(c)
    assert np.allclose(U.conj().T@U,np.eye(4))
    assert np.allclose(L.conj().T@L,np.eye(16))
    _,maps,us,project=anneal_model(c)
    assert len(maps)==len(us)==3
    assert np.allclose(project@project,project)
    assert all(np.allclose(u.conj().T@u,np.eye(4)) for u in us)

def test_state_metrics():
    f=state_metrics(.8*GROUND,GROUND)
    assert f["survival"]==pytest.approx(.8)
    assert f["unconditional_fidelity"]==pytest.approx(.8)
    assert f["conditional_fidelity"]==pytest.approx(1)
    assert state_metrics(0*GROUND,GROUND)["conditional_fidelity"] is None

def test_idle_loss():
    p=Configuration().environment
    r=apply(idle_map(p,.1,extra_loss=.1),GROUND)
    assert 0<np.trace(r).real<1

def test_deterministic(nominal):
    assert simulate(Configuration(),229)==nominal

def test_aggregate(ideal,nominal):
    r=aggregate([ideal,nominal])
    assert r["mean_unconditional_fidelity"]==pytest.approx((ideal["mean_unconditional_fidelity"]+nominal["mean_unconditional_fidelity"])/2)
    assert r["fidelity_sem"]>=0

@pytest.mark.parametrize("seed",[-1,True,1.1])
def test_bad_seed(seed):
    with pytest.raises(ValueError):simulate(seed=seed)

def test_output_files(tmp_path):
    s=run(tmp_path,trials=2,seed=229,jobs=2)
    assert len(s["cases"])==8
    assert json.loads((tmp_path/"integrated_workflow_summary.json").read_text())["species"]==SPECIES
    with (tmp_path/"workflow_trials.csv").open() as f:
        assert len(list(csv.DictReader(f)))==16
    with (tmp_path/"workflow_jobs.csv").open() as f:
        assert len(list(csv.DictReader(f)))==32
