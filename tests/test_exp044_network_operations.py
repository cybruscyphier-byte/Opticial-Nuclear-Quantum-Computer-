from dataclasses import replace
import json,csv,math
import numpy as np
import pytest
from th229_qccd.exp044_network_operations import (
    NetworkOps,Pair,ControlPlane,link_prior,xor_swap,age,choose_purification,remote_kraus,
    remote_cnot,distributed_fidelity,CNOT,simulate,run)
from th229_qccd.exp030_purification import werner,aged_weights,Operations
from th229_qccd.exp025_teleportation import Memory

BASE=NetworkOps(distance_km=0,launch_success=1,false_herald=0,raw_fidelity=1,
                target_fidelity=.98,ticks=40,target_deliveries=3,
                swap_bit_error=0,swap_depolarization=0,memory=Memory(0,0),
                operations=Operations(cnot_depolarization=0,basis_depolarization=0,
                                      readout_bit_error=0,memory=Memory(0,0)))

@pytest.mark.parametrize("distance",[0,10,100])
def test_link_attenuation(distance):
    c=NetworkOps()
    p=link_prior(c,distance)
    assert p["true"]==pytest.approx(c.launch_success*10**(-c.alpha_db_km*distance/10))
    assert p["herald"]==pytest.approx(p["true"]+p["false"])
    assert sum(p["weights"])==pytest.approx(1)

def test_no_link_herald():
    p=link_prior(replace(BASE,launch_success=0),0)
    assert p["herald"]==0

@pytest.mark.parametrize("i",range(4))
@pytest.mark.parametrize("j",range(4))
def test_swap_label_xor(i,j):
    a=np.eye(4)[i];b=np.eye(4)[j]
    assert xor_swap(a,b)==pytest.approx(np.eye(4)[i^j])

def test_swap_depolarized():
    assert xor_swap([1,0,0,0],[1,0,0,0],depol=1)==pytest.approx([.25]*4)

@pytest.mark.parametrize("t",[0,.1,10,1000])
def test_age_exact(t):
    c=NetworkOps();p=Pair(0,"AB",0,werner(.9))
    assert age(p,t,c)==pytest.approx(aged_weights(p.w,c.memory,t),abs=1e-12)

def test_age_with_relaxation():
    c=replace(BASE,memory=Memory(.2,.1));p=Pair(0,"AB",0,werner(.9))
    assert age(p,1,c)==pytest.approx(aged_weights(p.w,c.memory,1))

def test_age_future():
    with pytest.raises(ValueError):age(Pair(0,"AB",1,werner(.9)),0,BASE)

def test_adaptive_purification():
    a=choose_purification(BASE,werner(.8),werner(.8),.02)
    assert a is not None
    assert a[1]["fidelity"]>.8
    assert 0<a[1]["acceptance"]<=1

def test_skip_perfect_purification():
    assert choose_purification(BASE,werner(1),werner(1),.02) is None

def test_no_purification():
    assert choose_purification(replace(BASE,purification="none"),werner(.8),werner(.8),.02) is None

def test_control_valid_and_replay():
    p=ControlPlane()
    msg,tag=p.sign("deliver",[1])
    assert p.accept(msg,tag,"deliver",[1])
    assert not p.accept(msg,tag,"deliver",[1])

def test_control_tamper():
    p=ControlPlane();m,t=p.sign("swap",[1,2])
    assert not p.accept({**m,"ids":[1,3]},t,"swap",[1,3])
    assert not p.accept(m,t,"swap",[1,3])
    assert p.accept(m,t,"swap",[1,2])

def test_control_malformed():
    p=ControlPlane()
    assert not p.accept(None,"","swap",[])
    assert not p.accept({"seq":1},"","swap",[])

def test_control_wrong_key():
    p=ControlPlane(b"a");q=ControlPlane(b"b")
    m,t=p.sign("deliver",[1])
    assert not q.accept(m,t,"deliver",[1])

@pytest.mark.parametrize("label",range(4))
def test_remote_cnot_trace_preserving(label):
    assert sum(k.conj().T@k for k in remote_kraus(label))==pytest.approx(np.eye(4),abs=1e-12)

@pytest.mark.parametrize("seed",range(4))
def test_remote_cnot_arbitrary_input(seed):
    rng=np.random.default_rng(seed);p=rng.normal(size=4)+1j*rng.normal(size=4);p/=np.linalg.norm(p)
    r=np.outer(p,p.conj())
    assert remote_cnot(r,[1,0,0,0])==pytest.approx(CNOT@r@CNOT.conj().T,abs=1e-12)

def test_remote_entangles():
    p=np.array([1,0,1,0])/math.sqrt(2);r=np.outer(p,p)
    b=np.array([1,0,0,1])/math.sqrt(2)
    assert remote_cnot(r,[1,0,0,0])==pytest.approx(np.outer(b,b))

def test_remote_fidelity_ideal():
    assert distributed_fidelity([1,0,0,0])==pytest.approx(1)
    assert distributed_fidelity([1,0,0,0],1)==pytest.approx(.25)

def test_remote_mixed():
    assert distributed_fidelity([.25]*4)==pytest.approx(.4)

@pytest.mark.parametrize("route",["direct","relay","hybrid"])
def test_perfect_delivery(route):
    c=replace(BASE,route=route)
    r=simulate(c,1,True)
    assert r["completed"]
    assert len(r["deliveries"])==3
    assert len({q["pair_id"] for q in r["deliveries"]})==3
    assert all(q["average_operation_fidelity"]>1-1e-10 for q in r["deliveries"])
    assert r["quantum_link_attempts"]>0
    if route=="relay":
        assert r["swaps"]>=3 and r["attempts_AB"]==0
    if route=="direct":assert r["swaps"]==0

def test_predistributed_depletion():
    c=replace(BASE,route="pre_distributed",initial_pairs=2,target_deliveries=3)
    r=simulate(c,1)
    assert not r["completed"]
    assert r["delivered_count"]==2 and r["quantum_link_attempts"]==0

def test_no_link_no_delivery():
    r=simulate(replace(BASE,launch_success=0),1)
    assert not r["delivered_count"]
    assert r["quantum_link_attempts"]>0

def test_auth_rejection_no_consumption():
    c=replace(BASE,route="pre_distributed",initial_pairs=2,tamper_probability=1,ticks=4)
    r=simulate(c,1)
    assert r["control_rejected"]==4
    assert r["consumed_deliveries"]==0 and r["remaining_pairs"]==2

def test_capacity_and_balance():
    c=NetworkOps()
    r=simulate(c,1)
    assert max(r["peak_roles"].values())<=6
    assert c.initial_pairs+sum(r["heralds_"+k] for k in ("AB","AR","RB"))+r["swaps"]+r["purification_success"]==r["remaining_pairs"]+r["expired"]+r["quality_discarded"]+r["swap_inputs"]+r["purification_inputs"]+r["consumed_deliveries"]

def test_purification_consumes_two():
    c=replace(BASE,route="pre_distributed",initial_pairs=2,raw_fidelity=.8,target_fidelity=.95)
    r=simulate(c,1,True)
    assert r["purification_inputs"]==2
    assert r["purification_success"]+r["purification_reject"]==1

def test_delivery_uses_one_pair_per_task():
    r=simulate(BASE,1)
    assert [x["task"] for x in r["deliveries"]]==["teleport","remote_cnot","teleport"]
    assert r["consumed_deliveries"]==3

def test_expiration():
    c=replace(BASE,route="pre_distributed",initial_pairs=1,max_age_s=0)
    r=simulate(c,1)
    assert r["expired"]==1 and r["delivered_count"]==0

@pytest.mark.parametrize("kwargs",[
    {"distance_km":-1},{"alpha_db_km":-1},{"launch_success":1.1},{"false_herald":-1},
    {"signal_speed_m_s":3e8},{"direct_capacity":5},{"segment_capacity":4},{"initial_pairs":4},
    {"ticks":0},{"target_deliveries":True},{"target_fidelity":1.1},{"max_age_s":-1},
    {"route":"bad"},{"purification":"bad"},{"max_purification_depth":-1},
    {"swap_depolarization":1.1},{"tamper_probability":.8,"replay_probability":.3},
    {"memory":None},{"generation_overhead_s":0,"distance_km":0}])
def test_bad_config(kwargs):
    with pytest.raises(ValueError):NetworkOps(**kwargs)

def test_output(tmp_path):
    a=run(tmp_path,trials=3)
    assert json.loads((tmp_path/"network_operations_summary.json").read_text())==a
    assert len(list(csv.DictReader((tmp_path/"network_operations_trials.csv").open())))==24
    assert a["cases"]["predistributed_only"]["summary"]["mean_quantum_link_attempts"]==0
    assert a["cases"]["predistributed_only"]["summary"]["mean_deliveries"]==3
