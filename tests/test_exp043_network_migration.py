from dataclasses import replace
import json,csv,math
import numpy as np
import pytest
from th229_qccd.exp043_network_migration import (
    Network,LocalLink,REFERENCE,THORIUM,BELL,werner,schedule,offsets,idle_pair,
    pauli_side,explicit_local_swap,bell_metrics,witness_sample,aggregate,propagate,case,run)
from th229_qccd.exp022_entanglement import X,Z,I

IDEAL=Network(hold_s=.1,cycles=3,distance_km=0,initial_fidelity=1,
              t1_rate_s_inv=0,tphi_rate_s_inv=0,ideal_interface=True)

@pytest.mark.parametrize("f",[0,.25,.5,.9,1.])
def test_werner(f):
    r=werner(f)
    assert np.trace(r)==pytest.approx(1)
    assert min(np.linalg.eigvalsh(r))>=-1e-12
    assert bell_metrics(r)["fidelity"]==pytest.approx(f)
    assert bell_metrics(r)["witness_fidelity"]==pytest.approx(f)

@pytest.mark.parametrize("seed",range(6))
def test_explicit_bilateral_swap(seed):
    rng=np.random.default_rng(seed)
    psi=rng.normal(size=4)+1j*rng.normal(size=4);psi/=np.linalg.norm(psi)
    rho=np.outer(psi,psi.conj())
    old,new=explicit_local_swap(rho)
    assert old==pytest.approx(np.diag([1,0,0,0]),abs=1e-12)
    assert new==pytest.approx(rho,abs=1e-12)

def test_bell_negativity():
    assert bell_metrics(BELL)["negativity"]==pytest.approx(.5)
    assert bell_metrics(np.eye(4)/4)["negativity"]==pytest.approx(0)

def test_witness_threshold():
    assert bell_metrics(werner(.51))["bell_witness_certifies"]
    assert not bell_metrics(werner(.5))["bell_witness_certifies"]

def test_local_no_signalling():
    psi=np.array([1,2j,3,4j])/math.sqrt(30);r=np.outer(psi,psi.conj())
    before=np.trace(r.reshape(2,2,2,2),axis1=0,axis2=2)
    a=pauli_side(r,[.25]*4,0)
    after=np.trace(a.reshape(2,2,2,2),axis1=0,axis2=2)
    assert after==pytest.approx(before)

@pytest.mark.parametrize("side",[0,1])
def test_pauli_x(side):
    u=np.kron(X,I) if side==0 else np.kron(I,X)
    assert pauli_side(BELL,[0,1,0,0],side)==pytest.approx(u@BELL@u.conj().T)

def test_pauli_false_output():
    assert pauli_side(BELL,[.25]*4,0)==pytest.approx(np.eye(4)/4)

def test_markov_bell_decay():
    c=replace(IDEAL,tphi_rate_s_inv=.2)
    out=idle_pair(BELL,c,.5,np.zeros(2))
    assert bell_metrics(out)["fidelity"]==pytest.approx((1+math.exp(-.2))/2)

def test_idle_semigroup():
    c=replace(IDEAL,t1_rate_s_inv=.1,tphi_rate_s_inv=.2);off=np.array([.3,.1])
    a=idle_pair(idle_pair(BELL,c,.2,off),c,.4,off)
    assert a==pytest.approx(idle_pair(BELL,c,.6,off),abs=1e-12)

def test_local_phase():
    r=idle_pair(BELL,IDEAL,.5,np.array([1.,0.]))
    assert bell_metrics(r)["fidelity"]==pytest.approx(0,abs=1e-12)

def test_local_weights_normalized():
    for c in (Network(),replace(Network(),platform="thorium_alternative")):
        m=LocalLink(c)
        w=m.weights(.05)
        assert sum(w)==pytest.approx(1)
        assert np.all(w>=0)

def test_local_platform_not_thorium_interchangeable():
    a=LocalLink(Network());b=LocalLink(replace(Network(),platform="thorium_alternative"))
    assert a.slot==pytest.approx(.02)
    assert b.slot==pytest.approx(.055)
    assert a.true!=pytest.approx(b.true)

def test_ideal_link():
    a=LocalLink(IDEAL)
    assert a.true==1 and a.false==0 and a.erase==0
    assert a.weights(1)==pytest.approx([1,0,0,0])

@pytest.mark.parametrize("cycles,roles,expected",[(0,3,[0]),(3,3,[0,1,2,0]),(4,2,[0,1,0,1,0]),(6,3,[0,1,2,0,1,2,0])])
def test_role_ring(cycles,roles,expected):
    c=replace(IDEAL,cycles=cycles,roles=roles)
    p=schedule(c,LocalLink(c),1)
    assert p["outcome"]=="complete"
    assert p["sites_visited"]==expected
    assert p["reuses"]==2*max(0,cycles-roles+1)
    assert p["consumed"]==2*cycles
    assert p["handoffs"]==cycles
    assert p["resets_started"]==2*cycles
    assert p["remote_pairs_final"]==1
    assert p["long_distance_quantum_transmissions"]==0

@pytest.mark.parametrize("seed",range(5))
def test_resource_balance_and_time(seed):
    c=replace(Network(),hold_s=.001,cycles=5);p=schedule(c,LocalLink(c),seed)
    assert p["true_heralds"]+p["false_heralds"]==p["consumed"]+p["expired"]+p["discarded_timeout"]
    assert sum(e["duration_s"] for e in p["events"])==pytest.approx(p["wall_s"],abs=1e-9)
    assert p["remote_pairs_final"]<=1

def test_classical_distance_latency():
    c=replace(IDEAL,cycles=1,distance_km=10000)
    p=schedule(c,LocalLink(c),1);z=replace(c,distance_km=0);q=schedule(z,LocalLink(z),1)
    assert p["wall_s"]-q["wall_s"]==pytest.approx(3*c.one_way_s)
    assert p["control_messages"]==3

def test_timeout_retains_source():
    c=replace(Network(),cycles=1,hold_s=.1,local_true_probability=0,local_false_probability=0,deadline_slots=2)
    m=LocalLink(c);p=schedule(c,m,1)
    assert p["outcome"]=="precommit_timeout"
    assert p["consumed"]==0
    assert p["remote_pairs_final"]==1
    assert p["remote_pairs_at_requested_destination"]==0
    assert propagate(c,m,p,offsets(c,1)) is None
    assert propagate(c,m,p,offsets(c,1),retain_timeout=True) is not None

def test_resource_expiry_due_latency():
    c=replace(IDEAL,cycles=1,distance_km=10000,max_resource_age_s=.01,deadline_slots=3)
    p=schedule(c,LocalLink(c),1)
    assert p["outcome"]=="precommit_timeout"
    assert p["expired"]>0

def test_reset_prevents_commit():
    c=replace(IDEAL,roles=2,hold_s=0,reset_s=10,deadline_slots=2)
    p=schedule(c,LocalLink(c),1)
    assert p["outcome"]=="precommit_timeout"
    assert p["handoffs"]==1

def test_flagged_loss_no_retry():
    c=replace(Network(),cycles=3,hold_s=.1,local_true_probability=1,local_false_probability=0,postcommit_erasure=1)
    p=schedule(c,LocalLink(c),1)
    assert p["outcome"]=="postcommit_erasure"
    assert p["consumed"]==p["flags"]==2
    assert p["handoffs"]==0
    assert p["remote_pairs_final"]==0

def test_false_valid_output():
    c=replace(Network(),cycles=1,hold_s=0,local_true_probability=0,local_false_probability=1,
              false_valid_fraction=1,postcommit_erasure=0)
    m=LocalLink(c);p=schedule(c,m,1)
    assert p["outcome"]=="complete" and p["false_delivered"]==2
    rho=propagate(c,m,p,offsets(c,1))
    assert rho==pytest.approx(np.eye(4)/4)

def test_ideal_network_entanglement():
    c=IDEAL;m=LocalLink(c);p=schedule(c,m,1)
    assert propagate(c,m,p,offsets(c,1))==pytest.approx(BELL,abs=1e-12)

def test_markov_relocation_no_rejuvenation():
    c=replace(IDEAL,tphi_rate_s_inv=.1,t1_rate_s_inv=.02)
    m=LocalLink(c);p=schedule(c,m,1);off=offsets(c,1)
    a=propagate(c,m,p,off);b=propagate(c,m,p,off,True)
    assert a==pytest.approx(b,abs=1e-12)

def test_common_phase_no_improvement():
    c=replace(IDEAL,common_static_hz=.5)
    m=LocalLink(c);p=schedule(c,m,1);off=offsets(c,1)
    assert propagate(c,m,p,off)==pytest.approx(propagate(c,m,p,off,True),abs=1e-12)

def test_static_offsets_retained():
    c=replace(IDEAL,site_static_hz=.5)
    assert offsets(c,5)==pytest.approx(offsets(c,5))
    assert not np.allclose(offsets(c,5)[:,0],offsets(c,5)[:,1])

def test_ensemble_entanglement_not_mean_negativity():
    other=pauli_side(BELL,[0,0,1,0],0)
    r,p=aggregate([BELL,other],2)
    assert r["conditional"]["negativity"]==pytest.approx(0,abs=1e-12)
    assert r["mean_individual_negativity_diagnostic"]==pytest.approx(.5)

def test_delivery_and_unconditional():
    r,_=aggregate([BELL,None],2)
    assert r["delivery_probability"]==pytest.approx(.5)
    assert r["unconditional_bell_overlap"]==pytest.approx(.5)
    assert r["conditional"]["fidelity"]==pytest.approx(1)

def test_no_deliveries():
    r,p=aggregate([None,None],2)
    assert r["conditional"] is None and p is None
    assert r["unconditional_bell_overlap"]==0

def test_witness_ideal():
    r=witness_sample(BELL,500,1)
    assert r["independent_sacrificial_pairs"]==1500
    assert r["empirical_fidelity"]==pytest.approx(1)
    assert r["conservative_lower_bound"]<1
    assert r["witness_certifies"]

def test_witness_mixed_not_certified():
    assert not witness_sample(np.eye(4)/4,500,1)["witness_certifies"]

@pytest.mark.parametrize("kwargs",[
    {"platform":"bad"},{"cycles":-1},{"roles":1},{"roles":True},{"reset_s":-1},{"hold_s":-1},
    {"distance_km":-1},{"signal_speed_m_s":3e8},{"signal_speed_m_s":0},{"processing_s":-1},
    {"t1_rate_s_inv":-1},{"tphi_rate_s_inv":float("nan")},{"initial_fidelity":1.1},
    {"resource_fidelity":-1},{"local_true_probability":.9,"local_false_probability":.2},
    {"local_attempt_s":0},{"local_commit_s":-1},{"postcommit_erasure":1.1},{"deadline_slots":0},
    {"ideal_interface":1}])
def test_bad_config(kwargs):
    with pytest.raises(ValueError):Network(**kwargs)

def test_case_baselines():
    c=replace(IDEAL,tphi_rate_s_inv=.1)
    a=case(c,trials=3,seed=1,shots=20)["summary"]
    assert a["migrated"]["conditional"]["fidelity"]==pytest.approx(a["stationary_matched_completed"]["conditional"]["fidelity"])
    assert a["stationary_hold_only"]["conditional"]["fidelity"]>a["migrated"]["conditional"]["fidelity"]

def test_output(tmp_path):
    a=run(tmp_path,trials=3,shots=20)
    assert json.loads((tmp_path/"network_migration_summary.json").read_text())==a
    assert len(list(csv.DictReader((tmp_path/"network_migration_trials.csv").open())))==30
    assert a["cases"]["ideal_migration"]["summary"]["migrated"]["conditional"]["fidelity"]==pytest.approx(1)
    assert a["cases"]["yb_reference"]["platform"]["platform"]==REFERENCE
    assert a["cases"]["thorium_candidate"]["platform"]["platform"]==THORIUM

def test_completed_time_and_timeout_separate():
    c=replace(IDEAL,cycles=1)
    a=case(c,3,1,20)["summary"]
    assert a["mean_completed_wall_s"]==pytest.approx(a["mean_wall_s"])
    c=replace(Network(),cycles=1,hold_s=0,deadline_slots=1,local_true_probability=0,local_false_probability=0)
    a=case(c,3,1,20)["summary"]
    assert a["mean_completed_wall_s"] is None
    assert a["mean_timeout_retained_pair_fidelity"] is not None
