from dataclasses import replace
import math,json,csv
import numpy as np
import pytest
from th229_qccd.exp040_epc_workload import (
    Workload,SPECIES,BELL,IDEALS,NAMES,workload,gate_model,target_unitary,
    idle_map,phase_map,transfer_map,schedule,offsets,propagate,fastest,metrics,
    trial,summarize,run)
from th229_qccd.exp026_resource_bank import ResourceModel
from th229_qccd.exp039_advanced_rb import unitary
from th229_qccd.exp022_entanglement import X,Z

IDEAL=Workload(ideal_interface=True,ideal_gates=True,ideal_idle=True)
class FakeBank:
    def __init__(self,c,true=1.,false=0.):
        self.config=c.bank;self.true=true;self.false=false;self.herald=true+false;self.slot_s=.055
    def weights(self,a):return np.array([1.,0,0,0])
    def quality(self,a):return 1.

def make(c=IDEAL,seed=229,model=None):
    model=FakeBank(c) if model is None else model
    ch,t=gate_model(c)
    return model,ch,t,schedule(c,model,t,seed)

def test_species():
    assert SPECIES=="229Th3+"

@pytest.mark.parametrize("n",[1,2,4,7])
def test_workload_segments(n):
    c=replace(IDEAL,segments=n)
    assert len(workload(c))==n
    assert all(len(b)==3 for b in workload(c))

def test_target_unitary():
    u=target_unitary(workload(IDEAL))
    assert u.conj().T@u==pytest.approx(np.eye(4),abs=1e-12)

def test_ideal_gate_model():
    ch,t=gate_model(IDEAL)
    assert len(ch)==len(t)==len(NAMES)==9
    for c,u in zip(ch,IDEALS):assert c==pytest.approx(unitary(u))
    assert t[5]==t[6]==0
    assert t[7]==pytest.approx(2*t[0])

def test_physical_gate_loss():
    ch,t=gate_model(Workload())
    r=(ch[4]@np.diag([1.,0,0,0]).ravel()).reshape(4,4)
    assert 0<np.trace(r).real<1

@pytest.mark.parametrize("n,sites,expected",[(1,3,[0]),(4,3,[0,1,2,0]),(5,2,[0,1,0,1,0]),(7,3,[0,1,2,0,1,2,0])])
def test_ring_reuse(n,sites,expected):
    c=replace(IDEAL,segments=n,memory_sites=sites)
    _,_,_,r=make(c)
    assert r["outcome"]=="complete"
    assert r["sites_visited"]==expected
    assert r["handoffs"]==r["resets_started"]==n-1
    assert r["reuses"]==max(0,n-sites)
    assert r["consumed"]==2*(n-1)

@pytest.mark.parametrize("seed",range(5))
def test_conservation(seed):
    c=Workload();m=ResourceModel(c.bank)
    _,_,_,r=make(c,seed,m)
    assert r["true_heralds"]+r["false_heralds"]==r["expired"]+r["quality_discarded"]+r["consumed"]+r["stock_remaining"]
    assert r["peak_stock"]<=c.bank.capacity
    assert sum(e["time_s"] for e in r["events"])==pytest.approx(r["wall_s"],abs=1e-11)

def test_reset_readiness_delay():
    c=replace(IDEAL,memory_sites=2,reset_slots=6)
    _,_,_,r=make(c)
    assert r["outcome"]=="complete"
    assert r["wait_slots"]>=5
    assert r["reuses"]==2

def test_reset_deadline_timeout():
    c=replace(IDEAL,memory_sites=2,reset_slots=100,bank=replace(IDEAL.bank,deadline_slots=1))
    _,_,_,r=make(c)
    assert r["outcome"]=="precommit_timeout"
    assert r["handoffs"]==1
    assert r["consumed"]==2

def test_no_resource_timeout():
    c=replace(Workload(),bank=replace(Workload().bank,deadline_slots=2,warmup_slots=0))
    _,_,_,r=make(c,model=FakeBank(c,0,0))
    assert r["outcome"]=="precommit_timeout"
    assert r["consumed"]==0
    assert r["wait_slots"]==2

def test_insufficient_capacity_timeout():
    c=replace(IDEAL,bank=replace(IDEAL.bank,capacity=1,deadline_slots=2))
    _,_,_,r=make(c)
    assert r["outcome"]=="precommit_timeout"
    assert r["peak_stock"]<=1

def test_postcommit_erasure_no_retry():
    base=Workload()
    c=replace(base,bank=replace(base.bank,protocol=replace(base.bank.protocol,postcommit_erasure=1)))
    m,ch,t,r=make(c)
    assert r["outcome"]=="postcommit_erasure"
    assert r["consumed"]==r["flagged"]==2
    assert r["handoffs"]==0
    assert r["completed_blocks"]==1
    assert propagate(c,m,r,ch,t,offsets(c,0)) is None

def test_false_herald_erasure():
    base=Workload()
    c=replace(base,bank=replace(base.bank,protocol=replace(base.bank.protocol,false_resource_output_fraction=0)))
    _,_,_,r=make(c,model=FakeBank(c,0,1))
    assert r["outcome"]=="postcommit_erasure"
    assert r["false_heralds"]>0
    assert r["flagged"]==2

def test_false_valid_delivery():
    base=Workload()
    c=replace(base,bank=replace(base.bank,protocol=replace(base.bank.protocol,false_resource_output_fraction=1,postcommit_erasure=0)))
    _,_,_,r=make(c,model=FakeBank(c,0,1))
    assert r["outcome"]=="complete"
    assert r["false_delivered"]==6

def test_transfer_identity():
    assert transfer_map([[1,0,0,0]]*2)==pytest.approx(np.eye(16))

def test_transfer_pauli():
    assert transfer_map([[0,1,0,0],[0,0,1,0]])==pytest.approx(unitary(np.kron(X,Z)))

def test_idle_identity():
    assert idle_map(IDEAL,.1,np.zeros(2))==pytest.approx(np.eye(16))

def test_phase_only():
    assert idle_map(IDEAL,.1,np.array([1,2]))==pytest.approx(phase_map(.1,np.array([1,2])))

def test_idle_semigroup_no_rejuvenation():
    c=replace(IDEAL,ideal_idle=False)
    a=idle_map(c,.2,np.zeros(2));b=idle_map(c,.3,np.zeros(2))
    assert b@a==pytest.approx(idle_map(c,.5,np.zeros(2)),abs=1e-12)

def test_ideal_process_exact():
    c=IDEAL;m,ch,t,r=make(c)
    op=propagate(c,m,r,ch,t,offsets(c,1))
    assert op==pytest.approx(unitary(target_unitary(workload(c))),abs=1e-11)

@pytest.mark.parametrize("seed",range(6))
def test_arbitrary_input(seed):
    c=IDEAL;m,ch,t,r=make(c)
    op=propagate(c,m,r,ch,t,offsets(c,seed))
    rng=np.random.default_rng(seed);psi=rng.normal(size=4)+1j*rng.normal(size=4);psi/=np.linalg.norm(psi)
    a=metrics(op,target_unitary(workload(c)),psi)
    assert a["unconditional_state_fidelity"]==pytest.approx(1)
    assert a["unconditional_average_fidelity"]==pytest.approx(1)

def test_bad_state():
    with pytest.raises(ValueError):metrics(np.eye(16),np.eye(4),np.ones(4))

def test_common_static_same_as_matched():
    c=replace(IDEAL,common_static_hz=.5);m,ch,t,r=make(c)
    off=offsets(c,1)
    assert np.all(off==off[0])
    a=propagate(c,m,r,ch,t,off)
    b=propagate(c,m,r,ch,t,off,stationary=True)
    assert a==pytest.approx(b,abs=1e-11)

def test_markov_matched_no_renewal():
    c=replace(IDEAL,ideal_idle=False);m,ch,t,r=make(c)
    a=propagate(c,m,r,ch,t,offsets(c,1))
    b=propagate(c,m,r,ch,t,offsets(c,1),stationary=True)
    assert a==pytest.approx(b,abs=1e-11)

def test_static_site_offsets_reproducible():
    c=replace(IDEAL,site_static_hz=1.)
    assert offsets(c,7)==pytest.approx(offsets(c,7))
    assert not np.allclose(offsets(c,7)[0],offsets(c,7)[1])

def test_fast_time():
    c=IDEAL;m,ch,t,r=make(c)
    op,fast=fastest(c,ch,t,offsets(c,1))
    assert fast<r["wall_s"]
    assert op==pytest.approx(unitary(target_unitary(workload(c))))

def test_failed_output_metrics():
    r=metrics(None,np.eye(4))
    assert r["survival"]==r["unconditional_state_fidelity"]==0
    assert r["conditional_state_fidelity"] is None

def test_loss_metrics():
    r=metrics(.2*np.eye(16),np.eye(4))
    assert r["survival"]==pytest.approx(.2)
    assert r["unconditional_state_fidelity"]==pytest.approx(.2)
    assert r["conditional_state_fidelity"]==pytest.approx(1)
    assert r["unconditional_average_fidelity"]==pytest.approx(.2)

def test_aggregate_completed_and_failed():
    a=IDEAL;m,ch,t,r=make(a)
    good=trial(a,m,ch,t,1)
    b=replace(a,bank=replace(a.bank,capacity=1))
    m,ch,t,r=make(b)
    bad=trial(b,m,ch,t,1)
    s=summarize([good,bad])
    assert s["schedule_completion_probability"]==.5
    assert s["rolling_all"]["unconditional_state_fidelity"]==pytest.approx(.5)
    assert s["stationary_matched_on_completed_schedules"]["unconditional_state_fidelity"]==pytest.approx(1)
    assert s["stationary_fast_all"]["unconditional_state_fidelity"]==pytest.approx(1)

@pytest.mark.parametrize("kwargs",[
    {"segments":0},{"segments":True},{"memory_sites":1},{"memory_sites":2.5},
    {"reset_slots":-1},{"reset_slots":True},{"common_static_hz":-1},
    {"site_static_hz":float("nan")},{"ideal_gates":1},{"ideal_interface":"yes"},
    {"bank":None},{"control":None},{"bank":replace(IDEAL.bank,commit_workers=1)}])
def test_bad_config(kwargs):
    with pytest.raises(ValueError):Workload(**kwargs)

def test_output(tmp_path):
    a=run(tmp_path,trials=3)
    assert json.loads((tmp_path/"epc_workload_summary.json").read_text())==a
    rows=list(csv.DictReader((tmp_path/"epc_workload_trials.csv").open()))
    assert len(rows)==21
    assert a["cases"]["ideal_limit"]["summary"]["rolling_all"]["unconditional_state_fidelity"]==pytest.approx(1)
    assert a["cases"]["ideal_limit"]["example_plan"]["sites_visited"]==[0,1,2,0]

def test_paired_ideal_difference():
    c=IDEAL;m,ch,t,r=make(c)
    s=summarize([trial(c,m,ch,t,1),trial(c,m,ch,t,2)])
    assert s["paired_rolling_minus_matched_fidelity"]==pytest.approx(0)
    assert s["valid_output_rate_proxy_hz"]==pytest.approx(1/s["mean_planned_wall_s"])
