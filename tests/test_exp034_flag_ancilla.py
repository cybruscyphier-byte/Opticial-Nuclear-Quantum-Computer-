from dataclasses import replace
import json
import math
import itertools
import numpy as np
import pytest
from th229_qccd.exp033_syndrome_circuit import exact_distribution as bare_distribution, MS_TIME_S
from th229_qccd.exp034_flag_ancilla import (
    FlagCircuit, SPECIES, CODE, NS, N, A, F, schedule, signature, pack,
    fault_locations, exact_distribution, exposure, decoders, metrics,
    oracle_success, audit, audit_summary, monte_carlo, evaluate, run,
)
from th229_qccd.exp018_coherence import NUCLEAR_T1_S
from th229_qccd.exp013_three_level import ELECTRONIC_7S_LIFETIME_S

IDEAL=FlagCircuit(p_prep=0,p_single=0,p_two=0,p_readout=0,flag_readout_error=0,
    nuclear_decay_s_inv=0,pure_dephasing_s_inv=0,control_loss_s_inv=0,storage_loss_s_inv=0)
P={"I":np.eye(2),"X":np.array([[0,1],[1,0]]),"Z":np.diag([1,-1])}
H=np.array([[1,1],[1,-1]])/np.sqrt(2)

def test_thorium_anchors():
    c=FlagCircuit()
    assert SPECIES=="229Th3+"
    assert c.ms_s==MS_TIME_S
    assert c.nuclear_decay_s_inv==pytest.approx(1/NUCLEAR_T1_S)
    assert c.control_loss_s_inv==pytest.approx(1/ELECTRONIC_7S_LIFETIME_S)

@pytest.mark.parametrize("placement",["interior","outer"])
def test_schedule(placement):
    c=replace(IDEAL,placement=placement)
    for k,g in enumerate(CODE.stabilizers):
        ops=[o for o in schedule(c) if o.check==k]
        assert [o.qubits for o in ops if o.kind=="prep"]==[(A,),(F,)]
        assert [o.qubits for o in ops if o.kind=="measure"]==[(A,),(F,)]
        gates=[o for o in ops if o.kind in ("CX","CZ")]
        assert sum(o.qubits==(A,F) for o in gates)==2
        assert [(o.kind,o.qubits[1]) for o in gates if o.qubits[1]!=F]==[("C"+p,q) for q,p in enumerate(g) if p!="I"]
        flag_positions=[i for i,o in enumerate(gates) if o.qubits[1]==F]
        assert flag_positions==([1,4] if placement=="interior" else [0,5])

@pytest.mark.parametrize("placement",["interior","outer"])
@pytest.mark.parametrize("check",range(4))
def test_independent_statevector_projector(placement,check):
    cfg=replace(IDEAL,placement=placement)
    rng=np.random.default_rng(42+check)
    psi=rng.normal(size=32)+1j*rng.normal(size=32);psi/=np.linalg.norm(psi)
    v=np.zeros((2,2,32),complex);v[0,0]=psi
    for o in schedule(cfg):
        if o.check!=check:continue
        if o.kind=="H":v=np.einsum("ij,jfk->ifk",H,v)
        elif o.kind=="CX" and o.qubits[1]==F:
            v[1]=v[1,::-1].copy()
        elif o.kind in ("CX","CZ"):
            u=np.array([[1.]])
            for q in range(N):u=np.kron(u,P[o.kind[1]] if q==o.qubits[1] else P["I"])
            v[1]=v[1]@u.T
    g=np.array([[1.]])
    for p in CODE.stabilizers[check]:g=np.kron(g,P[p])
    assert v[0,0]==pytest.approx((psi+g@psi)/2)
    assert v[1,0]==pytest.approx((psi-g@psi)/2)
    assert np.linalg.norm(v[:,1])<1e-12

@pytest.mark.parametrize("placement",["interior","outer"])
def test_all_input_pauli_syndromes(placement):
    ops=schedule(replace(IDEAL,placement=placement))
    for x,z in itertools.product(range(32),repeat=2):
        s,l,o,f,string=signature(ops,0,x,z)
        assert s==o
        assert f==0

@pytest.mark.parametrize("flagged,placement",[(False,"interior"),(True,"interior"),(True,"outer")])
def test_ideal_distribution(flagged,placement):
    j=exact_distribution(replace(IDEAL,flagged=flagged,placement=placement))
    assert j[0,0,0,0]==pytest.approx(1)
    assert j.sum()==pytest.approx(1)

def test_bare_regression_matches_exp033():
    cfg=FlagCircuit(flagged=False)
    a=exact_distribution(cfg)
    b=bare_distribution(cfg)
    assert np.max(np.abs(a[:,:,:,0]-b))<1e-12
    assert a[:,:,:,1:].sum()==0

@pytest.mark.parametrize("p",[0,.02,.5,1.])
def test_flag_readout_only(p):
    cfg=replace(IDEAL,flag_readout_error=p)
    j=exact_distribution(cfg)
    assert j[0,0,0,:]==pytest.approx([p**i.bit_count()*(1-p)**(4-i.bit_count()) for i in range(NS)])

@pytest.mark.parametrize("p",[0,.02,.5,1.])
def test_syndrome_readout_only(p):
    cfg=replace(IDEAL,p_readout=p)
    j=exact_distribution(cfg)
    assert j[0,0,:,0]==pytest.approx([p**i.bit_count()*(1-p)**(4-i.bit_count()) for i in range(NS)])

def test_interior_catches_hook_faults():
    a=audit_summary(audit(FlagCircuit()))
    assert a["minimum_weight_failure_types"]==48
    assert a["flagged_minimum_weight_failure_types"]==48
    assert a["unflagged_minimum_weight_failure_types"]==0
    assert a["oracle_ambiguous_fault_types"]==0
    assert a["actual_record_ambiguous_fault_types"]>0

def test_memory_faults_also_audited():
    x=audit_summary(audit(FlagCircuit(),True))
    assert x["fault_types"]>400
    assert x["minimum_weight_failure_types"]==56
    assert x["unflagged_minimum_weight_failure_types"]==0
    assert x["oracle_ambiguous_fault_types"]==0

def test_placement_matters():
    a=audit_summary(audit(FlagCircuit(placement="outer")))
    b=audit_summary(audit(FlagCircuit(flagged=False)))
    assert a["oracle_ambiguous_fault_types"]>0
    assert b["unflagged_minimum_weight_failure_types"]==48

@pytest.mark.parametrize("placement",["interior","outer"])
def test_fault_probability_balance(placement):
    es=fault_locations(FlagCircuit(placement=placement))
    for e in es:
        assert e["p"].sum()==pytest.approx(1)
        assert np.min(e["p"])>=0
        assert len(e["choices"])==len(e["signatures"])==len(e["p"])
        assert all(s[0]==pack(*s[1:5]) for s in e["signatures"])

@pytest.mark.parametrize("placement",["interior","outer"])
def test_exact_decoder_information_advantage(placement):
    cfg=FlagCircuit(placement=placement)
    j=exact_distribution(cfg);f=decoders(cfg,j)
    assert j.sum()==pytest.approx(1)
    assert np.min(j)>=0
    a=metrics(cfg,j,f["flag_aware"])
    b=metrics(cfg,j,f["ignore_flags"])
    c=metrics(cfg,j,f["minimum"])
    assert a["strict_success_given_accept"]>=b["strict_success_given_accept"]-1e-12
    assert b["strict_success_given_accept"]>=c["strict_success_given_accept"]-1e-12
    assert a["strict_success_given_accept"]==pytest.approx(j.reshape(64,16,16).max(axis=0).sum())
    assert oracle_success(j)>=oracle_success(j,False)-1e-12

@pytest.mark.parametrize("layout",["active_only","all_control","ideal_storage"])
def test_exposure(layout):
    cfg=FlagCircuit(layout=layout);a=exposure(cfg)
    assert a["peak_ions"]==7
    assert a["two_ion_gates"]==24
    assert a["flag_gates"]==8
    assert a["control_ion_seconds"]+a["storage_ion_seconds"]==pytest.approx(7*a["elapsed_s"])
    assert a["assumed_survival_probability"]==pytest.approx(math.exp(-a["control_ion_seconds"]*cfg.control_loss_s_inv-a["storage_ion_seconds"]*cfg.storage_loss_s_inv))

def test_added_flags_cost_time_and_lifetime():
    a=exposure(FlagCircuit())
    b=exposure(FlagCircuit(flagged=False))
    assert a["elapsed_s"]>b["elapsed_s"]
    assert a["assumed_survival_probability"]<b["assumed_survival_probability"]

def test_postselection_counts_aborts():
    cfg=FlagCircuit()
    j=exact_distribution(cfg);f=decoders(cfg,j)["flag_aware"]
    a=metrics(cfg,j,f,True);b=metrics(cfg,j,f)
    assert a["accept_given_electronic_survival"]==pytest.approx(j[:,:,:,0].sum())
    assert a["unconditional_average_fidelity"]<=b["unconditional_average_fidelity"]+1e-12
    assert a["overall_acceptance"]==pytest.approx(exposure(cfg)["assumed_survival_probability"]*a["accept_given_electronic_survival"])

def test_zero_postselection_survival():
    cfg=replace(IDEAL,flag_readout_error=1.)
    j=exact_distribution(cfg);a=metrics(cfg,j,decoders(cfg,j)["flag_aware"],True)
    assert a["strict_success_given_accept"] is None
    assert a["unconditional_average_fidelity"]==0

@pytest.mark.parametrize("flagged",[True,False])
def test_monte_carlo(flagged):
    cfg=FlagCircuit(flagged=flagged);j=exact_distribution(cfg)
    a=monte_carlo(cfg,j,30000,10)
    for name,frame in decoders(cfg,j).items():
        assert a[name]["strict_success"]==pytest.approx(metrics(cfg,j,frame)["strict_success_given_accept"],abs=.012)
    assert a["flag_probability"]==pytest.approx(j[:,:,:,1:].sum(),abs=.012)

@pytest.mark.parametrize("p",[-.1,1.1,float("nan"),float("inf")])
def test_invalid_flag_error(p):
    with pytest.raises(ValueError):FlagCircuit(flag_readout_error=p)

@pytest.mark.parametrize("args",[{"flagged":1},{"placement":"unknown"},{"code":"bit3"},{"p_two":-1},{"ms_s":0},{"control_loss_s_inv":-1}])
def test_invalid_config(args):
    with pytest.raises(ValueError):FlagCircuit(**args)

def test_output_files(tmp_path):
    s=run(tmp_path,200,10)
    assert len(s["cases"])==10
    assert s["species"]=="229Th3+"
    assert {p.name for p in tmp_path.iterdir()}=={"flag_ancilla_summary.json","flag_comparison.csv","bare_single_fault_audit.csv","interior_single_fault_audit.csv","outer_single_fault_audit.csv","flag_schedule.csv"}
    assert json.loads((tmp_path/"flag_ancilla_summary.json").read_text())["species"]==SPECIES
