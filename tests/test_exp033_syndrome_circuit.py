from dataclasses import replace
import itertools
import json
import math

import numpy as np
import pytest

from th229_qccd.exp031_encoded_handoff import CODES, labels
from th229_qccd.exp033_syndrome_circuit import (
    Circuit, Op, MS_TIME_S, SPECIES, schedule, propagate, signature, pauli_string,
    memory_weights, fault_locations, exact_distribution, minimal_frame, decoders,
    metrics, oracle, exposure, audit, monte_carlo, evaluate, run,
)
from th229_qccd.exp018_coherence import NUCLEAR_T1_S
from th229_qccd.exp013_three_level import ELECTRONIC_7S_LIFETIME_S, PI_PULSE_DURATION_S
from th229_qccd.exp022_entanglement import gate_parameters

IDEAL=Circuit(p_prep=0,p_single=0,p_two=0,p_readout=0,
              pure_dephasing_s_inv=0,nuclear_decay_s_inv=0,control_loss_s_inv=0,
              storage_loss_s_inv=0,gate_loss_probability=0)
P={"I":np.eye(2),"X":np.array([[0,1],[1,0]]),"Y":np.array([[0,-1j],[1j,0]]),"Z":np.diag([1,-1])}
H=np.array([[1,1],[1,-1]])/np.sqrt(2)
CX=np.array([[1,0,0,0],[0,1,0,0],[0,0,0,1],[0,0,1,0]])
CZ=np.diag([1,1,1,-1])

def test_thorium_inputs():
    assert SPECIES=="229Th3+"
    assert Circuit().nuclear_decay_s_inv==pytest.approx(1/NUCLEAR_T1_S)
    assert Circuit().control_loss_s_inv==pytest.approx(1/ELECTRONIC_7S_LIFETIME_S)
    assert Circuit().h_s==PI_PULSE_DURATION_S/2
    assert MS_TIME_S==pytest.approx(gate_parameters()["gate_time_s"])

@pytest.mark.parametrize("code",["bit3","phase3","five"])
def test_schedule(code):
    cfg=replace(IDEAL,code=code)
    ops=schedule(cfg);c=CODES[code]
    for k,g in enumerate(c.stabilizers):
        block=[x for x in ops if x.check==k]
        assert [x.kind for x in block[:2]]==["prep","H"]
        assert [x.kind for x in block[-2:]]==["H","measure"]
        assert [(x.kind,x.qubits) for x in block[2:-2]]==[("C"+p,(c.n,i)) for i,p in enumerate(g) if p!="I"]
    assert exposure(cfg)["peak_ions"]==c.n+1

@pytest.mark.parametrize("kind,U",[("CX",CX),("CZ",CZ)])
@pytest.mark.parametrize("x,z",list(itertools.product(range(4),repeat=2)))
def test_symplectic_against_matrix(kind,U,x,z):
    s=pauli_string(x,z,2)
    a=np.kron(P[s[0]],P[s[1]])
    xx,zz=propagate(x,z,Op(kind,(0,1),1.,0))
    t=pauli_string(xx,zz,2)
    b=np.kron(P[t[0]],P[t[1]])
    exact=U@a@U.conj().T
    assert min(np.linalg.norm(exact-b),np.linalg.norm(exact+b))<1e-12

@pytest.mark.parametrize("p",range(4))
def test_h_matrix(p):
    s=pauli_string(p&1,p>>1,1)
    x,z=propagate(p&1,p>>1,Op("H",(0,),1.,0))
    b=P[pauli_string(x,z,1)]
    a=H@P[s]@H
    assert min(np.linalg.norm(a-b),np.linalg.norm(a+b))<1e-12

@pytest.mark.parametrize("code",["bit3","phase3","five"])
def test_all_input_pauli_syndromes(code):
    cfg=replace(IDEAL,code=code);c=CODES[code];ops=schedule(cfg)
    for x,z in itertools.product(range(1<<c.n),repeat=2):
        s,l,o,string=signature(cfg,ops,0,x,z)
        assert (s,l)==labels(c,pauli_string(x,z,c.n))
        assert s==o
        assert string==pauli_string(x,z,c.n)

@pytest.mark.parametrize("code",["bit3","phase3","five"])
def test_explicit_ancilla_circuit_projects_stabilizer(code):
    cfg=replace(IDEAL,code=code);c=CODES[code];n=c.n
    rng=np.random.default_rng(12)
    psi=rng.normal(size=2**n)+1j*rng.normal(size=2**n)
    psi/=np.linalg.norm(psi)
    for k,g in enumerate(c.stabilizers):
        # Independent dense state-vector simulation with ancilla as first bit.
        v=np.zeros((2,2**n),complex);v[0]=psi
        for op in schedule(cfg):
            if op.check!=k:continue
            if op.kind=="H":v=H@v
            elif op.kind in ("CX","CZ"):
                u=np.array([[1.]])
                for q in range(n):u=np.kron(u,P[op.kind[1]] if q==op.qubits[1] else P["I"])
                v[1]=u@v[1]
        G=np.array([[1.]])
        for p in g:G=np.kron(G,P[p])
        assert v[0]==pytest.approx((psi+G@psi)/2)
        assert v[1]==pytest.approx((psi-G@psi)/2)

@pytest.mark.parametrize("code",["bit3","phase3","five"])
def test_ideal_distribution(code):
    cfg=replace(IDEAL,code=code)
    j=exact_distribution(cfg)
    assert j[0,0,0]==pytest.approx(1)
    assert j.sum()==pytest.approx(1)
    a,b=decoders(cfg,j)
    assert metrics(cfg,j,a)["strict_success_given_survival"]==pytest.approx(1)
    assert metrics(cfg,j,b)["logical_error_given_survival"]==pytest.approx(0)

@pytest.mark.parametrize("code",["bit3","phase3","five"])
def test_readout_only_distribution(code):
    p=.15;cfg=replace(IDEAL,code=code,p_readout=p)
    j=exact_distribution(cfg)
    r=len(CODES[code].stabilizers)
    assert j[0,0,:]==pytest.approx([p**i.bit_count()*(1-p)**(r-i.bit_count()) for i in range(1<<r)])
    assert j[0,0,:].sum()==pytest.approx(1)
    _,b=decoders(cfg,j)
    assert metrics(cfg,j,b)["strict_success_given_survival"]==pytest.approx(1)

def test_five_minimum_decoder_corrects_single_errors():
    cfg=IDEAL;c=CODES[cfg.code];f=minimal_frame(cfg)
    for q in range(c.n):
        for p in "XYZ":
            s,l=labels(c,"I"*q+p+"I"*(c.n-q-1))
            assert f[s]==l

def test_hook_errors_exposed():
    a=audit(Circuit())
    assert len(a)==4+8*3+16*15+4
    assert any(x["data_weight"]>=2 for x in a)
    assert any(x["uncorrectable_by_perfect_syndrome_min_weight"] for x in a)

@pytest.mark.parametrize("code",["bit3","phase3","five"])
def test_exact_map_optimal(code):
    cfg=replace(Circuit(),code=code);j=exact_distribution(cfg)
    a,b=decoders(cfg,j)
    assert np.all(j>=0)
    assert j.sum()==pytest.approx(1)
    assert metrics(cfg,j,b)["strict_success_given_survival"]==pytest.approx(j.reshape(-1,j.shape[-1]).max(axis=0).sum())
    assert metrics(cfg,j,b)["strict_success_given_survival"]>=metrics(cfg,j,a)["strict_success_given_survival"]-1e-12
    assert 0<=oracle(cfg,j)<=1

def test_exact_one_fault_type():
    cfg=replace(IDEAL,p_prep=1)
    j=exact_distribution(cfg)
    evs=fault_locations(cfg,False)
    sig=0
    for e in evs:
        if e["kind"]=="prep":sig^=e["signatures"][1][0]
    assert j.ravel()[sig]==pytest.approx(1)

@pytest.mark.parametrize("code",["bit3","phase3","five"])
def test_monte_carlo(code):
    cfg=replace(Circuit(),code=code)
    j=exact_distribution(cfg);mc=monte_carlo(cfg,j,30000,321)
    for name,frame in zip(("minimum","circuit_aware"),decoders(cfg,j)):
        exact=metrics(cfg,j,frame)
        assert mc[name]["strict_success"]==pytest.approx(exact["strict_success_given_survival"],abs=.015)
        assert mc[name]["logical_error"]==pytest.approx(exact["logical_error_given_survival"],abs=.015)

@pytest.mark.parametrize("layout",["active_only","all_control","ideal_storage"])
def test_exposure_budget(layout):
    cfg=replace(Circuit(),layout=layout)
    x=exposure(cfg)
    assert x["control_ion_seconds"]+x["storage_ion_seconds"]==pytest.approx(x["elapsed_s"]*x["peak_ions"])
    assert x["assumed_survival_probability"]==pytest.approx(math.exp(-x["control_ion_seconds"]*cfg.control_loss_s_inv-x["storage_ion_seconds"]*cfg.storage_loss_s_inv))
    assert x["two_ion_gates"]==16

def test_loss_tradeoff():
    a=exposure(Circuit(layout="all_control"))["assumed_survival_probability"]
    b=exposure(Circuit())["assumed_survival_probability"]
    c=exposure(Circuit(layout="ideal_storage"))["assumed_survival_probability"]
    assert a<b<c
    assert exposure(replace(Circuit(),gate_loss_probability=.1))["assumed_survival_probability"]==pytest.approx(b*.9**16)

def test_loss_not_postselected_away():
    x=evaluate(Circuit(),200,10)
    assert x["circuit_aware"]["unconditional_average_fidelity"]==pytest.approx(x["assumed_survival_probability"]*x["circuit_aware"]["average_fidelity_given_survival"])

@pytest.mark.parametrize("duration",[0,.01,1,10])
def test_memory_distribution(duration):
    w=memory_weights(Circuit(),duration)
    assert w.sum()==pytest.approx(1)
    assert np.min(w)>=0
    b=math.exp(-duration/NUCLEAR_T1_S)
    assert w[1]+w[3]==pytest.approx((1-b)/2)

@pytest.mark.parametrize("field",["p_prep","p_single","p_two","p_readout","gate_loss_probability"])
@pytest.mark.parametrize("value",[-.1,1.1,float("nan")])
def test_invalid_probability(field,value):
    with pytest.raises(ValueError):replace(Circuit(),**{field:value})

@pytest.mark.parametrize("field",["h_s","ms_s","prep_s","measure_s"])
@pytest.mark.parametrize("value",[0,-1,float("inf")])
def test_invalid_duration(field,value):
    with pytest.raises(ValueError):replace(Circuit(),**{field:value})

@pytest.mark.parametrize("field",["local_overhead_s","nuclear_decay_s_inv","pure_dephasing_s_inv","control_loss_s_inv","storage_loss_s_inv"])
@pytest.mark.parametrize("value",[-1,float("nan")])
def test_invalid_rate(field,value):
    with pytest.raises(ValueError):replace(Circuit(),**{field:value})

def test_invalid_code_and_layout():
    with pytest.raises(ValueError):Circuit(code="uncoded")
    with pytest.raises(ValueError):Circuit(layout="bad")

def test_output_files(tmp_path):
    s=run(tmp_path,200,10)
    assert s["species"]=="229Th3+"
    assert len(s["cases"])==11
    assert {x.name for x in tmp_path.iterdir()}=={"syndrome_circuit_summary.json","circuit_comparison.csv","single_fault_audit.csv","schedule.csv"}
    assert json.loads((tmp_path/"syndrome_circuit_summary.json").read_text())["species"]==SPECIES
