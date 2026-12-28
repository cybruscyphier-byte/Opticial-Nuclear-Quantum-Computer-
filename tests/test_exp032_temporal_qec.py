from dataclasses import replace
import itertools
import json
import math

import numpy as np
import pytest

from th229_qccd.exp018_coherence import NUCLEAR_T1_S
from th229_qccd.exp013_three_level import ELECTRONIC_7S_LIFETIME_S
from th229_qccd.exp031_encoded_handoff import CODES, Experiment, evaluate, inherited_physical
from th229_qccd.exp032_temporal_qec import (
    SPECIES, Cycle, cycle_noise, xor_convolve, transitions, likelihoods, update,
    decode, filter_record, simulate, run,
)

IDEAL=Cycle(rounds=3,nuclear_decay_s_inv=0,pure_dephasing_s_inv=0,
            extra_erasure_probability=0,flag_efficiency=1,false_flag_probability=0,
            syndrome_bit_error=0,syndrome_data_depolarization=0,
            logical_output_depolarization=0)

def test_thorium_anchors():
    assert SPECIES=="229Th3+"
    assert Cycle().nuclear_decay_s_inv==pytest.approx(1/NUCLEAR_T1_S)
    assert Cycle(manifold="control").electronic_loss_rate==pytest.approx(1/ELECTRONIC_7S_LIFETIME_S)

@pytest.mark.parametrize("code",CODES)
def test_ideal_memory(code):
    cfg=replace(IDEAL,code=code)
    n=cycle_noise(cfg)
    assert n.pauli==pytest.approx([1,0,0,0])
    assert n.erasure_probability==pytest.approx(0)
    x=simulate(cfg,200,10)
    for r in x["rows"]:
        assert r["temporal"]["conditional_logical_error"]==0
        assert r["snapshot"]["strict_success_probability"]==1

@pytest.mark.parametrize("t",[.001,.02,.6,2.])
def test_control_loss(t):
    cfg=replace(IDEAL,manifold="control",round_s=t)
    assert cycle_noise(cfg).erasure_probability==pytest.approx(1-math.exp(-t/ELECTRONIC_7S_LIFETIME_S))

@pytest.mark.parametrize("t",[.001,.02,1.])
def test_nuclear_twirl(t):
    cfg=replace(IDEAL,round_s=t,nuclear_decay_s_inv=1/NUCLEAR_T1_S,pure_dephasing_s_inv=.1)
    b=math.exp(-t/NUCLEAR_T1_S)
    c=math.exp(-t*(1/(2*NUCLEAR_T1_S)+.1))
    assert cycle_noise(cfg).pauli==pytest.approx([(1+2*c+b)/4,(1-b)/4,(1-2*c+b)/4,(1-b)/4],abs=1e-14)

def test_handoff_first_channel():
    cfg=replace(IDEAL,extra_erasure_probability=.1)
    h={"pauli":(.7,.1,.1,.1),"erasure_probability":.2}
    n=cycle_noise(cfg,h)
    assert n.pauli==pytest.approx(h["pauli"])
    assert n.erasure_probability==pytest.approx(.28)

@pytest.mark.parametrize("n",[1,4,16,64])
def test_xor_convolution(n):
    rng=np.random.default_rng(n)
    a=rng.random(n);a/=a.sum()
    b=rng.random(n);b/=b.sum()
    expected=np.array([sum(a[j]*b[i^j] for j in range(n)) for i in range(n)])
    assert xor_convolve(a,b)==pytest.approx(expected)
    assert xor_convolve(np.stack([a,a]),b)==pytest.approx(np.stack([expected,expected]))

@pytest.mark.parametrize("code",CODES)
def test_probabilities(code):
    cfg=replace(Cycle(),code=code)
    table=transitions(cfg,cycle_noise(cfg))
    lk=likelihoods(cfg)
    assert table.sum()==pytest.approx(1)
    assert np.min(table)>=0
    assert lk.sum(axis=0)==pytest.approx(np.ones(table.shape[1]))

def test_update_manual():
    p=np.array([.8,.1,.09,.01])
    q=np.array([.7,.1,.1,.1])
    lk=np.array([.9,.8,.1,.2])
    w=np.array([sum(p[j]*q[i^j] for j in range(4))*lk[i] for i in range(4)])
    assert update(p,q,lk)==pytest.approx(w/w.sum())

def test_impossible_update():
    with pytest.raises(ValueError):update([1,0],[1,0],[0,1])

def test_decoder_marginal_then_syndrome():
    a=np.array([[.25,.3,0,0,.25,.2,0,0]])
    # Tie in marginal logical class, choose first. Syndrome 0 tie chosen.
    assert decode(a).tolist()==[0]
    assert decode(np.array([[.1,.3,0,0,.45,.15,0,0]])).tolist()==[4]

def test_history_disambiguates_measurement_noise():
    cfg=replace(IDEAL,code="bit3",syndrome_bit_error=.15,syndrome_data_depolarization=.05)
    records=[(0,1),(0,1),(0,1)]
    a=filter_record(cfg,records)
    b=filter_record(cfg,records,temporal=False)
    assert a.reshape(-1,4)[1].sum()>b.reshape(-1,4)[1].sum()

def test_exact_two_round_bruteforce():
    cfg=replace(IDEAL,code="bit3",syndrome_bit_error=.12,syndrome_data_depolarization=.07)
    q=transitions(cfg,cycle_noise(cfg))[0]
    lk=likelihoods(cfg)
    records=[(0,1),(0,2)]
    exact=np.zeros(len(q))
    for a,b in itertools.product(range(len(q)),repeat=2):
        exact[a^b]+=q[a]*lk[1,a]*q[b]*lk[2,a^b]
    assert filter_record(cfg,records)==pytest.approx(exact/exact.sum())

def test_record_abort_and_invalid():
    assert filter_record(IDEAL,[(7,0)]) is None
    with pytest.raises(ValueError): filter_record(IDEAL,[(32,0)])
    with pytest.raises(ValueError): filter_record(IDEAL,[(0,16)])
    with pytest.raises(ValueError): filter_record(IDEAL,[(0,0)]*4)

@pytest.mark.parametrize("code",CODES)
def test_single_round_matches_exp031(code):
    cfg=replace(Cycle(),code=code,rounds=1,syndrome_bit_error=0)
    x=simulate(cfg,30000,321)["rows"][0]["temporal"]
    ref=evaluate(Experiment(code,cycle_noise(cfg)))
    assert x["accepted_probability"]==pytest.approx(ref["accepted_probability"],abs=.006)
    assert x["conditional_logical_error"]==pytest.approx(ref["logical_error_given_accept"],abs=.007)

@pytest.mark.parametrize("code",CODES)
def test_identical_one_round_decoders(code):
    x=simulate(replace(Cycle(),code=code,rounds=1),500,123)["rows"][0]
    assert x["temporal"]==x["snapshot"]
    assert x["paired_logical_error_improvement"]==0

def test_temporal_advantage_default():
    x=simulate(Cycle(),8000,3201)["rows"][-1]
    assert x["paired_logical_error_improvement"]>3*x["paired_improvement_mc_se"]
    assert x["temporal"]["conditional_logical_error"]<x["snapshot"]["conditional_logical_error"]

def test_absorbing_abort():
    cfg=replace(IDEAL,extra_erasure_probability=1)
    x=simulate(cfg,20,10)
    for r in x["rows"]:
        assert r["postcommit_abort_probability"]==1
        assert r["temporal"]["conditional_logical_error"] is None
        assert r["temporal"]["unconditional_average_fidelity"]==0

def test_finite_bank_and_first_round_only():
    h=inherited_physical(depth=3)
    cfg=replace(Cycle(),rounds=2)
    x=simulate(cfg,300,12,h)
    r=x["rows"][-1]
    assert r["precommit_ready_probability"]==pytest.approx(sum(h["distribution"][5:]))
    assert r["temporal"]["overall_average_fidelity_with_resource"]==pytest.approx(r["precommit_ready_probability"]*r["temporal"]["unconditional_average_fidelity"])
    assert x["initial_handoff_depth"]==3
    assert x["normal_cycle_noise"]!=x["first_cycle_noise"]

def test_reproducible_seed():
    cfg=replace(Cycle(),rounds=2)
    assert simulate(cfg,120,12)==simulate(cfg,120,12)

def test_time_and_survival():
    x=simulate(replace(Cycle(),code="uncoded",rounds=4),2000,11)
    rows=x["rows"]
    assert [r["elapsed_s"] for r in rows]==pytest.approx([.02,.04,.06,.08])
    assert all(a["postcommit_abort_probability"]<=b["postcommit_abort_probability"] for a,b in zip(rows,rows[1:]))

@pytest.mark.parametrize("field",["nuclear_decay_s_inv","pure_dephasing_s_inv","storage_loss_s_inv","control_loss_s_inv"])
@pytest.mark.parametrize("value",[-1,float("inf"),float("nan")])
def test_invalid_rate(field,value):
    with pytest.raises(ValueError):replace(Cycle(),**{field:value})

@pytest.mark.parametrize("field",["extra_erasure_probability","flag_efficiency","false_flag_probability","syndrome_bit_error","syndrome_data_depolarization","logical_output_depolarization"])
@pytest.mark.parametrize("value",[-.1,1.1,float("nan")])
def test_invalid_probability(field,value):
    with pytest.raises(ValueError):replace(Cycle(),**{field:value})

@pytest.mark.parametrize("field,value",[("code","bad"),("manifold","bad"),("rounds",0),("rounds",True),("rounds",2.5),("round_s",0),("round_s",float("inf")),("flag_limit",6),("flag_limit",-1)])
def test_invalid_config(field,value):
    with pytest.raises(ValueError):replace(Cycle(),**{field:value})

def test_output_files(tmp_path):
    s=run(tmp_path,200,5)
    assert s["species"]=="229Th3+"
    assert len(s["cases"])==11
    assert {p.name for p in tmp_path.iterdir()}=={"cycle_comparison.csv","temporal_qec_summary.json"}
    assert json.loads((tmp_path/"temporal_qec_summary.json").read_text())["encoding"]==s["encoding"]
