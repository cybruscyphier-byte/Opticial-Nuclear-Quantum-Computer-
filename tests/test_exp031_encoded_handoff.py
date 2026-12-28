from dataclasses import replace
from math import comb
import itertools
import numpy as np
import pytest
from th229_qccd.exp031_encoded_handoff import (
    CODES, Noise, Experiment, commutes, labels, pauli_table, physical_observation,
    syndrome_kernel, decode_table, evaluate, sample, inherited_physical, integrated, run
)

IDEAL=Noise((1.,0.,0.,0.),0.,1.,0.,0.,0.,0.)

@pytest.mark.parametrize("code",CODES.values(),ids=CODES.keys())
def test_valid_stabilizer(code):
    assert all(commutes(a,b) for a,b in itertools.combinations(code.stabilizers,2))
    assert all(commutes(g,l) for g in code.stabilizers for l in (code.logical_x,code.logical_z))
    assert not commutes(code.logical_x,code.logical_z)
    assert labels(code,code.logical_x)==(0,1)
    assert labels(code,code.logical_z)==(0,2)

@pytest.mark.parametrize("code",CODES)
def test_pauli_table_uniform_classes(code):
    c=CODES[code]
    e,s,l=pauli_table(code)
    assert len(e)==4**c.n
    counts=np.bincount(s*4+l,minlength=4*2**len(c.stabilizers))
    assert np.all(counts==counts[0])

def test_five_single_errors_have_unique_syndromes():
    code=CODES["five"]
    s=[labels(code,"I"*i+p+"I"*(4-i))[0] for i in range(5) for p in "XYZ"]
    assert sorted(s)==list(range(1,16))

@pytest.mark.parametrize("code",CODES)
@pytest.mark.parametrize("strategy",["correct","detect"])
def test_ideal_identity(code,strategy):
    x=evaluate(Experiment(code,IDEAL,strategy))
    assert x["accepted_probability"]==pytest.approx(1)
    assert x["strict_success_probability"]==pytest.approx(1)
    assert x["logical_error_given_accept"]==pytest.approx(0)

@pytest.mark.parametrize("p",[.001,.03,.19,.4])
@pytest.mark.parametrize("code,index",[("bit3",1),("phase3",2)])
def test_repetition_corrects_matching_error(p,code,index):
    w=[1-p,0.,0.,0.];w[index]=p
    x=evaluate(Experiment(code,replace(IDEAL,pauli=tuple(w))))
    assert x["logical_error_given_accept"]==pytest.approx(3*p*p-2*p**3,abs=1e-13)

@pytest.mark.parametrize("p",[.01,.1,.3])
def test_bit_repetition_does_not_correct_phase(p):
    x=evaluate(Experiment("bit3",replace(IDEAL,pauli=(1-p,0.,p,0.))))
    assert x["logical_error_given_accept"]==pytest.approx((1-(1-2*p)**3)/2,abs=1e-13)

@pytest.mark.parametrize("p",[.001,.03,.1])
def test_five_corrects_single_arbitrary_pauli(p):
    x=evaluate(Experiment("five",replace(IDEAL,pauli=(1-p,p/3,p/3,p/3))))
    assert x["logical_error_given_accept"]<=1-(1-p)**5-5*p*(1-p)**4+1e-12
    assert x["residual_syndrome_probability_given_accept"]==pytest.approx(0)

@pytest.mark.parametrize("e",[0.,.01,.15,.4,.8,1.])
def test_five_corrects_up_to_two_located_erasures(e):
    x=evaluate(Experiment("five",replace(IDEAL,erasure_probability=e)))
    expected=sum(comb(5,k)*e**k*(1-e)**(5-k) for k in range(3))
    assert x["accepted_probability"]==pytest.approx(expected)
    if e<1: assert x["logical_error_given_accept"]==pytest.approx(0,abs=1e-12)
    else: assert x["logical_error_given_accept"] is None

@pytest.mark.parametrize("e,d,f",[(0,0,0),(1,1,1),(.1,.8,.04),(.3,0,0)])
def test_erasure_instrument(e,d,f):
    a=physical_observation(replace(IDEAL,erasure_probability=e,flag_efficiency=d,false_flag_probability=f))
    flag=e*d+(1-e)*f
    assert a.sum()==pytest.approx(1)
    assert a[1]==pytest.approx(np.full(4,flag/4))
    assert a[0]==pytest.approx(np.array([(1-e)*(1-f),0,0,0])+e*(1-d)/4)

@pytest.mark.parametrize("r",[0,2,4])
@pytest.mark.parametrize("p",[0,.02,.5,1.])
def test_syndrome_kernel(r,p):
    k=syndrome_kernel(r,p)
    assert k.sum(axis=1)==pytest.approx(np.ones(2**r))
    assert k.diagonal()==pytest.approx(np.full(2**r,(1-p)**r))

@pytest.mark.parametrize("code",CODES)
@pytest.mark.parametrize("strategy",["correct","detect"])
def test_probability_partition(code,strategy):
    x=evaluate(Experiment(code,Noise(),strategy))
    assert x["accepted_probability"]+x["postcommit_abort_probability"]==pytest.approx(1)
    assert x["flag_abort_probability"]+x["syndrome_abort_probability"]==pytest.approx(x["postcommit_abort_probability"])
    assert sum(x["logical_weights_given_accept"])==pytest.approx(1)
    assert x["unconditional_logical_average_fidelity"]==pytest.approx(x["accepted_probability"]*x["logical_average_fidelity_given_accept"])
    assert x["strict_success_probability"]<=x["unconditional_logical_entanglement_fidelity"]+1e-12

def test_detection_strategy_rejects_nonzero_syndrome():
    p=.03
    x=evaluate(Experiment("bit3",replace(IDEAL,pauli=(1-p,p,0,0)),"detect"))
    assert x["accepted_probability"]==pytest.approx((1-p)**3+p**3)
    assert x["logical_error_given_accept"]==pytest.approx(p**3/x["accepted_probability"])

def test_syndrome_noise_residual():
    p=.02
    x=evaluate(Experiment("five",replace(IDEAL,syndrome_bit_error=p)))
    assert x["residual_syndrome_probability_given_accept"]==pytest.approx(1-(1-p)**4)
    assert x["logical_error_given_accept"]==pytest.approx(0)

@pytest.mark.parametrize("code",CODES)
def test_monte_carlo_matches_exact(code):
    cfg=Experiment(code)
    a=evaluate(cfg);b=sample(cfg,30000,123)
    assert b["accepted_fraction"]==pytest.approx(a["accepted_probability"],abs=.012)
    assert b["logical_error_given_accept"]==pytest.approx(a["logical_error_given_accept"],abs=.012)
    assert b["residual_syndrome_given_accept"]==pytest.approx(a["residual_syndrome_probability_given_accept"],abs=.012)

@pytest.mark.parametrize("field",["erasure_probability","flag_efficiency","false_flag_probability","syndrome_bit_error","syndrome_data_depolarization","logical_output_depolarization"])
@pytest.mark.parametrize("value",[-.01,1.01,float("nan")])
def test_invalid_probability(field,value):
    with pytest.raises(ValueError):replace(IDEAL,**{field:value})

@pytest.mark.parametrize("field,value",[("code","bad"),("strategy","bad"),("flag_limit",-1),("flag_limit",6),("flag_limit",1.5),("flag_limit",True)])
def test_invalid_config(field,value):
    with pytest.raises(ValueError):replace(Experiment(),**{field:value})

@pytest.mark.parametrize("depth",[0,1,2])
def test_integrated_budget(depth):
    x=inherited_physical(depth=depth)
    assert sum(x["pauli"])==pytest.approx(1)
    assert sum(x["distribution"])==pytest.approx(1)
    a=integrated(Experiment("uncoded"),depth=depth,physical=x)
    b=integrated(Experiment("five"),depth=depth,physical=x)
    assert b["precommit_ready_probability"]<=a["precommit_ready_probability"]+1e-12
    assert b["precommit_timeout_probability"]+b["destination_accepted_probability"]+b["overall_postcommit_abort_probability"]==pytest.approx(1)

def test_output_files(tmp_path):
    s=run(tmp_path,runs=1000)
    assert len(s["cases"])==88
    assert len(s["purification_handoff"])==20
    assert {p.name for p in tmp_path.iterdir()}=={"encoded_summary.json","logical_cases.csv","physical_error_sweep.csv","erasure_sweep.csv","purified_encoded_handoff.csv"}
