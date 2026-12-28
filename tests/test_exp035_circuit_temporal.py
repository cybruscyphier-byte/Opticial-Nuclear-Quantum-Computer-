from dataclasses import replace
import itertools
import json
import numpy as np
import pytest
from th229_qccd.exp034_flag_ancilla import (
    FlagCircuit,exact_distribution,decoders as one_decoders,metrics as one_metrics,
    schedule,signature,NS,exposure)
from th229_qccd.exp035_circuit_temporal import (
    Experiment,D,DECODERS,SPECIES,validate_kernel,transition_matrices,initial_prior,
    normalize,update,predict_prior,decode,filter_record,advance_records,simulate,
    exact_one_round,run)

IDEAL=FlagCircuit(p_prep=0,p_single=0,p_two=0,p_readout=0,flag_readout_error=0,
    nuclear_decay_s_inv=0,pure_dephasing_s_inv=0,control_loss_s_inv=0,storage_loss_s_inv=0)

@pytest.fixture(scope="module")
def kernel():
    return exact_distribution(FlagCircuit())

def sparse_kernel(entries):
    k=np.zeros((NS,4,NS,NS))
    for s,l,o,f,p in entries:k[s,l,o,f]=p
    return k

def test_thorium_species():
    assert SPECIES=="229Th3+"

def test_transition_rows_stochastic(kernel):
    m=transition_matrices(kernel)
    assert m.shape==(NS,NS,D,D)
    assert m.sum(axis=(0,1,3))==pytest.approx(np.ones(D))
    assert m.min()>=0

def test_clean_state_matches_exp034(kernel):
    m=transition_matrices(kernel)
    assert m[:,:,0,:].transpose(2,0,1)==pytest.approx(kernel.reshape(D,NS,NS))

@pytest.mark.parametrize("previous",[0,1,4,17,63])
def test_transition_index_relation(kernel,previous):
    m=transition_matrices(kernel)
    for s,l,o,f in [(0,0,0,0),(3,2,4,1),(15,3,15,15)]:
        target=previous^(4*s+l)
        assert m[o^(previous//4),f,previous,target]==pytest.approx(kernel[s,l,o,f])

def test_prior_data_error_changes_syndrome_not_flags():
    ops=schedule(FlagCircuit())
    for x,z in itertools.product(range(32),repeat=2):
        s,l,o,f,_=signature(ops,0,x,z)
        assert s==o and f==0

@pytest.mark.parametrize("flagged",[False,True])
def test_ideal_rounds(flagged):
    cfg=Experiment(replace(IDEAL,flagged=flagged),3)
    result=simulate(cfg,200,10)
    for r in result["rows"]:
        assert r["survival_probability"]==pytest.approx(1)
        for k in DECODERS:
            assert r["decoders"][k]["strict_success_given_survival"]==1
            assert r["decoders"][k]["unconditional_average_fidelity"]==1

def test_exact_one_round_matches_previous(kernel):
    cfg=FlagCircuit()
    exact=exact_one_round(kernel)
    frames=one_decoders(cfg,kernel)
    assert exact["full_history"]==pytest.approx(one_metrics(cfg,kernel,frames["flag_aware"])["strict_success_given_accept"])
    assert exact["syndrome_history"]==pytest.approx(one_metrics(cfg,kernel,frames["ignore_flags"])["strict_success_given_accept"])
    assert exact["latest_record"]==exact["full_history"]

def test_first_round_same_as_latest(kernel):
    r=simulate(Experiment(rounds=1),2000,20,kernel)["rows"][0]
    assert r["decoders"]["full_history"]==r["decoders"]["latest_record"]

def test_first_round_monte_carlo_exact(kernel):
    r=simulate(Experiment(rounds=1),30000,321,kernel)["rows"][0]
    exact=exact_one_round(kernel)
    for name in DECODERS:
        assert r["decoders"][name]["strict_success_given_survival"]==pytest.approx(exact[name],abs=.012)
        assert r["decoders"][name]["posterior_expected_strict_success"]==pytest.approx(exact[name],abs=.012)

def test_exact_two_round_enumeration():
    entries=[(0,0,0,0,.6),(1,0,0,1,.2),(2,1,1,0,.2)]
    k=sparse_kernel(entries);records=[(0,1),(1,0)]
    mass=np.zeros(D)
    for a,b in itertools.product(entries,repeat=2):
        sa,la,oa,fa,pa=a
        sb,lb,ob,fb,pb=b
        if (oa,fa)==records[0] and (ob^sa,fb)==records[1]:
            mass[4*(sa^sb)+(la^lb)]+=pa*pb
    assert filter_record(k,records)==pytest.approx(mass/mass.sum())

def test_flag_information_disambiguates():
    k=sparse_kernel([(0,0,0,0,.6),(0,1,0,1,.4)])
    assert decode(filter_record(k,[(0,1)]))==1
    assert decode(filter_record(k,[(0,1)],"syndrome_history"))==0
    assert filter_record(k,[(0,1),(0,1)])[0]==pytest.approx(1)

def test_latest_discards_previous_record():
    k=sparse_kernel([(0,0,0,0,.6),(0,1,0,1,.4)])
    a=filter_record(k,[(0,1),(0,0)],"full_history")
    b=filter_record(k,[(0,1),(0,0)],"latest_record")
    assert decode(a)==1
    assert decode(b)==0

def test_deterministic_syndrome_accumulation():
    k=sparse_kernel([(2,3,0,0,1.)])
    x=filter_record(k,[(0,0),(2,0)])
    assert x[0]==pytest.approx(1)
    r=simulate(Experiment(IDEAL,4),50,2,k)
    assert all(a["decoders"]["full_history"]["strict_success_given_survival"]==1 for a in r["rows"])

def test_batch_matches_record_filter(kernel):
    m=transition_matrices(kernel)
    p=np.broadcast_to(initial_prior(),(3,D))
    o=np.array([0,1,2]);f=np.array([0,1,0])
    result=advance_records(p,m,o,f)
    for i in range(3):
        assert result[i]==pytest.approx(filter_record(kernel,[(int(o[i]),int(f[i]))]))

def test_invalid_observation():
    k=sparse_kernel([(0,0,0,0,1.)])
    with pytest.raises(ValueError):filter_record(k,[(1,0)])
    with pytest.raises(ValueError):filter_record(k,[(16,0)])
    with pytest.raises(ValueError):filter_record(k,[(0,0)],"oracle")
    with pytest.raises(ValueError):normalize(np.zeros(D))

@pytest.mark.parametrize("k",[np.zeros((2,2)),np.zeros((16,4,16,16)),np.full((16,4,16,16),np.nan)])
def test_invalid_kernel(k):
    with pytest.raises(ValueError):validate_kernel(k)

def test_negative_kernel():
    k=sparse_kernel([(0,0,0,0,1.1),(0,1,0,0,-.1)])
    with pytest.raises(ValueError):validate_kernel(k)

@pytest.mark.parametrize("rounds",[0,-1,True,1.5])
def test_invalid_rounds(rounds):
    with pytest.raises(ValueError):Experiment(rounds=rounds)

def test_invalid_config():
    with pytest.raises(ValueError):Experiment(circuit="bad")

@pytest.mark.parametrize("runs",[0,-1,True,1.5])
def test_invalid_runs(runs,kernel):
    with pytest.raises(ValueError):simulate(Experiment(),runs,1,kernel)

def test_reproducibility(kernel):
    c=Experiment(rounds=2)
    assert simulate(c,200,1,kernel)==simulate(c,200,1,kernel)

def test_survival_compounds_without_postselection(kernel):
    cfg=Experiment(rounds=3)
    x=simulate(cfg,500,10,kernel)
    e=exposure(cfg.circuit)
    for row in x["rows"]:
        t=row["round"]
        assert row["elapsed_s"]==pytest.approx(t*e["elapsed_s"])
        assert row["cumulative_two_ion_gates"]==t*e["two_ion_gates"]
        assert row["survival_probability"]==pytest.approx(e["assumed_survival_probability"]**t)
        for r in row["decoders"].values():
            assert r["unconditional_average_fidelity"]==pytest.approx(row["survival_probability"]*r["average_fidelity_given_survival"])
            assert r["unconditional_strict_success"]==pytest.approx(row["survival_probability"]*r["strict_success_given_survival"])

def test_complete_loss_zero_unconditional():
    c=Experiment(replace(IDEAL,gate_loss_probability=1.),2)
    for r in simulate(c,30,2)["rows"]:
        assert r["survival_probability"]==0
        assert r["decoders"]["full_history"]["unconditional_average_fidelity"]==0

def test_history_advantage_default(kernel):
    x=simulate(Experiment(),8000,3501,kernel)["rows"][-1]
    for name in DECODERS[1:]:
        p=x["paired_comparison"][name]
        assert p["strict_success_improvement"]>3*p["paired_mc_se"]

def test_bare_no_flag_history_same():
    c=Experiment(FlagCircuit(flagged=False),3)
    for row in simulate(c,1000,10)["rows"]:
        assert row["decoders"]["full_history"]==row["decoders"]["syndrome_history"]
        assert row["ever_flag_probability_given_survival"]==0

def test_output_files(tmp_path):
    s=run(tmp_path,150,10)
    assert s["species"]=="229Th3+"
    assert len(s["cases"])==10
    assert {p.name for p in tmp_path.iterdir()}=={"circuit_temporal_summary.json","temporal_circuit_comparison.csv"}
    assert json.loads((tmp_path/"circuit_temporal_summary.json").read_text())["species"]==SPECIES
