from dataclasses import replace
import json
import math

import numpy as np
import pytest
from scipy.stats import binom
from th229_qccd.exp024_receiver import Link,Transfer
from th229_qccd.exp025_teleportation import Memory,Protocol,bell_weights
from th229_qccd.exp026_resource_bank import Bank,ResourceModel
from th229_qccd.exp030_purification import (
    Operations,Purification,weights,werner,density,aged_weights,depol_pair,
    parity_round,dense_round,raw_resources,choose_round,initial_distribution,
    next_distribution,handoff_metrics,evaluate,sample_batch,run,
)


@pytest.mark.parametrize("field",["cnot_depolarization","basis_depolarization","readout_bit_error"])
@pytest.mark.parametrize("bad",[-.1,1.1,np.nan,np.inf])
def test_bad_operation_probability(field,bad):
    with pytest.raises(ValueError):Operations(**{field:bad})


@pytest.mark.parametrize("bad",[-1,np.nan,np.inf])
def test_bad_round_time(bad):
    with pytest.raises(ValueError):Operations(round_s=bad)


def test_invalid_memory():
    with pytest.raises(ValueError):Operations(memory=None)


@pytest.mark.parametrize("field",["extra_bit_error","extra_phase_error","extra_depolarization","target_fidelity"])
@pytest.mark.parametrize("bad",[-.01,1.01,np.nan,np.inf])
def test_bad_config_probability(field,bad):
    with pytest.raises(ValueError):Purification(**{field:bad})


@pytest.mark.parametrize("bad",[-1,1.5,True,13])
def test_bad_round_count(bad):
    with pytest.raises(ValueError):Purification(rounds=bad)


@pytest.mark.parametrize("field",["raw_age_slots","raw_attempts","register_size"])
@pytest.mark.parametrize("bad",[-1,1.5,True])
def test_bad_integer(field,bad):
    with pytest.raises(ValueError):Purification(**{field:bad})


def test_wrong_strategy():
    with pytest.raises(ValueError):Purification(strategy="wrong")


def test_wrong_bank():
    with pytest.raises(ValueError):Purification(bank=None)


def test_wrong_operations():
    with pytest.raises(ValueError):Purification(operations=None)


@pytest.mark.parametrize("bad",[[1,0,0],[1,1,0,0],[1.1,-.1,0,0],[np.nan,0,0,1]])
def test_invalid_bell_weights(bad):
    with pytest.raises(ValueError):weights(bad)


@pytest.mark.parametrize("f",[0,.25,.5,.8,1.])
def test_density_normalized(f):
    w=werner(f);r=density(w)
    assert np.trace(r)==pytest.approx(1.)
    assert np.linalg.eigvalsh(r).min()>=-1e-12
    assert bell_weights(r)==pytest.approx(w)


def ideal():
    return Operations(0,0,0,0,Memory(0,0))


@pytest.mark.parametrize("f",[.4,.5,.6,.7,.8,.9,.98,1.])
def test_bbpssw_formula(f):
    w=werner(f)
    r=parity_round(w,w,ideal(),"bit",twirl=True)
    q=(1-f)/3
    denom=f*f+2*f*q+5*q*q
    assert r["acceptance"]==pytest.approx(denom)
    assert r["fidelity"]==pytest.approx((f*f+q*q)/denom)


@pytest.mark.parametrize("basis",["bit","phase"])
@pytest.mark.parametrize("twirl",[False,True])
@pytest.mark.parametrize("ops",[ideal(),Operations(),Operations(.12,.04,.1,.2,Memory(.1,2.))])
def test_dense_reference(basis,twirl,ops):
    a=np.array([.77,.06,.15,.02]);b=np.array([.63,.12,.08,.17])
    r=parity_round(a,b,ops,basis,twirl)
    acc,w=dense_round(a,b,ops,basis,twirl)
    assert r["acceptance"]==pytest.approx(acc,abs=1e-10)
    assert r["weights"]==pytest.approx(w,abs=1e-10)


def test_default_second_pair_ages_same():
    a=werner(.8);p=Operations(round_s=.2)
    r=parity_round(a,operations=p)
    b=parity_round(a,a,p)
    assert r["weights"]==pytest.approx(b["weights"])
    assert r["acceptance"]==pytest.approx(b["acceptance"])


@pytest.mark.parametrize("basis",["bit","phase"])
def test_perfect_pair_ideal_survives(basis):
    r=parity_round([1,0,0,0],operations=ideal(),basis=basis)
    assert r["acceptance"]==pytest.approx(1.)
    assert r["weights"]==pytest.approx([1,0,0,0])


def test_bit_parity_deterministic_reject():
    r=parity_round([1,0,0,0],[0,1,0,0],ideal())
    assert r["acceptance"]==0
    assert r["weights"] is None


def test_phase_parity_deterministic_reject():
    r=parity_round([1,0,0,0],[0,0,1,0],ideal(),basis="phase")
    assert r["acceptance"]==0


def test_phase_check_purifies_phase_noise():
    w=[.8,0,.2,0]
    a=parity_round(w,w,ideal(),"bit")
    b=parity_round(w,w,ideal(),"phase")
    assert b["fidelity"]>w[0]
    assert a["fidelity"]<w[0]
    assert b["acceptance"]==pytest.approx(.8**2+.2**2)


def test_gate_depol_uniform_pairs():
    p=replace(ideal(),cnot_depolarization=1.)
    r=parity_round([1,0,0,0],operations=p)
    assert r["acceptance"]==pytest.approx(.5)
    assert r["weights"]==pytest.approx([.25]*4)


def test_readout_false_agreement():
    p=replace(ideal(),readout_bit_error=.1)
    r=parity_round([1,0,0,0],[0,1,0,0],p)
    assert r["acceptance"]==pytest.approx(.18)
    assert r["false_fraction_given_accept"]==pytest.approx(1.)


def test_random_readout_acceptance_half():
    r=parity_round(werner(.8),operations=replace(ideal(),readout_bit_error=.5))
    assert r["acceptance"]==pytest.approx(.5)


def test_age_degrades_perfect_bell():
    assert aged_weights([1,0,0,0],Memory(0,1.),.5)[0]<1.


def test_depol_pair():
    assert depol_pair([1,0,0,0],1)==pytest.approx([.25]*4)


def test_adaptive_selects_phase_for_phase_noise():
    c=replace(Purification(),operations=ideal())
    k,r=choose_round([.8,0,.2,0],c,0)
    assert k=="phase"


def test_raw_resource_prior_excludes_teleportation_operations():
    a=Purification(extra_bit_error=0,extra_phase_error=0)
    p=replace(a.bank.protocol,local_depolarizing_probability=.8,x_bit_error=.3,z_bit_error=.4)
    b=replace(a,bank=replace(a.bank,protocol=p))
    assert raw_resources(a)["weights"]==pytest.approx(raw_resources(b)["weights"])


def test_raw_false_herald_presence_screen():
    p=replace(Protocol(),false_herald_probability=.1,false_resource_output_fraction=.0)
    c=Purification(bank=replace(Bank(),protocol=p),extra_bit_error=0,extra_phase_error=0)
    m=ResourceModel(c.bank)
    r=raw_resources(c,m)
    assert r["usable_probability"]==pytest.approx(m.true)
    assert r["herald_probability"]>r["usable_probability"]


def test_no_raw_resource():
    l=Link(transmission=0)
    p=replace(Protocol(),link=Transfer(l,l),false_herald_probability=0.)
    c=Purification(bank=replace(Bank(),protocol=p))
    r=evaluate(c)
    assert r["raw"]["usable_probability"]==0
    assert r["rows"]==[]
    assert r["selected_depth"] is None


def test_false_only_raw_resources_mixed():
    l=Link(transmission=0)
    p=replace(Protocol(),link=Transfer(l,l),false_herald_probability=1.,false_resource_output_fraction=.5)
    c=Purification(bank=replace(Bank(),protocol=p))
    r=raw_resources(c)
    assert r["usable_probability"]==pytest.approx(.5)
    assert r["weights"]==pytest.approx([.25]*4)


@pytest.mark.parametrize("p",[0.,.1,.5,1.])
@pytest.mark.parametrize("capacity",[2,10,20])
def test_initial_distribution_matches_binomial_cap(p,capacity):
    r=initial_distribution(10,p,capacity)
    assert r.sum()==pytest.approx(1.)
    expected=np.zeros(capacity+1)
    for k in range(11):expected[min(k,capacity)]+=binom.pmf(k,10,p)
    assert r==pytest.approx(expected)


@pytest.mark.parametrize("p",[0.,.2,.5,1.])
def test_round_distribution_deterministic_inventory(p):
    d=np.zeros(8);d[-1]=1
    out=next_distribution(d,p)
    assert out==pytest.approx(binom.pmf(np.arange(4),3,p))


def test_distribution_loses_odd_pair():
    d=np.zeros(4);d[-1]=1
    assert next_distribution(d,1.)==pytest.approx([0,1])


def test_yield_cost_recurrence():
    r=evaluate()
    for before,after in zip(r["rows"],r["rows"][1:]):
        assert after["asymptotic_yield_per_raw"]==pytest.approx(before["asymptotic_yield_per_raw"]*after["acceptance"]/2)
        assert after["expected_raw_pairs_per_output"]==pytest.approx(2*before["expected_raw_pairs_per_output"]/after["acceptance"])
        assert after["batch_mean_output_pairs"]<=before["batch_mean_output_pairs"]/2+1e-12


def test_ideal_round_yield_exact():
    c=replace(Purification(),operations=ideal(),rounds=3,raw_attempts=32,bank=replace(Bank(),capacity=32))
    r=evaluate(c,{"weights":[1,0,0,0],"usable_probability":1.,"herald_probability":1.,"slot_s":.05})
    assert r["rows"][-1]["batch_mean_output_pairs"]==pytest.approx(4.)
    assert r["rows"][-1]["batch_probability_enough"]==pytest.approx(1.)
    assert r["rows"][-1]["expected_raw_pairs_per_output"]==pytest.approx(8.)


def test_finite_bank_cannot_supply_register():
    c=replace(Purification(),bank=replace(Bank(),capacity=2),register_size=4)
    r=evaluate(c)
    assert all(x["batch_probability_enough"]==0 for x in r["rows"])
    assert r["selected_depth"] is None


def test_conditional_resource_quality_not_delivery_probability():
    r=evaluate()
    assert r["rows"][-1]["bell_fidelity"]>r["rows"][0]["bell_fidelity"]
    assert r["rows"][-1]["batch_probability_enough"]<r["rows"][0]["batch_probability_enough"]


def test_register_erasure_factor():
    r=evaluate()
    row=r["rows"][0]
    assert row["batch_full_register_probability"]==pytest.approx(row["batch_probability_enough"]*(1-Protocol().postcommit_erasure)**4)
    assert row["batch_unconditional_register_ghz_fidelity"]==pytest.approx(row["batch_full_register_probability"]*row["register_ghz_fidelity"])


def test_target_selection_valid():
    c=Purification()
    r=evaluate(c)
    selected=r["rows"][r["selected_depth"]]
    assert selected["bell_fidelity"]>=c.target_fidelity
    assert selected["batch_probability_enough"]>0


def test_perfect_teleport_local_idle():
    p=replace(Protocol(),x_bit_error=0,z_bit_error=0,local_depolarizing_probability=0,data_memory=Memory(0,0))
    c=Purification(bank=replace(Bank(),protocol=p))
    m=handoff_metrics([1,0,0,0],c)
    assert m["teleportation_average_fidelity"]==pytest.approx(1.)
    assert m["register_ghz_fidelity"]==pytest.approx(1.)


def test_mc_matches_exact_batch():
    c=Purification();r=evaluate(c);m=sample_batch(c,r,20000,3)
    for a,b in zip(r["rows"],m):
        assert abs(a["batch_probability_enough"]-b["mc_probability_enough"])<.02
        assert abs(a["batch_mean_output_pairs"]-b["mc_mean_output_pairs"])<.2


def test_mc_reproducible():
    c=Purification();r=evaluate(c)
    assert sample_batch(c,r,100,1)==sample_batch(c,r,100,1)


@pytest.mark.parametrize("bad",[0,-1,1.5,True])
def test_invalid_runs(bad):
    c=Purification()
    with pytest.raises(ValueError):sample_batch(c,evaluate(c),bad)


def test_outputs(tmp_path):
    r=run(tmp_path,runs=10)
    assert len(r["cases"])==16
    assert len(r["werner_sweep"])==40
    assert len(r["gate_sweep"])==35
    assert len(r["register_sweep"])==25
    assert set(p.name for p in tmp_path.iterdir())=={"purification_summary.json","purification_cases.csv","werner_sweep.csv","gate_error_sweep.csv","register_yield_sweep.csv","nominal_batch_mc.csv"}
    assert json.loads((tmp_path/"purification_summary.json").read_text())["monte_carlo_runs"]==10
