from dataclasses import replace
import json, csv, math
import numpy as np
import pytest
from th229_qccd.exp039_advanced_rb import (
    Settings, I, I4, S, HAD, TARGET, GATES, GS, SPECIES, key, group, superop,
    unitary, damping, ms_channel, primitive_channels, compile_channels,
    depolarizing, direct_metrics, sequences, transport_channel,
    local_pair_channel, storage_channel, sequence_result, fit_decay, rb,
    simultaneous, readout_zero, run)
from th229_qccd.exp038_chain_junction import Chain
from th229_qccd.exp022_entanglement import X,Z

@pytest.fixture(scope="module")
def full():
    us,parents,lookup=group()
    ch,dur,counts=compile_channels(parents,[unitary(u) for u in GATES],[.1,.1,0,0,.2])
    return us,parents,lookup,ch,dur,counts

def test_species():
    assert SPECIES=="229Th3+"

def test_group_size(full):
    us,parents,lookup,*_=full
    assert len(us)==len(parents)==len(lookup)==11520

def test_single_group():
    assert len(group((HAD,S))[0])==24

@pytest.mark.parametrize("phase",[0,.1,1.,math.pi,-math.pi/2])
def test_global_phase(phase):
    assert key(TARGET)==key(np.exp(1j*phase)*TARGET)

def test_group_unitarity(full):
    us=full[0]
    assert np.max(abs(us@us.conj().transpose(0,2,1)-I4))<1e-10

def test_all_inverses(full):
    us,_,lookup,*_=full
    for u in us:
        assert key(u.conj().T) in lookup

def test_compiler_counts_and_timing(full):
    us,parents,lookup,ch,dur,counts=full
    assert counts.min()==0
    assert dur==pytest.approx(counts@np.array([.1,.1,0,0,.2]))
    for k in (0,1,10,900,11519):
        assert ch[k]==pytest.approx(unitary(us[k]),abs=1e-11)

def test_identity_superop():
    assert superop(lambda a:a)==pytest.approx(np.eye(16))

def test_unitary_superop():
    u=TARGET
    assert (unitary(u)@GS.ravel()).reshape(4,4)==pytest.approx(u@GS@u.conj().T)

def test_direct_ideal(full):
    us,_,_,ch,*_=full
    r=direct_metrics(us,ch)
    assert r["mean_unconditional_fidelity"]==pytest.approx(1)
    assert r["mean_survival"]==pytest.approx(1)

@pytest.mark.parametrize("p,s",[(.98,1),(.75,.8),(0,.5),(1,0)])
def test_direct_depolarizing(p,s):
    u=np.array([I4,TARGET])
    ch=depolarizing(p,s)@np.array([unitary(x) for x in u])
    r=direct_metrics(u,ch)
    assert r["mean_unconditional_fidelity"]==pytest.approx(s*(1+3*p)/4)
    assert r["mean_survival"]==pytest.approx(s)

@pytest.mark.parametrize("p,s",[(-1,1),(1,1.01)])
def test_bad_depolarization(p,s):
    with pytest.raises(ValueError):depolarizing(p,s)

@pytest.mark.parametrize("m",[0,1,4,32])
def test_ideal_inverse(full,m):
    us,_,lookup,ch,dur,_=full
    ids=np.random.default_rng(14).integers(len(us),size=m)
    r,t=sequence_result(ids,us,lookup,ch,dur)
    assert r==pytest.approx(GS,abs=1e-10)
    assert t>=0

def test_interleave_inverse(full):
    us,_,lookup,ch,dur,_=full
    r,_=sequence_result([12,133,1800],us,lookup,ch,dur,interleave=(TARGET,unitary(TARGET),.2))
    assert r==pytest.approx(GS,abs=1e-10)

@pytest.mark.parametrize("m",[0,1,4,8])
def test_analytic_depolarization(full,m):
    us,_,lookup,ch,dur,_=full
    p=.95;s=.97
    noisy=depolarizing(p,s)@ch
    r,_=sequence_result(np.arange(1,m+1),us,lookup,noisy,dur)
    assert np.trace(r).real==pytest.approx(s**(m+1))
    assert r[0,0].real==pytest.approx(s**(m+1)*(.25+.75*p**(m+1)))

@pytest.mark.parametrize("every,m,cnt",[(False,0,1),(False,3,1),(True,0,0),(True,3,3)])
def test_insertion_count(full,every,m,cnt):
    us,_,lookup,ch,dur,_=full
    ids=np.arange(1,m+1)
    _,base=sequence_result(ids,us,lookup,ch,dur)
    r,t=sequence_result(ids,us,lookup,ch,dur,insert=.9*np.eye(16),insert_time=.1,every=every)
    assert np.trace(r)==pytest.approx(.9**cnt)
    assert t-base==pytest.approx(.1*cnt)

def test_fit_known():
    m=np.array([0,1,2,4,8,16,32])
    fit=fit_decay(m,.7*.96**m+.2)
    assert fit["p"]==pytest.approx(.96,abs=1e-5)

def test_fit_flat_unidentifiable():
    assert fit_decay([0,1,2,4],[1,1,1,1])["p"] is None

def test_readout_flip():
    assert readout_zero(GS,.1)==pytest.approx(.81)
    assert readout_zero(.4*GS,.1)==pytest.approx(.4*.81)

def test_local_pair_map():
    a=unitary(X);b=unitary(Z)
    assert local_pair_channel(a,b)==pytest.approx(unitary(np.kron(X,Z)))

def test_local_pair_loss():
    a=.8*np.eye(4);b=.9*np.eye(4)
    assert local_pair_channel(a,b)==pytest.approx(.72*np.eye(16))

def test_damping_ground_invariant():
    assert damping(GS,.1,Settings())==pytest.approx(GS)

def test_ms_channel_physical():
    c,t=ms_channel()
    r=(c@GS.ravel()).reshape(4,4)
    assert 0<np.trace(r).real<1
    assert np.min(np.linalg.eigvalsh(r))>=-1e-10
    assert t>0

def test_primitives():
    c,t=primitive_channels()
    assert len(c)==len(t)==5
    assert t[2]==t[3]==0
    assert c[2]==pytest.approx(unitary(GATES[2]))
    for op in c:
        r=(op@GS.ravel()).reshape(4,4)
        assert 0<=np.trace(r).real<=1+1e-10
        assert np.min(np.linalg.eigvalsh(r))>=-1e-10

def test_transport_empty():
    op,t=transport_channel(replace(Chain(),cycles=0))
    assert t==0
    assert op==pytest.approx(np.eye(16))

def test_storage_map():
    ch,t=storage_channel()
    r=(ch@GS.ravel()).reshape(4,4)
    assert 0<np.trace(r).real<=1
    assert t==pytest.approx(.012)

def test_reproducible_sequences():
    a=sequences((0,2,4),4,15,24);b=sequences((0,2,4),4,15,24)
    for m in a:assert np.array_equal(a[m],b[m])

@pytest.mark.parametrize("lengths,samples,seed",[([1,1],2,0),([-1],2,0),([1],1,0),([1],True,0),([1],2,-1)])
def test_bad_sequences(lengths,samples,seed):
    with pytest.raises(ValueError):sequences(lengths,samples,seed,24)

def test_simultaneous_ideal():
    a=sequences((0,1,4),8,1,24);b=sequences((0,1,4),8,2,24)
    r=simultaneous(a,b)
    assert [x["joint_00"] for x in r]==pytest.approx([1,1,1])

def test_simultaneous_crosstalk():
    a=sequences((16,),32,1,24);b=sequences((16,),32,2,24)
    r=simultaneous(a,b,angle=.3)
    assert 0<=r[0]["joint_00"]<.98

def test_simultaneous_disturbance():
    a=sequences((16,),32,1,24);b=sequences((16,),32,2,24)
    r=simultaneous(a,b,disturbance=.8)[0]
    assert r["ion_a_zero"]==pytest.approx(1)
    assert r["ion_b_zero"]<.98

def test_rb_calibration(full):
    us,_,lookup,ch,dur,_=full
    s=sequences([0,1,2,4,8,16,32],3,1,len(us))
    r=rb(s,us,lookup,depolarizing(.98)@ch,dur,shots=0)
    assert r["fits"]["conditional_00"]["p"]==pytest.approx(.98,abs=2e-5)
    assert r["conditional_rb_error_proxy"]==pytest.approx(.015,abs=2e-5)

@pytest.mark.parametrize("kwargs",[
    {"h_time_s":-1},{"h_loss_s_inv":float("inf")},{"dephasing_s_inv":-1},
    {"nuclear_decay_s_inv":-1},{"ms_detuning_hz":float("nan")},{"ms_heating_quanta_s":-1},
    {"crosstalk_rad":float("inf")},{"readout_flip":1.1},{"storage_hold_s":-1},
    {"spectator_readout_contrast":-.1}])
def test_bad_settings(kwargs):
    with pytest.raises(ValueError):Settings(**kwargs)

def test_output(tmp_path):
    r=run(tmp_path,samples=4,shots=10)
    assert json.loads((tmp_path/"advanced_rb_summary.json").read_text())==r
    assert len(list(csv.DictReader((tmp_path/"two_qubit_rb.csv").open())))==56
    assert len(list(csv.DictReader((tmp_path/"simultaneous_rb.csv").open())))==21
    assert r["two_qubit_cliffords"]==11520

def test_expected_survivors_and_conditional(full):
    us,_,lookup,ch,dur,_=full
    seq=sequences([2],4,1,len(us))
    r=rb(seq,us,lookup,.5*ch,dur,shots=10)["rows"][0]
    assert r["survival"]==pytest.approx(.5**3)
    assert r["expected_surviving_shots"]==pytest.approx(5.)
    assert r["uniform_sequence_conditional_00"]==pytest.approx(1.)
