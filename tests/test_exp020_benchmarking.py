import math
import numpy as np
import pytest

from th229_qccd import exp020_benchmarking as m

GROUP=m.cliffords()
MULT,INV=m.group_tables(GROUP)
IDEAL=m.channels(GROUP,ideal=True)
X_INDEX=next(i for i,(u,_) in enumerate(GROUP) if m.clifford_key(u)==m.clifford_key(m.X))


def test_clifford_group_size_and_uniqueness():
    assert len(GROUP)==24
    assert len({m.clifford_key(u) for u,_ in GROUP})==24


def test_group_identity():
    assert np.array_equal(MULT[0],np.arange(24))
    assert np.array_equal(MULT[:,0],np.arange(24))


def test_all_inverses():
    for k in range(24):
        assert MULT[k,INV[k]]==0
        assert MULT[INV[k],k]==0


def test_all_rows_and_columns_permutations():
    for a in MULT:
        assert set(a)==set(range(24))
    for a in MULT.T:
        assert set(a)==set(range(24))


def test_group_associativity():
    for a in range(24):
        for b in range(24):
            assert np.array_equal(MULT[MULT[a,b],:],MULT[a,MULT[b,:]])


def test_global_phase_does_not_change_clifford_key():
    assert m.clifford_key(m.X)==m.clifford_key(np.exp(.37j)*m.X)


def test_nonclifford_rejected():
    with pytest.raises(ValueError): m.clifford_key(m.ideal_rotation(m.rz(math.pi/4)))


def test_every_compiler_sequence_matches_ideal():
    for u,seq in GROUP:
        v=m.I.copy()
        for r in seq:v=m.ideal_rotation(r)@v
        assert m.clifford_key(v)==m.clifford_key(u)


@pytest.mark.parametrize("interleave",[None,X_INDEX])
@pytest.mark.parametrize("length",[0,1,2,8,32,128])
def test_ideal_recovery(interleave,length):
    seq=np.random.default_rng(length).integers(0,24,length)
    out=m.sequence_result(seq,IDEAL,MULT,INV,interleave)
    assert out[m.G,m.G].real==pytest.approx(1,abs=1e-12)
    assert np.trace(out).real==pytest.approx(1,abs=1e-12)


def test_random_sequences_reproducible():
    a=m.random_sequences([0,8],8,229);b=m.random_sequences([0,8],8,229)
    assert np.array_equal(a[8],b[8])
    assert a[0].shape==(8,0)
    assert np.all((a[8]>=0)&(a[8]<24))


@pytest.mark.parametrize("p,s",[(1.,1.),(.98,1.),(.98,.99),(0.,.7)])
def test_synthetic_metrics_analytic(p,s):
    ch=[m.simple_noise(p,s)@c for c in IDEAL]
    d=m.direct_metrics(GROUP,ch)
    assert d["mean_clifford_fidelity"]==pytest.approx(s*(1+p)/2)
    assert d["mean_logical_survival"]==pytest.approx(s)
    assert d["mean_leakage"]==pytest.approx(1-s)
    assert d["seepage_from_loss"]==pytest.approx(0)


@pytest.mark.parametrize("p,s",[(.98,1.),(.98,.99),(.9,.95)])
@pytest.mark.parametrize("length",[0,1,8,32])
def test_synthetic_sequence_formula(p,s,length):
    ch=[m.simple_noise(p,s)@c for c in IDEAL]
    r=m.sequence_result(np.random.default_rng(length).integers(0,24,length),ch,MULT,INV)
    n=length+1 # synthetic noise even on compiled recovery identity
    assert r[m.G,m.G].real==pytest.approx(s**n*(1+p**n)/2)
    assert (r[m.G,m.G]+r[m.M,m.M]).real==pytest.approx(s**n)
    assert r[m.LOSS,m.LOSS].real==pytest.approx(1-s**n)


def test_interleaved_synthetic_formula():
    p=.98;s=.99;length=7
    ch=[m.simple_noise(p,s)@c for c in IDEAL]
    r=m.sequence_result(np.arange(length),ch,MULT,INV,X_INDEX)
    n=2*length+1
    assert r[m.G,m.G].real==pytest.approx(s**n*(1+p**n)/2)


def test_depolarizing_fit_recovers_p():
    ch=[m.simple_noise(.98)@c for c in IDEAL]
    r=m.benchmark(m.random_sequences([0,1,4,16,64,128],4),ch,MULT,INV)
    fit=m.summarize(r)
    assert fit["fits"]["true_zero"]["p"]==pytest.approx(.98,abs=1e-7)
    assert fit["conventional_rb_r_proxy"]==pytest.approx(.01,abs=1e-7)
    assert fit["fits"]["logical_survival"]["p"] is None


def test_leaky_contrast_and_survival_decay():
    ch=[m.simple_noise(.98,.99)@c for c in IDEAL]
    r=m.benchmark(m.random_sequences([0,1,4,16,64,128],4),ch,MULT,INV)
    fit=m.summarize(r)
    assert fit["fits"]["contrast"]["p"]==pytest.approx(.98*.99,abs=1e-7)
    assert fit["fits"]["logical_survival"]["p"]==pytest.approx(.99,abs=1e-7)


def test_flat_data_nonidentifiable():
    rows=[{"m":i,"a":1.} for i in range(4)]
    assert m.fit_decay(rows,"a")["p"] is None


def test_bad_fit_insufficient_lengths():
    with pytest.raises(ValueError):m.fit_decay([{"m":0,"a":1.}],"a")


def test_interleaved_proxy_outside_range():
    a={"fits":{"true_zero":{"p":.8}}}; b={"fits":{"true_zero":{"p":.9}}}
    assert m.interleaved_proxy(a,b)["r_proxy"] is None


def test_interleaved_proxy_known_ratio():
    a={"fits":{"true_zero":{"p":.98}}}; b={"fits":{"true_zero":{"p":.98*.97}}}
    assert m.interleaved_proxy(a,b)["r_proxy"]==pytest.approx(.015)


def test_interleaved_proxy_unidentifiable():
    a={"fits":{"true_zero":{"p":None}}}
    assert m.interleaved_proxy(a,a)["status"]=="unidentifiable"


def test_shot_sampling_reproducible_and_bounded():
    seq=m.random_sequences([0,2,8],8)
    a=m.benchmark(seq,IDEAL,MULT,INV,shots=100)
    b=m.benchmark(seq,IDEAL,MULT,INV,shots=100)
    assert a==b
    for row in a:
        assert 0<=row["empirical_reported_zero"]<=1
        assert row["true_zero"]==pytest.approx(1)


def test_storage_bridge_ideal_insertion_keeps_identity():
    rates=m.storage.Rates(control_loss_s=0.,nuclear_decay_s=0.)
    c=m.storage_bridge(1.,rates=rates)
    r=m.sequence_result([2,4,9,3],IDEAL,MULT,INV,insert=c)
    assert r[m.G,m.G].real==pytest.approx(1)


def test_storage_bridge_unresolved_intermediate_becomes_loss():
    c=m.storage_bridge(.1)
    r=m.unvec(c@m.vec(m.projector(m.ket(m.E))))
    assert r[m.LOSS,m.LOSS].real==pytest.approx(1)


def test_storage_bridge_applies_once_even_at_zero_length():
    c=m.simple_noise(1.,.8)
    r=m.sequence_result([],IDEAL,MULT,INV,insert=c)
    assert r[m.G,m.G].real==pytest.approx(.8)


@pytest.mark.parametrize("c",[m.simple_noise(.7,.8),m.storage_bridge(.1)])
def test_cptp(c):
    assert np.allclose(m.vec(np.eye(m.N))@c,m.vec(np.eye(m.N)),atol=1e-9)
    choi=np.zeros((m.N*m.N,m.N*m.N),complex)
    for i in range(m.N):
        for j in range(m.N):
            q=np.zeros((m.N,m.N),complex);q[i,j]=1
            choi[i*m.N:(i+1)*m.N,j*m.N:(j+1)*m.N]=m.unvec(c@m.vec(q))
    assert np.allclose(choi,choi.conj().T,atol=1e-9)
    assert np.linalg.eigvalsh((choi+choi.conj().T)/2).min()>=-1e-9


def test_physical_gates_nontrivial_leakage():
    d=m.direct_metrics(GROUP,m.channels(GROUP))
    assert 0<d["mean_leakage"]<.1
    assert d["mean_clifford_fidelity"]<d["survival_weighted_conditional_fidelity"]


@pytest.mark.parametrize("p,s",[(-1,1),(1.1,1),(1,-1),(1,1.1)])
def test_bad_noise(p,s):
    with pytest.raises(ValueError):m.simple_noise(p,s)


@pytest.mark.parametrize("lengths,samples",[([],4),([0,-1],4),([0,1],1),([0,1],True),([0,0],3),([1.2],3)])
def test_bad_sequence_arguments(lengths,samples):
    with pytest.raises(ValueError):m.random_sequences(lengths,samples)


@pytest.mark.parametrize("shots",[-1,True,1.2])
def test_bad_shots(shots):
    with pytest.raises(ValueError):m.benchmark(m.random_sequences([0],2),IDEAL,MULT,INV,shots=shots)


def test_output_files(tmp_path):
    s=m.run(tmp_path,samples=4,shots=0)
    assert s["clifford_count"]==24
    assert len(s["cases"])==9
    assert len(s["cases"]["reference_physical"]["trace"])==9
    for name in ("rb_summary.json","rb_traces.csv"):
        assert (tmp_path/name).stat().st_size>0
