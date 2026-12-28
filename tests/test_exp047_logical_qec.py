import csv,json,math
from dataclasses import replace
from itertools import combinations
import numpy as np
import pytest
from th229_qccd import exp047_logical_qec as m

@pytest.mark.parametrize("field",["p1","p2","leak1","leak2_per_ion","prep_flip","measure_flip","flag_detection",
 "false_flag","replacement_success","leak_spread"])
@pytest.mark.parametrize("v",[-.01,1.01,math.nan])
def test_probability_validation(field,v):
    with pytest.raises(ValueError):replace(m.Noise(),**{field:v})

@pytest.mark.parametrize("field",["idle_t1_s","h_s","cx_s","reset_s","measure_s","flag_s"])
def test_duration_validation(field):
    with pytest.raises(ValueError):replace(m.Noise(),**{field:0})

@pytest.mark.parametrize("field",["idle_loss_rate","idle_dephase_rate","common_z_rate"])
def test_rate_validation(field):
    with pytest.raises(ValueError):replace(m.Noise(),**{field:-1})

def test_species():
    assert m.SPECIES=="229Th3+" and m.TH.charge_e==3

def test_hamming_check_matrix():
    H=np.array([[int(i in q) for i in range(7)] for q in m.CHECKS])
    assert np.all(H.sum(axis=1)==4)
    assert np.all(H@H.T%2==0)
    assert len(set(m.COL))==7

def test_steane_codewords():
    v=m.steane_basis()
    assert np.allclose(v@v.conj().T,np.eye(2))
    assert np.count_nonzero(v[0])==np.count_nonzero(v[1])==8
    assert all(m.SYND[i]==0 for i in np.flatnonzero(v[0]))
    assert all(m.SYND[i]==0 for i in np.flatnonzero(v[1]))

def kron7(u):
    a=np.array([[1]],complex)
    for _ in range(7):a=np.kron(a,u)
    return a

def test_transversal_h():
    v=m.steane_basis();H=np.array([[1,1],[1,-1]])/math.sqrt(2)
    assert np.allclose(kron7(H)@v.T,v.T@H)

def test_transversal_s_dagger():
    v=m.steane_basis()
    assert np.allclose(kron7(np.diag([1,-1j]))@v.T,v.T@np.diag([1,1j]))

@pytest.mark.parametrize("a,b",[(0,0),(0,1),(1,0),(1,1)])
def test_transversal_cx(a,b):
    v=m.steane_basis();r=np.outer(v[a],v[b]);out=np.zeros_like(r)
    for i in range(128):out[i,np.arange(128)^i]=r[i]
    assert np.allclose(out,np.outer(v[a],v[b^a]))

@pytest.mark.parametrize("q",range(7))
@pytest.mark.parametrize("pauli",[1,2,3])
def test_correct_all_single_paulis(q,pauli):
    x=(1<<q) if pauli&1 else 0;z=(1<<q) if pauli&2 else 0
    a,b=m.decode_css(x,z,0)
    assert m.SYND[a]==m.SYND[b]==0 and m.logical_state(a,b)==0

@pytest.mark.parametrize("i,j",list(combinations(range(7),2)))
def test_all_two_located_erasures(i,j):
    mask=(1<<i)|(1<<j)
    possible=[0,1<<i,1<<j,mask]
    for x in possible:
        for z in possible:
            a,b=m.decode_css(x,z,mask)
            assert m.SYND[a]==m.SYND[b]==0 and m.logical_state(a,b)==0

def test_logical_pauli_classes():
    assert m.logical_state(127,0)==1
    assert m.logical_state(0,127)==2
    assert m.logical_state(127,127)==3

@pytest.mark.parametrize("code",["five5","steane7"])
def test_ideal_code_low_error_suppresses(code):
    assert m.exact_logical_error(code,0)==0
    assert 0<m.exact_logical_error(code,.001)<.001
    assert m.exact_logical_error(code,.02)>m.exact_logical_error(code,.001)

def test_ideal_code_completely_random():
    assert m.exact_logical_error("five5",.75)==pytest.approx(.75)
    assert m.exact_logical_error("steane7",.75)==pytest.approx(.75)

@pytest.mark.parametrize("n",[3,5,7])
def test_repetition(n):
    assert m.repetition_failure(n,0)==0
    assert m.repetition_failure(n,.5)==pytest.approx(.5)
    assert m.repetition_failure(n,.01)<.01

def test_bad_code_and_repetition():
    with pytest.raises(ValueError):m.exact_logical_error("unknown",.1)
    with pytest.raises(ValueError):m.repetition_failure(2,.1)
    with pytest.raises(ValueError):m.repetition_failure(3,1.1)

def test_decoder_masks():
    with pytest.raises(ValueError):m.decode_css(128,0,0)
    with pytest.raises(ValueError):m.decode_css(0,0,0,sx=8)

def test_clifford_frame():
    b=m.Batch(2,2,m.ideal_noise(),229)
    b.state[:]=[1,2]
    b.cx([0],[1],[0,1])
    assert np.all(b.state==[3,3])
    b.single([0],"H",[0,1]);assert np.all(b.state[:,0]==3)
    b.single([0],"S",[0,1]);assert np.all(b.state[:,0]==1)

def test_ancilla_measures_error():
    b=m.Batch(4,16,m.ideal_noise(),229)
    b.state[:,0]=1
    # X error on data one produces Z-check readout bit.
    b.reset_ancilla([14],range(14));b.cx([0],[14],range(14))
    bit,det=b.read_ancilla([14],range(14))
    assert bit.all() and not det.any()

def test_extract_single_fault_corrects():
    p=m.ideal_noise();b=m.Batch(4,16,p,229)
    b.state[:,0]=1;b.state[:,8]=3
    m.extract(b)
    assert m.assessment(b,True)["strict_codespace_identity"]==1

def test_repair_true_flag():
    b=m.Batch(8,16,m.ideal_noise(),229)
    b.leak[:,2]=True
    flags=b.repair(range(14))
    assert flags[:,2].all() and not b.leak.any()
    assert np.all(b.replacements==1)

def test_missed_leak_persists():
    b=m.Batch(8,16,replace(m.ideal_noise(),flag_detection=0),229)
    b.leak[:,2]=True
    assert not b.repair(range(14)).any()
    assert b.leak[:,2].all() and np.all(b.missed==1)

def test_failed_replacement_persists():
    b=m.Batch(8,16,replace(m.ideal_noise(),replacement_success=0),229)
    b.leak[:,0]=True
    assert b.repair(range(14))[:,0].all()
    assert b.leak[:,0].all() and not b.replacements.any()

def test_spread_to_neighbor():
    p=replace(m.ideal_noise(),leak_spread=1)
    b=m.Batch(50,2,p,229);b.leak[:,0]=True;b.cx([0],[1],[0,1])
    assert np.all(b.spread==1) and b.leak[:,0].all()
    assert np.any(b.state[:,1]!=0)

def test_detected_ancilla_leak():
    b=m.Batch(8,16,m.ideal_noise(),229)
    b.leak[:,14]=True
    _,det=b.read_ancilla([14],range(14))
    assert det.all() and np.all(b.anc_invalid==1)
    assert not b.leak[:,14].any()

def test_known_two_erasures_recovered():
    b=m.Batch(40,16,m.ideal_noise(),229)
    b.leak[:,[0,2]]=True
    m.extract(b)
    assert m.assessment(b,True)["strict_codespace_identity"]==1

def test_flag_abort_more_than_two():
    b=m.Batch(5,16,m.ideal_noise(),229)
    b.leak[:,[0,1,2]]=True
    m.extract(b)
    a=m.assessment(b,True);assert a["flag_abort_fraction"]==1 and a["joint_failure"]==1

@pytest.mark.parametrize("mode",["encoded","uncoded_matched","uncoded_native"])
def test_ideal_workload(mode):
    a=m.simulate(m.ideal_noise(),20,2,229,mode)
    assert a["final"]["joint_identity_success"]==1
    assert a["final"]["strict_codespace_identity"]==1
    assert a["final"]["unconditional_joint_Favg"]==1

def test_time_and_resource_comparison():
    p=m.ideal_noise();a=m.simulate(p,4,2);b=m.simulate(p,4,2,mode="uncoded_matched")
    c=m.simulate(p,4,2,mode="uncoded_native")
    assert a["final"]["elapsed_s"]==pytest.approx(b["final"]["elapsed_s"])
    assert a["final"]["elapsed_s"]-c["final"]["elapsed_s"]==pytest.approx(2*m.syndrome_duration(p))
    assert a["gate_counts"]["CX"]==110
    assert a["data_ions"]==14 and a["ancilla_ions"]==2

def test_physical_anchor_consistency():
    p,a=m.physical_noise()
    assert p.leak1==pytest.approx(1-a["X_survival"])
    assert p.leak2_per_ion==pytest.approx(1-math.sqrt(a["MS_survival"])*a["X_survival"])
    assert p.cx_s==pytest.approx(a["MS_duration_s"]+2*m.TH.pi_s)

def test_reproducibility():
    a=m.simulate(m.Noise(),30,2,229)
    assert a==m.simulate(m.Noise(),30,2,229)

def test_unavailable_final_data_failure():
    b=m.Batch(5,16,m.ideal_noise(),229);b.leak[:,0]=True
    a=m.assessment(b,True)
    assert a["joint_failure"]==1 and a["retention"]==0 and a["conditional_joint_identity"] is None

@pytest.mark.parametrize("kwargs",[{"runs":1},{"rounds":0},{"seed":-1},{"rounds":True},{"mode":"unknown"}])
def test_simulate_invalid(kwargs):
    with pytest.raises(ValueError):m.simulate(**kwargs)

def test_outputs(tmp_path):
    s=m.run(tmp_path,runs=20,rounds=2,seed=229)
    assert s["species"]==m.SPECIES and len(s["cases"])==5
    assert json.loads((tmp_path/"logical_qec_summary.json").read_text())["runs"]==20
    for name,n in [("cycle_metrics",30),("logical_physical_comparison",5),("ideal_code_scaling",12)]:
        with (tmp_path/(name+".csv")).open() as f:assert len(list(csv.DictReader(f)))==n
