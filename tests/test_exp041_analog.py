from dataclasses import replace
import math,json,csv
import numpy as np
import pytest
from scipy.linalg import expm
from scipy.constants import elementary_charge
from th229_qccd.exp041_analog import (
    Analog,SPECIES,MASS_KG,CHARGE_C,X,Z,I,LOWER,equilibrium,axial_modes,coupling,
    embed,ops,hamiltonian,liouvillian,vec,unvec,dynamics,pauli_map,
    pure_target,link_prior,observations,simulate,finite_motion_check,run)
from th229_qccd.exp022_entanglement import collective_modes,Gate
from th229_qccd.exp038_chain_junction import Chain

IDEAL=Analog(ions=2,duration_s=.02,segments=2,points_per_segment=4,
             heating_quanta_s=0,nuclear_decay_s_inv=0,dephasing_s_inv=0,
             electronic_loss_s_inv=0,scattering_loss_s_inv=0)

def test_species():
    assert SPECIES=="229Th3+"
    assert MASS_KG==pytest.approx(3.803135075e-25)
    assert CHARGE_C==3*elementary_charge

@pytest.mark.parametrize("n",range(2,7))
def test_equilibrium(n):
    x=equilibrium(n)
    assert x==pytest.approx(-x[::-1],abs=1e-10)
    assert min(np.diff(x))>0
    diff=x[:,None]-x[None,:];np.fill_diagonal(diff,1)
    t=diff/abs(diff)**3;np.fill_diagonal(t,0)
    assert x==pytest.approx(t.sum(axis=1),abs=1e-9)

def test_two_ion_spacing_and_modes():
    x,f,v=axial_modes(IDEAL)
    assert x[1]-x[0]==pytest.approx(Chain().initial_spacing,rel=1e-9)
    assert f==pytest.approx([1e6,math.sqrt(3)*1e6])
    assert v.T@v==pytest.approx(np.eye(2),abs=1e-12)

@pytest.mark.parametrize("n",range(2,7))
def test_coupling_geometry(n):
    c=replace(IDEAL,ions=n);d=coupling(c)
    assert d["J_rad_s"]==pytest.approx(d["J_rad_s"].T,abs=1e-10)
    assert d["J_rad_s"].diagonal()==pytest.approx(np.zeros(n))
    assert d["frequencies_hz"][0]==pytest.approx(c.trap_hz)
    assert d["participation"].T@d["participation"]==pytest.approx(np.eye(n),abs=1e-12)

def test_com_eta_matches_previous_model():
    d=coupling(IDEAL);prev=collective_modes(Gate())["com"]
    g=abs(d["g_rad_s"][0,0])
    assert g==pytest.approx(abs(prev["eta1"])*math.pi/IDEAL.carrier_pi_s/2)

def test_zero_projection():
    d=coupling(replace(IDEAL,mode_angle_deg=90))
    assert np.max(abs(d["J_rad_s"]))<1e-20

def test_mode_resonance_rejected():
    with pytest.raises(ValueError,match="resonance"):
        coupling(replace(IDEAL,detuning_hz=(math.sqrt(3)-1)*IDEAL.trap_hz))

def test_near_mode_flagged():
    assert not coupling(replace(IDEAL,detuning_hz=10))["elimination_indicator_ok"]

def test_high_heating_flagged():
    assert not coupling(replace(IDEAL,heating_quanta_s=1e5))["elimination_indicator_ok"]

def test_hamiltonian_hermitian():
    J=coupling(IDEAL)["J_rad_s"]
    h=hamiltonian(J,2.)
    assert h==pytest.approx(h.conj().T)

def test_hamiltonian_factor_convention():
    h=hamiltonian([[0,3],[3,0]],2.)
    assert h==pytest.approx(3*np.kron(X,X)+2*math.pi*(np.kron(Z,I)+np.kron(I,Z)))

@pytest.mark.parametrize("J",[[[1,0],[0,0]],[[0,1],[2,0]],[[0,float("nan")],[float("nan"),0]]])
def test_bad_J(J):
    with pytest.raises(ValueError):hamiltonian(J,0)

def test_embedded_ops():
    assert embed(X,0,2)==pytest.approx(np.kron(X,I))
    assert embed(X,1,2)==pytest.approx(np.kron(I,X))

def test_vec_roundtrip():
    r=np.array([[1,2j],[3j,4]])
    assert unvec(vec(r),2)==pytest.approx(r)

def test_liouvillian_unitary():
    h=hamiltonian([[0,2],[2,0]],1.)
    r=np.diag([1,0,0,0]);t=.2;u=expm(-1j*h*t)
    a=unvec(expm(liouvillian(h,[]).toarray()*t)@vec(r),4)
    assert a==pytest.approx(u@r@u.conj().T)

def test_decay_exact():
    gamma=.7;t=.2;r=np.diag([0.,1.])
    a=unvec(expm(liouvillian(np.zeros((2,2)),[math.sqrt(gamma)*LOWER]).toarray()*t)@vec(r),2)
    assert a[1,1]==pytest.approx(math.exp(-gamma*t))
    assert np.trace(a)==pytest.approx(1.)

def test_dephasing_exact():
    gamma=.5;t=.3;r=np.ones((2,2))/2
    a=unvec(expm(liouvillian(np.zeros((2,2)),[math.sqrt(gamma/2)*Z]).toarray()*t)@vec(r),2)
    assert a[0,1]==pytest.approx(.5*math.exp(-gamma*t))

def test_ising_analytic_quench():
    c=replace(IDEAL,field_hz=0)
    j=coupling(c)["J_rad_s"][0,1]
    result=simulate(c)
    for r in result["rows"]:
        assert r["magnetization_z"]==pytest.approx(math.cos(2*j*r["simulated_time_s"]),abs=1e-10)
        assert r["conditional_target_fidelity"]==pytest.approx(1,abs=1e-10)

def test_ideal_energy_conservation():
    r=simulate(IDEAL)
    assert [x["energy_ref_rad_s"] for x in r["rows"]]==pytest.approx([r["rows"][0]["energy_ref_rad_s"]]*len(r["rows"]),abs=1e-9)
    assert r["final"]["purity"]==pytest.approx(1,abs=1e-10)

def test_ideal_handoff_continuation():
    a=simulate(IDEAL);b=simulate(replace(IDEAL,handoff="ideal"))
    assert b["final"]["conditional_target_fidelity"]==pytest.approx(1,abs=1e-10)
    assert b["final"]["site_z"]==pytest.approx(a["final"]["site_z"],abs=1e-10)
    assert len([x for x in b["rows"] if x["stage"]=="handoff"])==1

@pytest.mark.parametrize("seed",range(4))
def test_arbitrary_entangled_input(seed):
    rng=np.random.default_rng(seed);p=rng.normal(size=4)+1j*rng.normal(size=4);p/=np.linalg.norm(p)
    r=simulate(replace(IDEAL,handoff="ideal"),p)
    assert r["final"]["conditional_target_fidelity"]==pytest.approx(1,abs=1e-10)

def test_pause_duration():
    c=replace(IDEAL,handoff="pause",commit_s=.015)
    r=simulate(c)
    assert r["final"]["simulated_time_s"]==pytest.approx(c.duration_s)
    assert r["final"]["wall_time_s"]==pytest.approx(c.duration_s+c.commit_s)
    assert r["final"]["conditional_target_fidelity"]==pytest.approx(1)

def test_loss_analytic():
    c=replace(IDEAL,electronic_loss_s_inv=1,scattering_loss_s_inv=2)
    r=simulate(c)["final"]
    assert r["survival"]==pytest.approx(math.exp(-c.ions*3*c.duration_s))
    assert r["unconditional_target_fidelity"]==pytest.approx(r["survival"])

def test_link_prior_normalized():
    w,p,meta=link_prior(IDEAL)
    assert sum(w)==pytest.approx(1)
    assert all(w>=0)
    assert 0<p<=1
    assert meta["generation_wait_included"] is False

def test_physical_handoff_survival():
    c=replace(IDEAL,handoff="physical",segments=3)
    _,p,_=link_prior(c)
    r=simulate(c)["final"]
    assert r["survival"]==pytest.approx(p**(c.segments-1))
    assert r["conditional_target_fidelity"]<1

def test_pauli_channel_entangled():
    p=np.array([1,0,0,1])/math.sqrt(2);r=np.outer(p,p)
    assert pauli_map(r,[1,0,0,0],2)==pytest.approx(r)
    assert pauli_map(r,[.25]*4,2)==pytest.approx(np.eye(4)/4)

def test_coupling_mismatch_hurts_ideal():
    c=replace(IDEAL,handoff="ideal",coupling_drift_fraction=-.4,field_drift_hz=2)
    assert simulate(c)["final"]["conditional_target_fidelity"]<.99999

def test_full_motion_check():
    a=finite_motion_check(IDEAL,8,9);b=finite_motion_check(IDEAL,12,9)
    assert a["rows"][0]["spin_fidelity"]==pytest.approx(1)
    assert a["minimum_spin_fidelity"]>.9
    assert a["final"]["spin_fidelity"]==pytest.approx(b["final"]["spin_fidelity"],abs=1e-6)
    assert a["max_top_fock_population"]<.001

def test_full_motion_shape_guard():
    with pytest.raises(ValueError):finite_motion_check(Analog(),8,9)

@pytest.mark.parametrize("kwargs",[
    {"ions":1},{"ions":7},{"ions":True},{"trap_hz":0},{"carrier_pi_s":-1},
    {"duration_s":0},{"detuning_hz":0},{"detuning_hz":float("inf")},{"field_hz":float("nan")},
    {"segments":0},{"points_per_segment":1},{"nbar":-.1},{"heating_quanta_s":-1},
    {"electronic_loss_s_inv":-1},{"scattering_loss_s_inv":-1},{"dephasing_s_inv":-1},
    {"commit_s":-1},{"resource_age_slots":-1},{"coupling_drift_fraction":-1},{"handoff":"bad"},
    {"beam_angle_deg":181}])
def test_bad_config(kwargs):
    with pytest.raises(ValueError):Analog(**kwargs)

def test_output(tmp_path):
    a=run(tmp_path)
    assert json.loads((tmp_path/"analog_summary.json").read_text())==a
    assert len(list(csv.DictReader((tmp_path/"finite_motion_check.csv").open())))==33
    assert len(list(csv.DictReader((tmp_path/"analog_traces.csv").open())))>200
    assert a["cases"]["six_ions"]["parameters"]["ions"]==6
