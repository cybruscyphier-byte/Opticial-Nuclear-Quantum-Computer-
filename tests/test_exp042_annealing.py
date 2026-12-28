from dataclasses import replace
import json,csv,math
import numpy as np
import pytest
from th229_qccd.exp042_annealing import (
    Anneal,Analog,SPECIES,spin_bits,classical_energies,xbasis,ground_indices,
    matrices,spectrum,schedule_grid,schedule,generators,ground_probability,
    tts,simulate,coherent_reference,run)
from th229_qccd.exp041_analog import link_prior

BASE=Anneal(analog=Analog(ions=2,duration_s=.025,segments=2,field_hz=0,
                           heating_quanta_s=0,nuclear_decay_s_inv=0,dephasing_s_inv=0,
                           electronic_loss_s_inv=0,scattering_loss_s_inv=0),
            bias_hz=(.2,-.3),steps=40,gap_points=51)

def mod(c=BASE,**kw):return replace(c,analog=replace(c.analog,**kw))

def test_species():
    assert SPECIES=="229Th3+"

@pytest.mark.parametrize("n",[2,3,4,6])
def test_bits(n):
    x=spin_bits(n)
    assert x.shape==(2**n,n)
    assert len(set(map(tuple,x)))==2**n
    assert np.all(x[0]==1) and np.all(x[-1]==-1)

def test_exact_enumeration():
    J=np.array([[0,2],[2,0.]])
    e=classical_energies(J,[0,0])
    assert e==pytest.approx([2,-2,-2,2])
    assert ground_indices(e).tolist()==[1,2]

def test_ferromagnetic_ground():
    assert ground_indices(classical_energies([[0,-2],[-2,0]],[0,0])).tolist()==[0,3]

def test_bias_breaks_symmetry():
    assert ground_indices(classical_energies([[0,-2],[-2,0]],[-.01,-.01])).tolist()==[0]

@pytest.mark.parametrize("J,bias",[([[0,1],[2,0]],[0,0]),([[1,0],[0,0]],[0,0]),([[0,0],[0,0]],[float("nan"),0])])
def test_invalid_problem(J,bias):
    with pytest.raises(ValueError):classical_energies(J,bias)

def test_objective_matches_spectrum():
    data,_,driver,problem,_,_=matrices(BASE)
    e=classical_energies(data["J_rad_s"],BASE.bias_hz);u=xbasis(2)
    assert u.conj().T@problem@u==pytest.approx(np.diag(e),abs=1e-10)
    assert np.linalg.eigvalsh(problem)==pytest.approx(np.sort(e))

def test_driver_ground():
    _,_,d,_,_,_=matrices(BASE)
    assert d[0,0]==pytest.approx(-2*math.pi*BASE.driver_hz)
    assert d[0,0].real==pytest.approx(np.linalg.eigvalsh(d)[0])

def test_gap_degenerate():
    c=replace(BASE,bias_hz=(0.,0.))
    _,_,d,p,_,_=matrices(c)
    r=spectrum(d,p,51)
    assert r[-1]["ground_degeneracy"]==2
    assert r[-1]["gap_hz"]==pytest.approx(0,abs=1e-10)
    assert r[-1]["gap_above_ground_hz"]>0

def test_gap_initial():
    _,_,d,p,_,_=matrices(BASE)
    assert spectrum(d,p,51)[0]["gap_hz"]==pytest.approx(BASE.driver_hz)

@pytest.mark.parametrize("profile",["linear","cosine","gap_adapted"])
def test_schedule_monotonic(profile):
    _,_,d,p,_,_=matrices(BASE)
    grid=schedule_grid(profile,spectrum(d,p,51),.05)
    a=[schedule(float(x),profile,grid) for x in np.linspace(0,1,101)]
    assert a[0]==pytest.approx(0)
    assert a[-1]==pytest.approx(1)
    assert min(np.diff(a))>=0

def test_schedule_cosine_midpoint():
    assert schedule(.5,"cosine")==pytest.approx(.5)

@pytest.mark.parametrize("u,profile",[(-1,"cosine"),(1.1,"linear"),(.5,"none"),(.5,"gap_adapted")])
def test_bad_schedule(u,profile):
    with pytest.raises(ValueError):schedule(u,profile)

def test_ground_probability_basis():
    u=xbasis(2);psi=u[:,2];r=np.outer(psi,psi.conj())
    p,arr=ground_probability(r,u,[2])
    assert p==pytest.approx(1)
    assert arr==pytest.approx([0,0,1,0],abs=1e-12)

def test_ground_probability_degenerate():
    r=np.eye(4)/4;p,arr=ground_probability(r,xbasis(2),[0,3])
    assert p==pytest.approx(.5)

def test_zero_ground_tts():
    assert tts(0,.1) is None
    assert tts(1,.1)==pytest.approx(.1)

def test_time_to_solution():
    assert tts(.5,2,.99)==pytest.approx(14)

def test_initial_random_probability():
    a=simulate(BASE)
    assert a["rows"][0]["conditional_ground_probability"]==pytest.approx(a["problem"]["uniform_random_ground_probability"])
    assert a["rows"][0]["instantaneous_reference_ground_probability"]==pytest.approx(1)

def test_ideal_survival_purity():
    r=simulate(BASE)["final"]
    assert r["survival"]==pytest.approx(1)
    assert r["purity"]==pytest.approx(1,abs=1e-10)
    assert sum(r["x_basis_distribution"])==pytest.approx(1)
    assert r["conditional_ground_probability"]==pytest.approx(r["unconditional_ground_probability"])

def test_midpoint_reference_agreement():
    r=simulate(BASE)
    ref=coherent_reference(BASE)
    assert r["final"]["x_basis_distribution"]==pytest.approx(ref,abs=3e-5)

def test_midpoint_convergence():
    ref=coherent_reference(BASE)
    a=np.array(simulate(BASE)["final"]["x_basis_distribution"])
    b=np.array(simulate(replace(BASE,steps=80))["final"]["x_basis_distribution"])
    assert max(abs(b-ref))<max(abs(a-ref))

def test_zero_problem_all_optimal():
    c=replace(mod(mode_angle_deg=90.),bias_hz=(0.,0.))
    r=simulate(c)
    assert r["problem"]["ground_degeneracy"]==4
    assert r["final"]["conditional_ground_probability"]==pytest.approx(1)

def test_ideal_handoff_keeps_schedule():
    continuous=simulate(BASE);r=simulate(mod(handoff="ideal"))
    assert r["final"]["x_basis_distribution"]==pytest.approx(continuous["final"]["x_basis_distribution"])
    rows=[x for x in r["rows"] if x["stage"]=="handoff"]
    assert len(rows)==1
    assert rows[0]["s"]==pytest.approx(.5)
    assert r["final"]["wall_time_s"]==pytest.approx(BASE.analog.duration_s)

def test_matched_pause_clock():
    c=mod(handoff="pause",commit_s=.013)
    r=simulate(c);rows=r["rows"]
    i=next(i for i,x in enumerate(rows) if x["stage"]=="handoff")
    assert rows[i]["s"]==pytest.approx(rows[i-1]["s"])
    assert rows[i]["anneal_time_s"]==pytest.approx(rows[i-1]["anneal_time_s"])
    assert rows[i]["wall_time_s"]-rows[i-1]["wall_time_s"]==pytest.approx(.013)
    assert r["final"]["x_basis_distribution"]==pytest.approx(simulate(BASE)["final"]["x_basis_distribution"])

def test_loss_factor():
    c=mod(electronic_loss_s_inv=1,scattering_loss_s_inv=2)
    r=simulate(c)["final"]
    assert r["survival"]==pytest.approx(math.exp(-2*3*c.analog.duration_s))
    assert r["unconditional_ground_probability"]==pytest.approx(r["survival"]*r["conditional_ground_probability"])

def test_pause_loss():
    c=mod(handoff="pause",idle_electronic_loss_s_inv=2,commit_s=.01)
    assert simulate(c)["final"]["survival"]==pytest.approx(math.exp(-2*2*.01))

def test_reserved_handoff_survival():
    c=mod(handoff="physical")
    _,p,meta=link_prior(c.analog)
    r=simulate(c)
    assert r["final"]["survival"]==pytest.approx(p)
    assert r["link_prior"]["generation_wait_included"] is False

def test_epc_mismatch_changes_result():
    a=simulate(mod(handoff="ideal"))
    b=simulate(mod(handoff="ideal",coupling_drift_fraction=-.5,field_drift_hz=.8))
    assert not np.allclose(a["final"]["x_basis_distribution"],b["final"]["x_basis_distribution"],rtol=1e-5)

def test_trace_positive_open_system():
    c=mod(heating_quanta_s=10,nuclear_decay_s_inv=.3,dephasing_s_inv=.5)
    r=simulate(c)["final"]
    assert min(r["x_basis_distribution"])>=-1e-9
    assert sum(r["x_basis_distribution"])==pytest.approx(1)
    assert 0<r["purity"]<=1

def test_high_heating_invalid():
    assert not simulate(mod(heating_quanta_s=1e5))["coupling"]["elimination_indicator_ok"]

@pytest.mark.parametrize("kwargs",[
    {"analog":None},{"driver_hz":0},{"driver_hz":float("nan")},{"bias_hz":(0,)},
    {"bias_hz":(0,float("inf"))},{"steps":1},{"steps":41},{"steps":True},
    {"gap_points":2},{"gap_floor_hz":0},{"profile":"bad"},{"target_probability":0},{"target_probability":1}])
def test_bad_config(kwargs):
    with pytest.raises(ValueError):replace(BASE,**kwargs)

def test_output(tmp_path):
    a=run(tmp_path)
    saved=json.loads((tmp_path/"annealing_summary.json").read_text())
    assert saved==json.loads(json.dumps(a))
    assert len(list(csv.DictReader((tmp_path/"annealing_cases.csv").open())))==16
    assert len(list(csv.DictReader((tmp_path/"annealing_spectrum.csv").open())))==16*201
    assert a["numerical_check"]["max_midpoint_vs_adaptive_population_error"]<1e-5
    assert a["numerical_check"]["max_fine_midpoint_vs_adaptive_population_error"]<a["numerical_check"]["max_midpoint_vs_adaptive_population_error"]
    assert a["numerical_check"]["long_anneal_max_population_error"]<1e-4
