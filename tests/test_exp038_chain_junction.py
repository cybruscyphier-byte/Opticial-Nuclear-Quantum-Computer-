from dataclasses import replace
import math
import json
import csv
import numpy as np
import pytest
from scipy.constants import elementary_charge
from th229_qccd.exp038_chain_junction import (
    Chain, Stage, MASS_KG, CHARGE_C, SPECIES, COULOMB, BELL, smooth, schedule,
    geometry, stiffness, modes, mode_transform, initial_motion, occupation,
    evolve_stage, recool, phase_increment, internal_channel, internal_metrics,
    simulate, run)
from th229_qccd.exp037_transport import Transport, displacement

IDEAL=Chain(cooling_s=0,heating_quanta_s=0,nuclear_decay_s_inv=0,
            pure_dephasing_s_inv=0,electronic_loss_s_inv=0,common_noise_hz=0,
            independent_noise_hz=0,gradient_x_hz_per_m=0,gradient_y_hz_per_m=0)
J=np.block([[np.zeros((4,4)),np.eye(4)],[-np.eye(4),np.zeros((4,4))]])

def test_species():
    assert SPECIES=="229Th3+"
    assert CHARGE_C==3*elementary_charge
    assert MASS_KG==pytest.approx(3.803135075e-25)

def test_coulomb_equilibrium():
    c=Chain();d=c.initial_spacing
    assert COULOMB/d**2==pytest.approx(MASS_KG*c.omega**2*d/2,rel=1e-12,abs=0)

def test_initial_modes():
    c=Chain();w,_=modes(c,schedule(c)[0],0)
    assert w/(2*math.pi)==pytest.approx([1e6,math.sqrt(3)*1e6,math.sqrt(3)*1e6,2e6])

@pytest.mark.parametrize("cycles",[0,1,2,3])
def test_stage_count(cycles):
    assert len(schedule(replace(Chain(),cycles=cycles)))==4*cycles

def test_smooth_endpoints():
    assert smooth(0)==(0,0)
    assert smooth(1)==(1,0)

@pytest.mark.parametrize("cycles",[1,2,3])
def test_geometry_continuity(cycles):
    stages=schedule(replace(Chain(),cycles=cycles))
    for l,r in zip(stages,stages[1:]):
        assert np.allclose(geometry(l,1)[0],geometry(r,0)[0],atol=1e-14)
        assert np.allclose(geometry(l,1)[1],0,atol=1e-14)
        assert np.allclose(geometry(r,0)[1],0,atol=1e-14)

@pytest.mark.parametrize("u",np.linspace(0,1,11))
def test_separation_and_stable_modes(u):
    c=Chain()
    for st in schedule(c):
        eq,v,positions,axis,d,b=geometry(st,u)
        assert np.linalg.norm(positions[1]-positions[0])==pytest.approx(d)
        assert d>=c.initial_spacing*(1-1e-12)
        w,O=modes(c,st,u)
        assert min(w)>0
        T=mode_transform(c,w,O)
        assert T@J@T.T==pytest.approx(J,abs=1e-12)

def test_unstable_mode_rejected():
    c=replace(Chain(),radial_hz=1.1e6)
    st=Stage("unstable",1e-6,0,0,c.initial_spacing,c.initial_spacing,0,0,dip=.5)
    with pytest.raises(ValueError,match="unstable"):
        modes(c,st,.5)

def test_reorder_inverts_relative_position():
    st=schedule(Chain())[2]
    p0=geometry(st,0)[2];p1=geometry(st,1)[2]
    assert p0==pytest.approx(p1[::-1],abs=1e-14)

def test_thermal_start():
    c=Chain();m,V=initial_motion(c)
    assert occupation(c,schedule(c)[0],0,m,V)[1]==pytest.approx([c.initial_nbar]*4)

def test_static_no_heating():
    c=IDEAL;d=c.initial_spacing;m,V=initial_motion(c)
    st=Stage("static",2e-6,0,0,d,d,0,0)
    out,C=evolve_stage(c,st,m,V)
    assert out==pytest.approx(m,abs=1e-12)
    assert C==pytest.approx(V,abs=1e-8,rel=1e-8)

def test_translation_against_single_ion():
    c=IDEAL;d=c.initial_spacing;m,V=initial_motion(c)
    st=Stage("straight",3.3e-6,0,2e-6,d,d,0,0)
    out,C=evolve_stage(c,st,m,V)
    single=Transport(distance_m=2e-6,shuttle_s=3.3e-6)
    expected=2*abs(displacement(single))**2
    assert (out[0]**2+out[4]**2)/2==pytest.approx(expected,rel=2e-5)
    assert out[[1,2,3,5,6,7]]==pytest.approx(np.zeros(6),abs=1e-9)

def test_motion_preserves_purity_no_diffusion():
    c=replace(IDEAL,initial_nbar=0);m,V=initial_motion(c)
    st=replace(schedule(c)[0],duration_s=2e-6)
    _,C=evolve_stage(c,st,m,V)
    assert np.linalg.det(C)==pytest.approx(.5**8,rel=2e-5)
    assert np.min(np.linalg.eigvalsh(C+1j*J/2))>=-1e-6

def test_recooling_analytic_occupations():
    c=replace(Chain(),initial_nbar=2)
    d=c.initial_spacing;st=Stage("static",1e-6,0,0,d,d,0,0)
    m,V=initial_motion(c)
    out,C=recool(c,st,m,V)
    expected=c.cooling_target_nbar+(c.initial_nbar-c.cooling_target_nbar)*math.exp(-c.cooling_s*c.cooling_rate_s_inv)
    assert occupation(c,st,1,out,C)[1]==pytest.approx([expected]*4)

def test_zero_cooling():
    c=IDEAL;m,V=initial_motion(c)
    out,C=recool(c,schedule(c)[0],m,V)
    assert out==pytest.approx(m)
    assert C==pytest.approx(V)

def test_zero_gradient():
    assert phase_increment(IDEAL,schedule(IDEAL)[0])==pytest.approx([0,0])

def test_constant_gradient_integral():
    c=replace(Chain(),cooling_s=0,gradient_y_hz_per_m=0)
    d=c.initial_spacing;st=Stage("static",2e-6,0,0,d,d,0,0)
    assert phase_increment(c,st)==pytest.approx(2*math.pi*st.duration_s*c.gradient_x_hz_per_m*np.array([-d/2,d/2]))

@pytest.mark.parametrize("reverse",[False,True])
def test_perfect_logical_tracking(reverse):
    r=internal_metrics(IDEAL,.1,np.zeros(2),.01,0,reverse)
    assert r["unconditional_phase_corrected_average_fidelity"]==pytest.approx(1)
    assert r["logical_01_fidelity_tracked"]==pytest.approx(1)
    assert r["logical_01_fidelity_untracked_slots"]==pytest.approx(0 if reverse else 1)

def test_known_phase_correction():
    r=internal_metrics(IDEAL,.1,np.array([math.pi,0]),.01,0,False)
    assert r["conditional_average_fidelity"]==pytest.approx(.2)
    assert r["conditional_phase_corrected_average_fidelity"]==pytest.approx(1)

def test_common_noise_decoheres_bell_not_odd_parity():
    c=replace(IDEAL,common_noise_hz=10)
    r=np.outer(BELL,BELL)
    out=internal_channel(r,c,.01,np.zeros(2),.0001,0)
    assert out[0,3]==pytest.approx(.5*math.exp(-.5*(2*math.pi*10*.01*2)**2))
    odd=np.array([0,1,1,0])/math.sqrt(2)
    assert internal_channel(np.outer(odd,odd),c,.01,np.zeros(2),.0001,0)==pytest.approx(np.outer(odd,odd))

def test_decay_and_survival():
    c=replace(IDEAL,nuclear_decay_s_inv=1,electronic_loss_s_inv=2,cooling_loss_probability=.1)
    r=internal_metrics(c,.1,np.zeros(2),.01,2,False)
    assert r["logical_survival"]==pytest.approx(math.exp(-.4)*.9**4)
    assert r["logical_01_fidelity_tracked"]==pytest.approx(math.exp(-.1))
    assert r["unconditional_phase_corrected_average_fidelity"]==pytest.approx(r["logical_survival"]*r["conditional_phase_corrected_average_fidelity"])

def test_density_physical():
    c=Chain();psi=np.array([1,1j,-2j,3])/math.sqrt(15)
    rho=internal_channel(np.outer(psi,psi.conj()),c,.1,np.array([1,2]),.002,3)
    assert np.trace(rho)==pytest.approx(1)
    assert rho==pytest.approx(rho.conj().T)
    assert min(np.linalg.eigvalsh(rho))>=-1e-12

@pytest.mark.parametrize("kwargs",[
    {"axial_hz":0},{"radial_hz":1e6},{"separated_distance_m":1e-9},
    {"split_s":-1},{"junction_s":float("nan")},{"reorder_s":0},
    {"frequency_dip":1},{"frequency_dip":-.1},{"cycles":-1},{"cycles":True},
    {"cycles":1.5},{"cooling_s":-1},{"cooling_contrast":1.1},{"cooling_loss_probability":-.1},
    {"initial_nbar":-1},{"heating_quanta_s":-1},{"common_noise_hz":float("inf")},
    {"gradient_x_hz_per_m":float("nan")},{"electronic_loss_s_inv":-1}])
def test_bad_config(kwargs):
    with pytest.raises(ValueError): Chain(**kwargs)

def test_empty_schedule():
    r=simulate(replace(Chain(),cycles=0))
    assert r["rows"]==[]
    assert r["final"]["unconditional_phase_corrected_average_fidelity"]==pytest.approx(1)

def test_output_files(tmp_path):
    data=run(tmp_path)
    saved=json.loads((tmp_path/"chain_junction_summary.json").read_text())
    assert saved==data
    assert saved["species"]=="229Th3+"
    nominal=saved["cases"]["nominal"]
    assert nominal["final"]["elapsed_s"]==pytest.approx(.00415)
    assert nominal["final"]["ion_order_reversed"] is True
    assert saved["cases"]["repeated_2"]["final"]["ion_order_reversed"] is False
    assert nominal["final"]["endpoint_linearization_indicator_ok"]
    assert saved["cases"]["no_recooling"]["final"]["elapsed_s"]==pytest.approx(.00015)
    assert len(list(csv.DictReader((tmp_path/"chain_stage_traces.csv").open())))==36
