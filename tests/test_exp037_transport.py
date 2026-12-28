from dataclasses import replace
import json
import math
import numpy as np
import pytest
from scipy.integrate import quad,solve_ivp
from numpy.polynomial import Polynomial
from th229_qccd.exp037_transport import (
    Transport,PROFILES,MASS_KG,CHARGE_C,SPECIES,x_zpf,heating_from_spectrum,
    velocity_fourier,displacement,rotate,recool,memory_metrics,internal_state,
    downstream_gate,simulate,run)
from th229_qccd.exp018_coherence import NUCLEAR_T1_S
from scipy.constants import elementary_charge

IDEAL=Transport(trips=1,heating_quanta_s=0,common_noise_hz=0,independent_noise_hz=0,
    nuclear_decay_s_inv=0,pure_dephasing_s_inv=0,electronic_loss_s_inv=0,cooling_s=0,
    zone_a_detuning_hz=0,zone_b_detuning_hz=0,dwell_s=0)

def test_thorium_anchors():
    assert SPECIES=="229Th3+"
    assert CHARGE_C==3*elementary_charge
    assert MASS_KG==pytest.approx(3.803135075e-25)
    assert Transport().nuclear_decay_s_inv==pytest.approx(1/NUCLEAR_T1_S)

@pytest.mark.parametrize("profile",PROFILES)
@pytest.mark.parametrize("theta",[0.,1e-6,.3,3.9,4.,20.,127.55,1000.])
def test_fourier_against_quadrature(profile,theta):
    p=Polynomial(PROFILES[profile])
    re=quad(lambda u:p(u)*math.cos(theta*u),0,1,epsabs=1e-11,limit=1000)[0]
    im=quad(lambda u:p(u)*math.sin(theta*u),0,1,epsabs=1e-11,limit=1000)[0]
    assert velocity_fourier(profile,theta)==pytest.approx(re+1j*im,abs=2e-10)

@pytest.mark.parametrize("profile",PROFILES)
def test_displacement_against_classical_ode(profile):
    c=replace(IDEAL,profile=profile,shuttle_s=3.3e-6)
    pos=Polynomial(PROFILES[profile]).integ()
    theta=c.omega*c.shuttle_s
    # dimensionless x/d and derivative with respect to u=t/T
    sol=solve_ivp(lambda u,y:[y[1],-theta**2*(y[0]-pos(u))],(0,1),(0,0),rtol=1e-10,atol=1e-12)
    x,v=sol.y[:,-1]
    alpha=c.distance_m/(2*x_zpf(c.actual_frequency))*(x-1+1j*v/theta)
    assert displacement(c)==pytest.approx(alpha,rel=1e-8,abs=1e-7)

def test_sudden_limit():
    c=replace(IDEAL,shuttle_s=1e-12)
    assert abs(displacement(c))==pytest.approx(c.distance_m/(2*x_zpf(c.actual_frequency)),rel=1e-8)

def test_reverse_displacement():
    assert displacement(IDEAL,-1)==pytest.approx(-displacement(IDEAL,1))

def test_zero_distance():
    assert displacement(replace(IDEAL,distance_m=0))==0

def test_zpf_scaling():
    assert x_zpf(4e6)==pytest.approx(x_zpf(1e6)/2)

def test_spectrum_linear_scaling():
    assert heating_from_spectrum(0,1e6)==0
    assert heating_from_spectrum(2e-13,2e6)==pytest.approx(heating_from_spectrum(1e-13,1e6))

def test_recool_thermal_and_coherent():
    c=Transport()
    a,n=recool(2+1j,3.,c)
    decay=math.exp(-c.cooling_rate_s_inv*c.cooling_s)
    assert abs(a)**2==pytest.approx(5*decay)
    assert n==pytest.approx(c.cooling_target_nbar+(3-c.cooling_target_nbar)*decay)

def test_cooling_zero_duration_identity():
    a,n=recool(2+1j,3.,replace(IDEAL,cooling_s=0))
    assert a==2+1j and n==3

def test_trips_accumulate_coherent_not_phonon_sum():
    c=replace(IDEAL,trips=2)
    r=simulate(c)["final"]
    k=displacement(c)
    a=rotate(k,c.omega,c.shuttle_s)-k
    assert complex(r["alpha_real"],r["alpha_imag"])==pytest.approx(a)
    assert r["coherent_nbar"]==pytest.approx(abs(a)**2)

def test_heat_rate_and_time():
    c=replace(IDEAL,distance_m=0,trips=4,dwell_s=.001,heating_quanta_s=10)
    r=simulate(c)["final"]
    assert r["total_nbar"]==pytest.approx(c.initial_nbar+10*r["elapsed_s"])

def test_stationary_comparison_and_cooling_penalty():
    c=replace(Transport(),trips=3)
    r=simulate(c)
    assert r["final"]["logical_survival"]==pytest.approx((1-c.cooling_loss_probability)**3)
    assert r["stationary_same_time"]["logical_survival"]==1
    assert r["final"]["coherence_magnitude"]<=r["stationary_same_time"]["coherence_magnitude"]

def test_phase_accumulates_at_destination():
    c=replace(IDEAL,zone_a_detuning_hz=10,zone_b_detuning_hz=100,dwell_s=.001,trips=2)
    r=simulate(c)["final"]
    expected=2*math.pi*((10+100)*c.shuttle_s+(10+100)*c.dwell_s)
    assert r["phase_rad"]==pytest.approx(expected)

def test_correlated_frequency_noise_scaling():
    c=replace(IDEAL,trips=4,common_noise_hz=5,independent_noise_hz=3)
    r=simulate(c)["final"]
    assert r["phase_variance_rad2"]==pytest.approx((2*math.pi)**2*(25*(4*c.shuttle_s)**2+9*4*c.shuttle_s**2))

def test_average_fidelity_six_state_check():
    c=Transport()
    m=memory_metrics(c,.1,.7,.2,2)
    states=[np.array([1,0]),np.array([0,1])]+[np.array([1,s])/math.sqrt(2) for s in (1,-1,1j,-1j)]
    scores=[]
    for s in states:
        rho=np.outer(s,s.conj())
        out=internal_state(rho,m)
        assert np.trace(out)==pytest.approx(1)
        assert np.min(np.linalg.eigvalsh(out))>=-1e-12
        scores.append(np.vdot(s,out@s).real)
    assert np.mean(scores)==pytest.approx(m["conditional_average_fidelity"])

def test_ideal_internal_even_with_motion():
    r=simulate(IDEAL)["final"]
    assert r["conditional_average_fidelity"]==pytest.approx(1)
    assert r["total_nbar"]>IDEAL.initial_nbar

def test_phase_corrected_does_not_restore_loss():
    m=memory_metrics(replace(IDEAL,electronic_loss_s_inv=2),1,math.pi,0,0)
    assert m["conditional_phase_corrected_fidelity"]==pytest.approx(1)
    assert m["unconditional_phase_corrected_fidelity"]==pytest.approx(math.exp(-2))

def test_ld_proxy_guard():
    assert downstream_gate(IDEAL,.05)["within_assumed_ld_indicator_limit"]
    assert downstream_gate(IDEAL,100)["conditional_bell_fidelity"] is None

def test_zero_trips():
    x=simulate(replace(Transport(),trips=0))
    assert x["rows"]==[]
    assert x["final"]["total_nbar"]==Transport().initial_nbar
    assert x["final"]["logical_survival"]==1

@pytest.mark.parametrize("kwargs",[{"profile":"bad"},{"shuttle_s":0},{"distance_m":-1},{"frequency_hz":0},{"frequency_error_fraction":-1},{"trips":True},{"trips":-1},{"cooling_s":-1},{"cooling_contrast":1.1},{"cooling_loss_probability":-.1},{"heating_quanta_s":float("nan")},{"zone_a_detuning_hz":float("inf")}])
def test_invalid_config(kwargs):
    with pytest.raises(ValueError):Transport(**kwargs)

def test_output_files(tmp_path):
    s=run(tmp_path)
    assert s["species"]=="229Th3+"
    assert len(s["cases"])==12
    assert len(s["trajectory_sweep"])==45
    assert {x.name for x in tmp_path.iterdir()}=={"transport_summary.json","transport_traces.csv","trajectory_sweep.csv","electric_field_spectrum.csv"}
    assert json.loads((tmp_path/"transport_summary.json").read_text())["species"]==SPECIES
