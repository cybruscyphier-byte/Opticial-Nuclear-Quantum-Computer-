import math
from dataclasses import replace

import numpy as np
import pytest
from scipy.linalg import expm

from th229_qccd import exp021_sidebands as m

ZERO=m.Noise(0,0,0,0,0)
MODE=m.Mode()
ETA=m.eta(MODE)


def test_zero_point_matches_exp006_reference():
    assert m.zero_point_length()==pytest.approx(4.69745e-9,rel=2e-6)


def test_co_propagating_eta_matches_exp008():
    assert ETA==pytest.approx(.198916,rel=5e-6)


def test_counter_propagating_eta_matches_exp008():
    assert m.eta(m.Mode(beam_angle_deg=180))==pytest.approx(.019989,rel=5e-5)


def test_perpendicular_mode_suppresses_coupling():
    assert abs(m.eta(m.Mode(mode_angle_deg=90)))<1e-15


def test_trap_frequency_scaling():
    assert m.eta(m.Mode(frequency_hz=4e6))==pytest.approx(ETA/2)


def test_mass_scaling():
    assert m.eta(m.Mode(mass_kg=4*m.MASS_KG))==pytest.approx(ETA/2)


@pytest.mark.parametrize("n",[0,1,2,5,9])
def test_displacement_zero_eta(n):
    assert m.displacement_element(n,n,0.)==pytest.approx(1)
    assert m.displacement_element(n+1,n,0.)==0


@pytest.mark.parametrize("n,k",[(0,0),(0,1),(1,0),(3,2),(5,5),(7,9)])
def test_laguerre_against_large_matrix_exponential(n,k):
    a=np.diag(np.sqrt(np.arange(1,50)),1)
    d=expm(1j*ETA*(a+a.T))
    assert m.displacement_element(n,k,ETA)==pytest.approx(d[n,k],abs=1e-12)


def test_red_ground_state_dark():
    assert m.sideband_element(0,-1,ETA)==0
    assert m.calibrated_pi_s(0,-1,ETA) is None


def test_blue_red_symmetry():
    for n in range(7):
        assert m.rabi_hz(n,1,ETA)==pytest.approx(m.rabi_hz(n+1,-1,ETA))


def test_ground_carrier_debye_waller():
    assert m.rabi_hz(0,0,ETA)==pytest.approx(125*math.exp(-ETA**2/2))


def test_ground_blue_exact():
    assert m.rabi_hz(0,1,ETA)==pytest.approx(125*ETA*math.exp(-ETA**2/2))


@pytest.mark.parametrize("n",[0,1,4])
def test_lamb_dicke_small_eta_scaling(n):
    assert m.rabi_hz(n,1,1e-5)==pytest.approx(125e-5*math.sqrt(n+1),rel=1e-8)


@pytest.mark.parametrize("nb",[0.,.05,.5,2.,5.])
def test_thermal_weights_and_tail(nb):
    w,tail=m.thermal_weights(nb,100)
    assert sum(w)==pytest.approx(1)
    assert np.all(w>=0)
    assert tail==pytest.approx((nb/(1+nb))**100)
    assert w@np.arange(100)==pytest.approx(nb,abs=2e-6)


@pytest.mark.parametrize("nb",[.05,.5,2.,5.])
def test_short_pulse_thermal_sideband_asymmetry(nb):
    r,_=m.thermal_excitation(.0001,-1,ETA,nb,200)
    b,_=m.thermal_excitation(.0001,1,ETA,nb,200)
    assert r/b==pytest.approx(nb/(1+nb),rel=1e-10)


@pytest.mark.parametrize("s,n",[(0,0),(-1,1),(1,0),(1,3)])
def test_calibrated_pi_pulse(s,n):
    f=m.rabi_hz(n,s,ETA)
    t=m.calibrated_pi_s(n,s,ETA)
    assert m.two_level_probability(t,f)==pytest.approx(1)


def test_off_resonant_maximum():
    f=25.;d=10.;t=.5/math.hypot(f,d)
    assert m.two_level_probability(t,f,d)==pytest.approx(f*f/(f*f+d*d))


def test_zero_drive_probability():
    assert m.two_level_probability(2.,0.,0.)==0


@pytest.mark.parametrize("s,n",[(0,0),(-1,1),(1,0)])
def test_resolved_hamiltonian_hermitian(s,n):
    h=m.resolved_hamiltonian(s,ETA,8,10.).toarray()
    assert np.allclose(h,h.conj().T)
    assert h[8+n+s,n]==pytest.approx(math.pi/(2*m.NOMINAL_PI_S)*m.sideband_element(n,s,ETA))


@pytest.mark.parametrize("s",[-1,0,1])
def test_full_hamiltonian_agrees_resolved_limit(s):
    t=m.calibrated_pi_s(1 if s==-1 else 0,s,ETA)
    p,_=m.exact_coherent_excitation(t,s*MODE.frequency_hz,MODE,.05,16)
    r,_=m.thermal_excitation(t,s,ETA,.05,16)
    assert p==pytest.approx(r,abs=2e-5)


def test_full_hamiltonian_eta_zero_only_carrier():
    mode=m.Mode(mode_angle_deg=90)
    p,_=m.exact_coherent_excitation(m.NOMINAL_PI_S,0.,mode,0.,8)
    b,_=m.exact_coherent_excitation(m.NOMINAL_PI_S,mode.frequency_hz,mode,0.,8)
    assert p==pytest.approx(1,abs=1e-8)
    assert b<1e-6


@pytest.mark.parametrize("s,n,expected",[(0,0,0),(-1,1,0),(1,0,1),(1,3,4)])
def test_open_model_ideal_pi_changes_phonon_as_expected(s,n,expected):
    t=m.calibrated_pi_s(n,s,ETA)
    r=m.evolve(t,s,noise=ZERO,cutoff=10,fock=n,points=3)["rows"][-1]
    assert r["isomer"]==pytest.approx(1,abs=1e-10)
    assert r["nbar_active"]==pytest.approx(expected,abs=1e-10)


def test_open_red_n0_dark():
    r=m.evolve(.02,-1,noise=ZERO,cutoff=8,fock=0,points=2)["rows"][-1]
    assert r["ground"]==pytest.approx(1)
    assert r["isomer"]==pytest.approx(0)


def test_no_drive_heating_exact_initial_slope():
    r=m.evolve(.02,0,noise=replace(ZERO,heating_quanta_s=10.),cutoff=24,
               drive=False,points=2)["rows"][-1]
    assert r["nbar_active"]==pytest.approx(.2,abs=1e-9)


def test_no_drive_does_not_scatter():
    r=m.evolve(.1,0,noise=replace(ZERO,scattering_loss_s=5.),cutoff=8,
               drive=False,points=2)["rows"][-1]
    assert r["outside"]==pytest.approx(0)


def test_loss_matches_exponential():
    t=.03
    r=m.evolve(t,1,noise=replace(ZERO,electronic_loss_s=2.,scattering_loss_s=3.),
               cutoff=10,points=2)["rows"][-1]
    assert r["survival"]==pytest.approx(math.exp(-5*t))
    assert r["outside"]==pytest.approx(1-math.exp(-5*t))


def test_blue_heating_reduces_target_population():
    t=m.calibrated_pi_s(0,1,ETA)
    a=m.evolve(t,1,noise=ZERO,cutoff=24,points=2)["rows"][-1]
    b=m.evolve(t,1,noise=replace(ZERO,heating_quanta_s=100.),cutoff=24,points=2)["rows"][-1]
    assert b["isomer"]<a["isomer"]
    assert b["nbar_active"]>a["nbar_active"]


def test_strong_heating_cutoff_convergence():
    t=m.calibrated_pi_s(0,1,ETA)
    a=m.evolve(t,1,noise=m.Noise(100.),nbar=.05,cutoff=24,points=2)["rows"][-1]
    b=m.evolve(t,1,noise=m.Noise(100.),nbar=.05,cutoff=32,points=2)["rows"][-1]
    assert a["isomer"]==pytest.approx(b["isomer"],abs=1e-4)
    assert b["top_active_probability"]<a["top_active_probability"]


def test_physical_density_trace_and_positivity():
    r=m.evolve(.02,1,noise=m.Noise(10.,pure_dephasing_s=2.),nbar=.05,cutoff=12,points=5)
    a=r["final_density"]
    assert np.trace(a)==pytest.approx(1)
    assert np.allclose(a,a.conj().T,atol=1e-10)
    assert np.linalg.eigvalsh((a+a.conj().T)/2).min()>-1e-10
    assert all(x["trace"]==pytest.approx(1) for x in r["rows"])


def test_zero_time_returns_initial_state():
    r=m.evolve(0.,0,cutoff=8,fock=2,points=3)
    assert r["rows"][-1]["nbar_active"]==pytest.approx(2.)
    assert r["rows"][-1]["ground"]==pytest.approx(1)


def test_blue_half_pulse_spin_motion_entanglement():
    r=m.evolve(m.calibrated_pi_s(0,1,ETA)/2,1,noise=ZERO,cutoff=8,fock=0,points=2)
    q=m.spin_motion_metrics(r["final_density"],8)
    assert q["negativity"]==pytest.approx(.5)
    assert q["spin_purity"]==pytest.approx(.5)


def test_carrier_fock_state_no_spin_motion_entanglement():
    r=m.evolve(m.calibrated_pi_s(0,0,ETA)/2,0,noise=ZERO,cutoff=8,fock=0,points=2)
    q=m.spin_motion_metrics(r["final_density"],8)
    assert q["negativity"]==pytest.approx(0,abs=1e-10)
    assert q["spin_purity"]==pytest.approx(1)


@pytest.mark.parametrize("kwargs",[{"frequency_hz":0},{"mass_kg":-1},{"wavelength1_nm":float("nan")},
                                  {"beam_angle_deg":181},{"mode_angle_deg":-1}])
def test_invalid_mode(kwargs):
    with pytest.raises(ValueError):m.Mode(**kwargs)


@pytest.mark.parametrize("kwargs",[{"heating_quanta_s":-1},{"electronic_loss_s":float("inf")},
                                  {"scattering_loss_s":-1},{"nuclear_decay_s":-1},{"pure_dephasing_s":-1}])
def test_invalid_noise(kwargs):
    with pytest.raises(ValueError):m.Noise(**kwargs)


@pytest.mark.parametrize("nbar,cutoff",[(-1,8),(float("nan"),8),(0,1),(0,True),(0,2.5)])
def test_invalid_thermal(nbar,cutoff):
    with pytest.raises(ValueError):m.thermal_weights(nbar,cutoff)


@pytest.mark.parametrize("s",[-2,2,1.2,True])
def test_invalid_sideband(s):
    with pytest.raises(ValueError):m.sideband_element(0,s,ETA)


def test_bad_fock_outside_cutoff():
    with pytest.raises(ValueError):m.evolve(.01,1,cutoff=8,fock=8)


def test_output_files(tmp_path):
    s=m.run(tmp_path)
    assert len(s["open_cases"])==8
    assert len(s["spectral_centers"])==3
    assert len(s["cutoff_checks"])==4
    for name in ("sideband_summary.json","sideband_traces.csv","sideband_spectrum.csv","sideband_couplings.csv"):
        assert (tmp_path/name).stat().st_size>0
