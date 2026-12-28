import csv,json,math
from dataclasses import replace
import numpy as np
import pytest
from th229_qccd import exp046_environmental_noise as m

@pytest.mark.parametrize("field",["half_life_s","ambient_K","trap_hz","electric_tau_s","laser_tau_s"])
@pytest.mark.parametrize("value",[0.,-1.,math.inf,math.nan])
def test_positive_validation(field,value):
    with pytest.raises(ValueError):replace(m.Settings(),**{field:value})

@pytest.mark.parametrize("field",["mode_temperature_K","magnetic_rms_uT","electric_rms_V_m","laser_rms_hz","markov_rate_s",
 "magnetic_relaxation_weight","thermal_relaxation_weight","heating_th_300K","active_loss_scale"])
def test_nonnegative_validation(field):
    with pytest.raises(ValueError):replace(m.Settings(),**{field:-1})

@pytest.mark.parametrize("field",["magnetic_rho","electric_rho","laser_rho","markov_rho"])
@pytest.mark.parametrize("value",[-1.01,1.01,math.nan])
def test_invalid_correlations(field,value):
    with pytest.raises(ValueError):replace(m.Settings(),**{field:value})

@pytest.mark.parametrize("v",[-.1,1.1])
def test_spectator_contrast_validation(v):
    with pytest.raises(ValueError):m.Settings(spectator_contrast=v)

def test_identity_and_species():
    assert m.SPECIES=="229Th3+" and "nuclear" in m.ENCODING
    assert m.TH.charge_e==3

def test_thermal_bose_relation():
    assert m.thermal_nbar(0,1e6)==0
    assert m.thermal_nbar(15.77e-6,1e6)==pytest.approx(.05,rel=.005)
    assert m.thermal_nbar(30e-6,1e6)>m.thermal_nbar(15e-6,1e6)
    assert m.thermal_nbar(1e-10,1e6)==0

def test_field_relaxation_is_assumption():
    p=m.Settings(magnetic_rms_uT=0)
    assert m.rates(p)["effective"]==pytest.approx(math.log(2)/1400)
    assert m.rates(replace(p,magnetic_bias_uT=10))["effective"]>m.rates(p)["effective"]
    assert m.rates(replace(p,ambient_K=350))["effective"]>m.rates(p)["effective"]

@pytest.mark.parametrize("rho",[-1.,-.5,0,.5,1.])
@pytest.mark.parametrize("echo",[False,True])
def test_covariance_psd(rho,echo):
    p=m.Settings(magnetic_rho=rho,electric_rho=rho,laser_rho=rho,markov_rho=rho)
    cov=m.phase_covariance(.1,p,echo)
    assert np.linalg.eigvalsh(cov).min()>=-1e-12
    assert cov[0,1]==pytest.approx(rho*cov[0,0])
    assert np.allclose(m.phase_covariance(0,p),0)

def test_echo_cancels_static_noise():
    p=m.Settings(electric_rms_V_m=0,laser_rms_hz=0,markov_rate_s=0)
    assert m.phase_covariance(1,p,True)[0,0]==0
    assert m.phase_covariance(1,p)[0,0]==pytest.approx((2*math.pi)**2)

def test_echo_ou_not_perfect():
    p=m.Settings(magnetic_rms_uT=0,markov_rate_s=0)
    assert 0<m.phase_covariance(.1,p,True)[0,0]<m.phase_covariance(.1,p)[0,0]

def test_white_echo_same():
    p=m.Settings(magnetic_rms_uT=0,electric_rms_V_m=0,laser_rms_hz=0)
    assert np.allclose(m.phase_covariance(1,p,True),m.phase_covariance(1,p))

def test_common_mode_odd_coherence():
    p=m.Settings(magnetic_rho=1,electric_rho=1,laser_rho=1,markov_rho=1)
    assert m.coherence(1,p,"storage",kind="odd")==pytest.approx(math.exp(-m.rates(p)["effective"]))
    assert m.coherence(1,p,"storage",kind="even")<m.coherence(1,p,"storage",kind="odd")

def test_anticorrelated_even_coherence():
    p=m.Settings(magnetic_rho=-1,electric_rho=-1,laser_rho=-1,markov_rho=-1)
    assert m.coherence(1,p,"storage",kind="even")==pytest.approx(math.exp(-m.rates(p)["effective"]))

def test_active_loss_not_storage_coherence():
    p=m.Settings()
    assert m.coherence(1,p,"active",conditional=True)==pytest.approx(m.coherence(1,p,"storage"))
    assert m.coherence(1,p,"active")<m.coherence(1,p,"storage")

def test_one_e_crossing():
    p=m.Settings()
    for echo in (False,True):
        t=m.one_e_time(p,echo=echo)
        assert m.coherence(t,p,echo=echo)==pytest.approx(math.exp(-1))

def test_bad_encoding_kind():
    with pytest.raises(ValueError):m.coherence(1,m.Settings(),"unknown")
    with pytest.raises(ValueError):m.coherence(1,m.Settings(),kind="unknown")

def test_gaussian_channel_identity():
    assert np.allclose(m.dephasing_channel(np.zeros((2,2))),np.eye(16))

def test_gaussian_protected_odd():
    ch=m.dephasing_channel(np.ones((2,2)))
    r=np.zeros((4,4));r[1,2]=1
    assert np.allclose((ch@r.ravel()).reshape(4,4),r)
    r=np.zeros((4,4));r[0,3]=1
    assert (ch@r.ravel()).reshape(4,4)[0,3]==pytest.approx(math.exp(-2))

@pytest.mark.parametrize("cov",[np.array([[1,2],[2,1]]),np.ones((3,3)),np.array([[1,0],[1,1]]),np.full((2,2),math.nan)])
def test_invalid_covariance(cov):
    with pytest.raises(ValueError):m.dephasing_channel(cov)

def test_persistent_static_variance_quadratic():
    p=m.Settings(electric_rms_V_m=0,laser_rms_hz=0,markov_rate_s=0)
    v=m.repeated_phase(p,.01,10)
    assert v["persistent_variance"]==pytest.approx(10*v["resampled_variance"])
    assert v["persistent_phase_contrast"]<v["resampled_phase_contrast"]

def test_white_variance_additive():
    p=m.Settings(magnetic_rms_uT=0,electric_rms_V_m=0,laser_rms_hz=0)
    v=m.repeated_phase(p,.01,10)
    assert v["persistent_variance"]==pytest.approx(v["resampled_variance"])

@pytest.mark.parametrize("segments",[0,-1,1.5,True])
def test_invalid_segments(segments):
    with pytest.raises(ValueError):m.repeated_phase(m.Settings(),.01,segments)

def test_temperature_heating_and_mode_are_separate():
    p=m.Settings()
    _,e=m.ion_env(p)
    _,hot=m.ion_env(replace(p,ambient_K=600))
    _,mode=m.ion_env(replace(p,mode_temperature_K=2*p.mode_temperature_K))
    assert hot.heating_th_quanta_s==pytest.approx(2*e.heating_th_quanta_s)
    assert hot.nbar==e.nbar
    assert mode.nbar>e.nbar and mode.heating_th_quanta_s==e.heating_th_quanta_s

def test_perfect_x_limit():
    p=m.Settings(half_life_s=1e12,active_loss_scale=0,magnetic_rms_uT=0,electric_rms_V_m=0,
                 laser_rms_hz=0,markov_rate_s=0,angle_error_fraction=0)
    assert np.allclose(m.x_channel(p),m.unitary(m.X),atol=1e-10)

def test_detuned_x():
    p=m.Settings()
    a=m.avg_metrics(m.X,m.x_channel(p))["unconditional_fidelity"]
    b=m.avg_metrics(m.X,m.x_channel(replace(p,magnetic_bias_uT=100)))["unconditional_fidelity"]
    assert b<a

def test_ms_loss_inherited():
    p=m.Settings();out,t,_=m.two_gate(p)
    r=m.avg_metrics(m.TARGET,out)
    assert r["survival"]==pytest.approx(math.exp(-2*m.TH.ms_loss_s*t))
    assert r["unconditional_fidelity"]<=r["survival"]

def test_gate_maps_positive():
    p=m.Settings()
    for ch,dim in ((m.x_channel(p),2),(m.two_gate(p)[0],4)):
        for k in range(dim):
            r=np.zeros((dim,dim),complex);r[k,k]=1
            out=(ch@r.ravel()).reshape(dim,dim)
            assert np.linalg.eigvalsh(out).min()>=-1e-10
            assert 0<=np.trace(out).real<=1+1e-10

def test_spectator_disturbance():
    p=m.Settings(crosstalk_rad=0,spectator_contrast=1)
    assert m.simultaneous(replace(p,spectator_contrast=.5))["unconditional_fidelity"]<m.simultaneous(p)["unconditional_fidelity"]

def test_evaluate_bounds():
    r=m.evaluate(m.Settings())
    for name in ("X_Favg","MS_Favg","X_survival","MS_survival","MS_bell_fidelity","simultaneous_X_Favg","transport_corrected_Favg"):
        assert 0<=r[name]<=1
    assert r["MS_Favg"]==pytest.approx(r["MS_conditional"]*r["MS_survival"])

@pytest.mark.parametrize("n",[0,1,1.5,True])
def test_invalid_sample_count(n):
    with pytest.raises(ValueError):m.samples_lhs(n,229)

def test_reproducible_lhs_and_stratification():
    a=m.samples_lhs(12,229)
    assert a==m.samples_lhs(12,229)
    assert a!=m.samples_lhs(12,230)
    for k,(lo,hi) in m.BOUNDS.items():
        x=np.array([getattr(p,k) for p in a])
        assert np.all((lo<=x)&(x<=hi))
        assert sorted(np.floor(12*(x-lo)/(hi-lo)).astype(int))==list(range(12))

def test_summary_percentiles_and_index():
    rows=[dict.fromkeys(m.METRICS,x) for x in (3,1,2)]
    s=m.summarize(rows)["MS_Favg"]
    assert s["median"]==2 and s["sample_index_min"]==1 and s["sample_index_max"]==0

def test_outputs(tmp_path):
    r=m.run(tmp_path,4,229)
    assert r["samples"]==4 and r["species"]==m.SPECIES
    assert 0<=r["ld_screen_pass_fraction"]<=1
    assert 0<=r["illustrative_joint_yield_all_samples"]<=1
    assert json.loads((tmp_path/"environment_summary.json").read_text())["seed"]==229
    for name,n in (("uncertainty_samples",4),("rank_sensitivity",len(m.METRICS)*len(m.BOUNDS)),
                   ("one_at_a_time",2*len(m.BOUNDS)),("long_duration_coherence",52),("persistent_phase",8)):
        with (tmp_path/(name+".csv")).open() as f:assert len(list(csv.DictReader(f)))==n
