import math,json,csv
from dataclasses import replace
import numpy as np
import pytest
from th229_qccd import exp045_reference_comparison as m

@pytest.mark.parametrize("ion",[m.TH,m.CA])
def test_physical_profile(ion):
    assert ion.frequency_hz>0 and ion.t1_low_s<=ion.t1_s<=ion.t1_high_s

def test_th_is_triply_charged_and_nuclear():
    assert m.TH.charge_e==3 and "nuclear" in m.TH.encoding
    assert m.TH.t1_s==pytest.approx(1400/math.log(2))

def test_ca_is_optical_not_nuclear():
    assert m.CA.charge_e==1 and "electronic" in m.CA.encoding
    assert m.CA.t1_s==1.168 and m.CA.mass_kg<m.TH.mass_kg

@pytest.mark.parametrize("field",["mass_kg","charge_e","wavelength_nm","t1_s","pi_s"])
@pytest.mark.parametrize("value",[0,-1,float("nan"),float("inf")])
def test_bad_ion(field,value):
    with pytest.raises(ValueError):replace(m.TH,**{field:value})

@pytest.mark.parametrize("field",["trap_hz","ou_tau_s","shuttle_s"])
@pytest.mark.parametrize("value",[0,-1,float("nan")])
def test_bad_env_positive(field,value):
    with pytest.raises(ValueError):replace(m.Environment(),**{field:value})

@pytest.mark.parametrize("field",["nbar","heating_th_quanta_s","slow_frequency_hz","pure_dephasing_s","cooling_rate_s"])
def test_bad_env_nonnegative(field):
    with pytest.raises(ValueError):replace(m.Environment(),**{field:-1})

@pytest.mark.parametrize("field",["cooling_loss","cooling_contrast","prep_flip","readout_flip"])
def test_bad_probability(field):
    with pytest.raises(ValueError):replace(m.Environment(),**{field:1.1})

def test_unknown_frequency_policy():
    with pytest.raises(ValueError):m.Environment(frequency_policy="wrong")

def test_equal_hz_and_fractional():
    e=m.Environment()
    assert m.frequency_noises(m.TH,e)==m.frequency_noises(m.CA,e)
    e=replace(e,frequency_policy="equal_fractional")
    assert m.frequency_noises(m.CA,e)[0].sigma_hz/m.frequency_noises(m.TH,e)[0].sigma_hz==pytest.approx(m.CA.frequency_hz/m.TH.frequency_hz)

def test_same_e_field_not_same_heating():
    e=m.Environment()
    assert m.heating(m.TH,e)==pytest.approx(10)
    assert m.heating(m.CA,e)/m.heating(m.TH,e)==pytest.approx(m.TH.mass_kg/(9*m.CA.mass_kg))

def test_zero_heating():
    assert m.heating(m.CA,m.Environment(heating_th_quanta_s=0))==0

def test_eta():
    e=m.Environment()
    assert m.eta_com(m.TH,e)==pytest.approx(.14065,rel=1e-3)
    assert m.eta_com(m.CA,replace(e,trap_hz=4e6))==pytest.approx(m.eta_com(m.CA,e)/2)

def test_coherence_not_lifetime():
    d=m.coherence(m.TH,m.Environment())
    assert d["ramsey_1e_s"]<d["echo_1e_s"]<d["T1_s"]
    assert d["ramsey_conditional_1e_s"]>d["ramsey_1e_s"]

def test_relaxation_only_limit():
    ion=replace(m.TH,idle_loss_s=0)
    e=m.Environment(slow_frequency_hz=0,ou_frequency_hz=0,pure_dephasing_s=0)
    d=m.coherence(ion,e)
    assert d["ramsey_1e_s"]==pytest.approx(2*ion.t1_s)
    assert d["echo_1e_s"]==pytest.approx(2*ion.t1_s)

@pytest.mark.parametrize("ion",[m.TH,m.CA])
def test_idle_map(ion):
    r=np.array([[0,0],[0,1]],complex);t=.2
    out=(m.local_noise(ion,m.Environment(),t)@r.ravel()).reshape(2,2)
    assert np.trace(out).real==pytest.approx(math.exp(-ion.idle_loss_s*t))
    assert out[1,1].real==pytest.approx(math.exp(-ion.idle_loss_s*t-t/ion.t1_s))

def test_identity_at_zero_time():
    assert np.allclose(m.local_noise(m.TH,m.Environment(),0),np.eye(4))

@pytest.mark.parametrize("ion",[m.TH,m.CA])
def test_ms_duration(ion):
    _,t,d=m.ms_channel(ion,m.Environment(),ion.pi_s)
    assert t==pytest.approx(ion.pi_s/d["eta_com"])

def test_ms_ideal_loop():
    ion=replace(m.TH,driven_loss_s=0,ms_loss_s=0,t1_s=1e12,t1_high_s=1e12)
    e=m.Environment(heating_th_quanta_s=0,slow_frequency_hz=0,ou_frequency_hz=0,
                    pure_dephasing_s=0,ms_detuning_hz=0,angle_error_fraction=0)
    ch,_,_=m.ms_channel(ion,e,ion.pi_s)
    assert np.allclose(ch,m.unitary(m.TARGET),atol=1e-10)

@pytest.mark.parametrize("ion",[m.TH,m.CA])
def test_fidelity_and_survival(ion):
    p=m.profile(ion,m.Environment(),ion.pi_s)
    for k in ("X","H","MS"):
        r=p[k]
        assert 0<=r["unconditional_fidelity"]<=r["survival"]+1e-10<=1+1e-10
        assert r["unconditional_fidelity"]==pytest.approx(r["survival"]*r["conditional_fidelity"])
    assert p["MS"]["survival"]==pytest.approx(math.exp(-2*ion.ms_loss_s*p["ms_s"]))
    assert p["logical_error_rate"] is None

def test_recooled_motion_and_phase():
    _,_,d=m.transport(m.TH,m.Environment())
    assert d["nbar_after_recooling"]<d["nbar_before_recooling"]
    assert d["phase_corrected"]["unconditional_fidelity"]>d["uncorrected"]["unconditional_fidelity"]

def test_transport_no_cooling_no_penalty():
    e=m.Environment(cooling_s=0)
    _,t,d=m.transport(m.CA,e)
    assert d["nbar_before_recooling"]==pytest.approx(d["nbar_after_recooling"])
    assert d["phase_corrected"]["survival"]==pytest.approx(1)
    assert t==pytest.approx(e.shuttle_s+e.dwell_s)

def test_transport_motion_mass_scaling():
    e=m.Environment()
    a=m.transport(m.TH,e)[2]["motion_excess"]
    b=m.transport(m.CA,e)[2]["motion_excess"]
    assert a/b==pytest.approx(m.TH.mass_kg/m.CA.mass_kg)

def test_spam_formula():
    e=m.Environment(prep_flip=.1,readout_flip=.2)
    assert m.profile(m.TH,e,m.TH.pi_s)["spam_identity_error"]==pytest.approx(.26)

def test_rb_ideal_inversion():
    ion=replace(m.CA,t1_s=1e12,t1_high_s=1e12)
    e=m.Environment(slow_frequency_hz=0,ou_frequency_hz=0,pure_dephasing_s=0,
                    angle_error_fraction=0,prep_flip=0,readout_flip=0)
    us,parents,lookup=m.group((m.HAD,m.S))
    seq=m.sequences((0,1,4,8),4,229,len(us))
    r=m.rb_compare(ion,e,ion.pi_s,us,parents,lookup,seq)
    assert all(x["true_zero"]==pytest.approx(1) for x in r["rows"])
    assert r["conditional_rb_error_proxy"] is None

def test_rb_matched_transport_increases_time():
    us,parents,lookup=m.group((m.HAD,m.S))
    seq=m.sequences((0,1,4,8),4,229,len(us));e=m.Environment()
    a=m.rb_compare(m.TH,e,m.TH.pi_s,us,parents,lookup,seq)
    b=m.rb_compare(m.TH,e,m.TH.pi_s,us,parents,lookup,seq,True)
    for x,y in zip(a["rows"],b["rows"]):
        assert y["duration_s"]-x["duration_s"]==pytest.approx(e.shuttle_s+e.dwell_s+e.cooling_s)
        assert y["survival"]<x["survival"]

@pytest.mark.parametrize("samples",[0,1,1.5,True])
def test_bad_sample_count(tmp_path,samples):
    with pytest.raises(ValueError):m.run(tmp_path,samples=samples)

def test_output_files(tmp_path):
    data=m.run(tmp_path,samples=2)
    assert len(data["cases"])==5 and len(data["rb"])==16
    assert json.loads((tmp_path/"reference_comparison_summary.json").read_text())["seed"]==229
    with (tmp_path/"comparison_metrics.csv").open() as f:assert len(list(csv.DictReader(f)))==10
    with (tmp_path/"matched_rb.csv").open() as f:assert len(list(csv.DictReader(f)))==16*7
