from dataclasses import replace
import json
import math

import numpy as np
import pytest
from scipy.integrate import quad

from th229_qccd.exp018_coherence import FrequencyNoise,filter_variance,phase_variance
from th229_qccd.exp025_teleportation import Memory,idle_channel,teleport_channel,memory_factors
from th229_qccd.exp027_register_handoff import local_coefficients,ghz_metrics
from th229_qccd.exp029_phase_mitigation import (
    Sequence,Pilot,Noise,Experiment,pulse_centers,intervals,signed_area,
    covariance_matrix,weighted_covariance,phase_statistics,protective_coefficients,
    handoff_reference,evaluate,run,
)


@pytest.mark.parametrize("family,pulses",[("bad",0),("ramsey",1),("cpmg",0),("udd",0),("cpmg",-1),("udd",33),("cpmg",1.5),("cpmg",True)])
def test_invalid_sequence(family,pulses):
    with pytest.raises(ValueError):Sequence(family,pulses)


@pytest.mark.parametrize("bad",[-1,np.inf,np.nan])
def test_invalid_pulse_time(bad):
    with pytest.raises(ValueError):Sequence(pulse_s=bad)


@pytest.mark.parametrize("bad",[-.1,1.1,np.nan,np.inf])
def test_invalid_pulse_error(bad):
    with pytest.raises(ValueError):Sequence(depolarize_per_pulse=bad)


@pytest.mark.parametrize("bad",[-.5,.5,np.inf,np.nan])
def test_invalid_timing_shift(bad):
    with pytest.raises(ValueError):Sequence("cpmg",1,shift_fraction=bad)


@pytest.mark.parametrize("field",["latency_s","readout_sigma_rad"])
@pytest.mark.parametrize("bad",[-1,np.inf,np.nan])
def test_invalid_pilot_values(field,bad):
    with pytest.raises(ValueError):Pilot(**{field:bad})


@pytest.mark.parametrize("bad",[-1.1,1.1,np.inf,np.nan])
def test_invalid_correlation(bad):
    with pytest.raises(ValueError):Pilot(optical_correlation=bad)


def test_invalid_pilot_mode():
    with pytest.raises(ValueError):Pilot(mode="wrong")


@pytest.mark.parametrize("bad",[-1,np.inf,np.nan])
def test_bad_optical_sigma(bad):
    with pytest.raises(ValueError):Noise(optical_sigma_rad=bad)


@pytest.mark.parametrize("field",["common","independent","background"])
def test_wrong_noise(field):
    with pytest.raises(ValueError):Noise(**{field:None})


@pytest.mark.parametrize("bad",[0,1,33,1.5,True])
def test_invalid_qubits(bad):
    with pytest.raises(ValueError):Experiment(qubits=bad)


@pytest.mark.parametrize("bad",[0,-1,np.inf,np.nan])
def test_invalid_free_time(bad):
    with pytest.raises(ValueError):Experiment(free_s=bad)


@pytest.mark.parametrize("field",["resource_age_slots","handoff_wait_slots"])
@pytest.mark.parametrize("bad",[-1,1.5,True])
def test_invalid_handoff_timing(field,bad):
    with pytest.raises(ValueError):Experiment(**{field:bad})


def test_centers():
    assert pulse_centers("cpmg",4)==pytest.approx([.125,.375,.625,.875])
    assert pulse_centers("udd",2)==pytest.approx([.25,.75])


@pytest.mark.parametrize("family,count",[("ramsey",0),("cpmg",1),("cpmg",4),("udd",4),("udd",8)])
def test_intervals_and_time_accounting(family,count):
    seq=Sequence(family,count)
    seg=intervals(seq,.1)
    assert sum(b-a for a,b,_ in seg)==pytest.approx(.1)
    assert seg[-1][1]==pytest.approx(.1+count*seq.pulse_s)
    assert all(seg[i+1][0]-seg[i][1]==pytest.approx(seq.pulse_s) for i in range(count))
    assert [s for _,_,s in seg]==[(-1.)**i for i in range(count+1)]


@pytest.mark.parametrize("family,count",[("cpmg",1),("cpmg",2),("cpmg",4),("udd",4),("udd",8)])
def test_static_noise_cancelled(family,count):
    n=FrequencyNoise("static",2.,None)
    s=intervals(Sequence(family,count),.1)
    assert signed_area(s)==pytest.approx(0,abs=1e-15)
    assert weighted_covariance(s,s,n)==pytest.approx(0,abs=1e-15)


@pytest.mark.parametrize("tau",[None,.005,.1,5.,1e6])
def test_ramsey_matches_exp018(tau):
    n=FrequencyNoise("test",.7,tau)
    s=intervals(Sequence(),.1)
    assert weighted_covariance(s,s,n)==pytest.approx(phase_variance(.1,n),abs=1e-12)


@pytest.mark.parametrize("tau",[None,.005,.1,5.,1e6])
def test_hahn_matches_exp018_zero_pulse_duration(tau):
    n=FrequencyNoise("test",.7,tau)
    s=intervals(Sequence("cpmg",1,pulse_s=0),.1)
    assert weighted_covariance(s,s,n)==pytest.approx(filter_variance(.1,[n],echo=True),abs=1e-12)


def test_covariance_matrix_psd():
    edges=[-.03,0.,.01,.04,.08,.1]
    c=covariance_matrix(edges,FrequencyNoise("test",.9,.04))
    assert c==pytest.approx(c.T)
    assert np.linalg.eigvalsh(c).min()>=-1e-12


def test_covariance_matches_independent_quadrature_overlaps():
    n=FrequencyNoise("test",.5,.04)
    a=[(0,.05,1),(.06,.11,-1)]
    b=[(-.01,.03,1),(.04,.10,-1)]
    expected=0.
    for lo,hi,y in a:
        for ll,hh,z in b:
            def f(t):
                points=[t] if ll<t<hh else None
                return quad(lambda u:math.exp(-abs(t-u)/n.tau_s),ll,hh,points=points,epsabs=1e-11)[0]
            cuts=[t for t in (ll,hh) if lo<t<hi]
            expected+=y*z*quad(f,lo,hi,points=cuts,epsabs=1e-11)[0]*(2*np.pi*n.sigma_hz)**2
    assert weighted_covariance(a,b,n)==pytest.approx(expected,abs=1e-10)


def test_nonoverlap_decay():
    n=FrequencyNoise("test",1.,.1)
    a=[(0,.1,1)]
    near=[(.1,.2,1)];far=[(.3,.4,1)]
    assert weighted_covariance(a,far,n)==pytest.approx(weighted_covariance(a,near,n)*math.exp(-2))


def test_timing_error_leaves_static_phase():
    n=FrequencyNoise("test",1.,None)
    seq=Sequence("cpmg",1,shift_fraction=.05)
    s=intervals(seq,.1)
    assert signed_area(s)==pytest.approx(.01)
    assert weighted_covariance(s,s,n)==pytest.approx((2*np.pi*.01)**2)


def test_optimal_gain_improves_phase_variance():
    a=phase_statistics()
    b=phase_statistics(Experiment(pilot=Pilot("optimal")))
    c=phase_statistics(Experiment(pilot=Pilot("unity")))
    assert b["residual_common_variance_rad2"]<=a["residual_common_variance_rad2"]
    assert b["residual_common_variance_rad2"]<=c["residual_common_variance_rad2"]+1e-12


def test_perfect_pilot_eliminates_common_noise():
    p=Pilot("optimal",latency_s=0,readout_sigma_rad=0,optical_correlation=1)
    c=Experiment(pilot=p)
    st=phase_statistics(c)
    assert st["tracking_gain"]==pytest.approx(1.)
    assert st["residual_common_variance_rad2"]==pytest.approx(0,abs=1e-12)
    assert st["independent_frequency_variance_rad2"]>0.


def test_noiseless_pilot_zero_variance_safe():
    n=Noise(FrequencyNoise("zero",0),FrequencyNoise("zero",0),0,Memory(0,0))
    p=Pilot("optimal",latency_s=0,readout_sigma_rad=0)
    s=phase_statistics(Experiment(noise=n,pilot=p))
    assert s["tracking_gain"]==0
    assert s["residual_common_variance_rad2"]==0


def test_unity_can_worsen_noisy_pilot():
    p=Pilot("unity",readout_sigma_rad=10)
    assert phase_statistics(Experiment(pilot=p))["residual_common_variance_rad2"]>phase_statistics()["residual_common_variance_rad2"]


def test_old_reference_worse_than_fresh():
    a=phase_statistics(Experiment(pilot=Pilot("optimal",latency_s=0)))
    b=phase_statistics(Experiment(pilot=Pilot("optimal",latency_s=.5)))
    assert b["residual_common_variance_rad2"]>a["residual_common_variance_rad2"]


def test_independent_errors_not_removed_by_pilot():
    a=phase_statistics();b=phase_statistics(Experiment(pilot=Pilot("optimal")))
    assert a["independent_frequency_variance_rad2"]==pytest.approx(b["independent_frequency_variance_rad2"])


def test_optical_noise_floor_not_refocused():
    cfg=Experiment(sequence=Sequence("cpmg",8))
    assert phase_statistics(cfg)["residual_common_variance_rad2"]>=cfg.noise.optical_sigma_rad**2


def test_zero_background_and_noise_identity():
    n=Noise(FrequencyNoise("zero",0),FrequencyNoise("zero",0),0,Memory(0,0))
    s=Sequence("cpmg",4,depolarize_per_pulse=0)
    r=evaluate(Experiment(sequence=s,noise=n))
    assert r["ideal_input_ghz_fidelity"]==pytest.approx(1.)
    assert r["handoff_ghz_fidelity"]==pytest.approx(r["handoff_base_ghz_fidelity"])


def test_pulse_depolarization_composes():
    s=Sequence("cpmg",4,depolarize_per_pulse=.02)
    assert phase_statistics(Experiment(sequence=s))["pulse_depolarization"]==pytest.approx(1-.98**4)


def test_protective_coeff_matches_explicit_channel():
    weights=[.8,.1,.05,.05];pre=(.9,.85)
    coeff=local_coefficients(weights,pre)
    cfg=Experiment(sequence=Sequence("cpmg",4))
    st=phase_statistics(cfg);bg=cfg.noise.background
    b,c=memory_factors(bg,st["wall_s"]);c*=math.exp(-st["independent_frequency_variance_rad2"]/2)
    d=st["pulse_depolarization"]
    def channel(x):
        y=idle_channel(teleport_channel(idle_channel(x,*pre),weights),b,c)
        return (1-d)*y+d*np.trace(y)*np.eye(2)/2
    a=channel(np.diag([1.,0.]));z=channel(np.diag([0.,1.]));q=channel(np.array([[0.,1.],[0.,0.]]))
    expected=[a[0,0].real,z[0,0].real,a[1,1].real,z[1,1].real,q[0,1].real,q[1,0].real]
    assert protective_coefficients(coeff,st,bg)==pytest.approx(expected)


@pytest.mark.parametrize("n",[2,4,8,16,32])
def test_correlated_scaling_pure_phase(n):
    cfg=Experiment(qubits=n,pilot=Pilot("optimal"))
    r=evaluate(cfg)
    assert r["pure_phase_coherence"]==pytest.approx(math.exp(-.5*(n*n*r["residual_common_variance_rad2"]+n*r["independent_frequency_variance_rad2"])))
    assert 0<=r["handoff_ghz_fidelity"]<=1


def test_common_phase_n_squared():
    noise=Noise(FrequencyNoise("static",0),FrequencyNoise("static",0),.15,Memory(0,0))
    r2=evaluate(Experiment(qubits=2,noise=noise))
    r4=evaluate(Experiment(qubits=4,noise=noise))
    assert r4["pure_phase_coherence"]==pytest.approx(r2["pure_phase_coherence"]**4)


def test_independent_phase_linear_n():
    noise=Noise(FrequencyNoise("zero",0),FrequencyNoise("static",.2),0,Memory(0,0))
    r2=evaluate(Experiment(qubits=2,noise=noise))
    r4=evaluate(Experiment(qubits=4,noise=noise))
    assert r4["pure_phase_coherence"]==pytest.approx(r2["pure_phase_coherence"]**2)


def test_monte_carlo_matches_analytical():
    r=evaluate(Experiment(qubits=8,sequence=Sequence("cpmg",1),pilot=Pilot("optimal")),monte_carlo=20000)
    assert abs(r["mc_pure_phase_coherence"]-r["pure_phase_coherence"])<5*r["mc_standard_error"]+1e-12


def test_mc_reproducibility():
    assert evaluate(monte_carlo=100,seed=19)==evaluate(monte_carlo=100,seed=19)


def test_handoff_probability_unchanged_by_protection():
    a=evaluate();b=evaluate(Experiment(sequence=Sequence("cpmg",1),pilot=Pilot("optimal")))
    assert a["handoff_full_delivery_probability"]==pytest.approx(b["handoff_full_delivery_probability"])
    assert b["handoff_ghz_fidelity"]>a["handoff_ghz_fidelity"]
    assert b["handoff_unconditional_ghz_fidelity"]==pytest.approx(b["handoff_ghz_fidelity"]*b["handoff_full_delivery_probability"])


def test_handoff_reference_age_matters():
    a,_=handoff_reference(4,0,0);b,_=handoff_reference(4,10,5)
    assert ghz_metrics([a]*4)["ghz_fidelity"]>ghz_metrics([b]*4)["ghz_fidelity"]


def test_high_pulse_error_can_hurt():
    a=evaluate(Experiment(sequence=Sequence("cpmg",4,depolarize_per_pulse=.02),pilot=Pilot("optimal")))
    b=evaluate(Experiment(sequence=Sequence("cpmg",1),pilot=Pilot("optimal")))
    assert a["handoff_ghz_fidelity"]<b["handoff_ghz_fidelity"]


@pytest.mark.parametrize("bad",[-1,1.5,True])
def test_invalid_mc_count(bad):
    with pytest.raises(ValueError):evaluate(monte_carlo=bad)


def test_invalid_seed():
    with pytest.raises(ValueError):evaluate(seed=-1)


def test_output_files(tmp_path):
    r=run(tmp_path,samples=10)
    assert len(r["cases"])==17
    assert len(r["size_sweep"])==35
    assert len(r["pulse_sweep"])==10
    assert all(x["wall_s"]==pytest.approx(.132) for x in r["pulse_sweep"])
    assert len(r["latency_sweep"])==8
    assert set(p.name for p in tmp_path.iterdir())=={"phase_summary.json","phase_cases.csv","phase_size_sweep.csv","pulse_budget_sweep.csv","pilot_latency_sweep.csv"}
    assert json.loads((tmp_path/"phase_summary.json").read_text())["cases"]["ramsey"]["mc_samples"]==10
