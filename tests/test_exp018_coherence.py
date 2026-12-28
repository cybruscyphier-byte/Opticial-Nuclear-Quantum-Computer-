import math
from dataclasses import replace

import numpy as np
import pytest
from scipy.linalg import expm
from scipy.integrate import quad

from th229_qccd import exp018_coherence as m
from th229_qccd.exp014_branching import liouvillian,transition

IDEAL=m.Idle(nuclear_decay_s=0,electronic_loss_s=0,pure_dephasing_s=0,
             intermediate_decay_s=0,intermediate_detuning_hz=0)
PLUS=(m.ket(m.G)+m.ket(m.M))/math.sqrt(2)


@pytest.mark.parametrize("t",[0.,.01,.5,2.])
def test_static_phase_variance(t):
    n=m.FrequencyNoise("static",2.)
    assert m.phase_variance(t,n)==pytest.approx((4*math.pi*t)**2)
    assert m.filter_variance(t,(n,),True)==0


@pytest.mark.parametrize("tau",[1e-5,.02,1.,100.,1e8])
def test_ou_variance_against_stable_quadrature(tau):
    t=.4
    n=m.FrequencyNoise("ou",.7,tau)
    # Change integration variable to avoid missing very short correlation.
    upper=min(t/tau,50.)
    expected=(2*math.pi*.7)**2*2*tau*quad(lambda x:(t-tau*x)*math.exp(-x),0,upper,epsabs=1e-12)[0]
    assert m.phase_variance(t,n)==pytest.approx(expected,rel=1e-9,abs=1e-12)


@pytest.mark.parametrize("tau",[.001,.1,10.,1e9])
def test_half_covariance_and_variance(tau):
    n=m.FrequencyNoise("ou",1.,tau)
    cov,diff=m.half_statistics(.6,n)
    expected=(2*math.pi*tau*(-math.expm1(-.3/tau)))**2
    assert cov==pytest.approx(expected,rel=1e-10,abs=1e-14)
    assert cov+diff==pytest.approx(m.phase_variance(.3,n),rel=1e-10)
    assert diff>=0


def test_echo_variance_near_static_nonzero():
    tau=1e9; t=.2
    n=m.FrequencyNoise("ou",1.,tau)
    expected=(2*math.pi)**2*t**3/(6*tau)
    assert m.filter_variance(t,(n,),True)==pytest.approx(expected,rel=1e-8)


def test_echo_variance_fast_noise_limit():
    n=m.FrequencyNoise("ou",1.,1e-6)
    r=m.filter_variance(1.,(n,))
    e=m.filter_variance(1.,(n,),True)
    assert e/r==pytest.approx(1,rel=1e-5)


def test_independent_noise_variances_add():
    a=m.FrequencyNoise("a",1.)
    b=m.FrequencyNoise("b",.2,.2)
    for echo in (False,True):
        assert m.filter_variance(.3,(a,b),echo)==pytest.approx(
            m.filter_variance(.3,(a,),echo)+m.filter_variance(.3,(b,),echo))


def test_field_conversion_absolute_sensitivity():
    assert m.frequency_from_field("B",-1e6,2e-6).sigma_hz==pytest.approx(2.)


@pytest.mark.parametrize("echo",[False,True])
def test_nuclear_only_coherence_limit(echo):
    p=replace(IDEAL,nuclear_decay_s=1/m.NUCLEAR_T1_S)
    assert m.coherence_time(p,echo=echo)==pytest.approx(2*m.NUCLEAR_T1_S)


def test_electronic_loss_limits_unconditional_not_conditional():
    p=replace(IDEAL,electronic_loss_s=2.)
    assert m.coherence_time(p)==pytest.approx(.5)
    assert m.coherence_time(p,conditional=True) is None


def test_static_noise_ramsey_gaussian_1e():
    n=m.FrequencyNoise("static",2.)
    assert m.coherence_time(IDEAL,(n,))==pytest.approx(math.sqrt(2)/(4*math.pi))
    assert m.coherence_time(IDEAL,(n,),True) is None


def test_markov_dephasing_not_refocused():
    p=replace(IDEAL,pure_dephasing_s=3.)
    assert m.coherence_time(p)==pytest.approx(1/3)
    assert m.coherence_time(p,echo=True)==pytest.approx(1/3)


def test_ou_echo_improves_ramsey():
    n=m.FrequencyNoise("mixed",1.,.3)
    assert m.coherence_time(IDEAL,(n,),True)>m.coherence_time(IDEAL,(n,))


def test_no_crossing_within_horizon():
    assert m.coherence_time(replace(IDEAL,pure_dephasing_s=.1),max_time_s=1.) is None


@pytest.mark.parametrize("t",[0.,.001,.4,3.])
def test_idle_matches_independent_lindblad_exponential(t):
    p=m.Idle(nuclear_decay_s=.4,electronic_loss_s=.2,pure_dephasing_s=.1,
             intermediate_decay_s=2.,intermediate_to_ground=.7,
             detuning_hz=3.,intermediate_detuning_hz=5.)
    h=np.diag([0.,-5.,-3.,0.])*2*math.pi
    jumps=[math.sqrt(.4)*transition(m.G,m.M),
           math.sqrt(.2)*transition(m.LOSS,m.G),math.sqrt(.2)*transition(m.LOSS,m.M),
           math.sqrt(1.4)*transition(m.G,m.E),math.sqrt(.6)*transition(m.LOSS,m.E),
           math.sqrt(.1/2)*(transition(m.G,m.G)-transition(m.M,m.M))]
    h=h.astype(complex)
    assert np.allclose(m.idle_channel(t,p),expm(liouvillian(h,jumps)*t),atol=1e-11)


def test_equal_decay_rate_feed():
    p=replace(IDEAL,electronic_loss_s=2.,intermediate_decay_s=2.,intermediate_to_ground=.6)
    out=m.unvec(m.idle_channel(.2,p) @ m.vec(m.projector(m.ket(m.E))))
    assert out[m.G,m.G].real==pytest.approx(.6*2*.2*math.exp(-.4))


def test_nuclear_relaxation_preserves_total_active_population():
    p=replace(IDEAL,nuclear_decay_s=1.)
    out=m.unvec(m.idle_channel(1.,p) @ m.vec(m.projector(m.ket(m.M))))
    assert out[m.G,m.G].real==pytest.approx(1-math.exp(-1))
    assert out[m.M,m.M].real==pytest.approx(math.exp(-1))


def test_loss_is_absorbing():
    rho=m.projector(m.ket(m.LOSS))
    assert np.allclose(m.unvec(m.idle_channel(1.) @ m.vec(rho)),rho)


@pytest.mark.parametrize("echo",[False,True])
@pytest.mark.parametrize("t",[.001,.2,1.])
def test_full_channels_match_ideal_envelope(echo,t):
    p=replace(IDEAL,nuclear_decay_s=.2,electronic_loss_s=.3,pure_dephasing_s=.1,detuning_hz=5.)
    noises=(m.FrequencyNoise("static",.4),m.FrequencyNoise("ou",.7,.3))
    ch=m.echo_idle_channel(t,m.ideal_pi_channel(),p,noises) if echo else m.ramsey_idle_channel(t,p,noises)
    rho=m.unvec(ch @ m.vec(m.projector(PLUS)))
    assert 2*abs(rho[m.G,m.M])==pytest.approx(m.envelope(t,p,noises,echo))
    assert np.trace(rho).real==pytest.approx(1)
    assert (rho[m.G,m.G]+rho[m.M,m.M]).real==pytest.approx(math.exp(-.3*t))


def test_static_echo_cancels_mean_and_random_detuning():
    p=replace(IDEAL,detuning_hz=7.2)
    out=m.unvec(m.echo_idle_channel(.73,m.ideal_pi_channel(),p,(m.FrequencyNoise("static",12.),))
                @ m.vec(m.projector(PLUS)))
    assert np.allclose(out,m.projector(PLUS),atol=1e-12)


def test_ramsey_phase_sign_and_fringe():
    p=replace(IDEAL,detuning_hz=2.)
    out=m.unvec(m.ramsey_idle_channel(.125,p) @ m.vec(m.projector(PLUS)))
    assert out[m.G,m.M]==pytest.approx(-.5j)


def test_echo_without_pulse_is_ramsey():
    p=replace(IDEAL,detuning_hz=1.3)
    noises=(m.FrequencyNoise("ou",.7,.2),m.FrequencyNoise("static",.1))
    assert np.allclose(m.echo_idle_channel(.3,np.eye(m.N*m.N),p,noises),
                       m.ramsey_idle_channel(.3,p,noises),atol=1e-12)


def test_correlated_average_with_imperfect_pulse_against_gaussian_quadrature():
    # Independent numerical Gauss-Hermite integration over correlated phases.
    p=replace(IDEAL,detuning_hz=.3)
    n=m.FrequencyNoise("ou",.3,.2)
    t=.2
    c,d=m.half_statistics(t,n)
    eig=np.linalg.cholesky(np.array([[c+d,c],[c,c+d]]))
    a=m.idle_channel(t/2,p)
    pulse=m.rotation_channel(m.rx(.8),replace(m.Parameters(),gamma_s=0,gamma_p=0))
    mid=a@pulse@a
    nodes,weights=np.polynomial.hermite.hermgauss(14)
    avg=np.zeros_like(mid)
    for i,x in enumerate(nodes):
        for j,y in enumerate(nodes):
            phi=eig @ (math.sqrt(2)*np.array([x,y]))
            avg+=weights[i]*weights[j]/math.pi * (
                np.exp(1j*m.Q*phi[1])[:,None]*mid*np.exp(1j*m.Q*phi[0])[None,:])
    assert np.allclose(avg,m.echo_idle_channel(t,pulse,p,(n,)),atol=1e-9)


@pytest.mark.parametrize("echo",[False,True])
def test_noisy_channel_is_cptp(echo):
    p=m.Idle()
    noises=(m.FrequencyNoise("static",.8),m.FrequencyNoise("ou",.4,.2))
    ch=m.echo_idle_channel(.3,m.pulse_channels()[1],p,noises) if echo else m.ramsey_idle_channel(.3,p,noises)
    assert np.allclose(m.vec(np.eye(m.N))@ch,m.vec(np.eye(m.N)),atol=1e-7)
    choi=np.zeros((m.N*m.N,m.N*m.N),complex)
    for i in range(m.N):
        for j in range(m.N):
            unit=np.zeros((m.N,m.N),complex); unit[i,j]=1
            choi[i*m.N:(i+1)*m.N,j*m.N:(j+1)*m.N]=m.unvec(ch@m.vec(unit))
    assert np.allclose(choi,choi.conj().T,atol=1e-7)
    assert min(np.linalg.eigvalsh((choi+choi.conj().T)/2))>=-1e-7


def test_finite_pulse_echo_preserves_more_coherence_static():
    n=(m.FrequencyNoise("static",1.),)
    pulses=m.pulse_channels()
    r=m.fringe_point(.6,m.Idle(),n,False,pulses)
    e=m.fringe_point(.6,m.Idle(),n,True,pulses)
    assert e["pre_analysis_coherence"]>r["pre_analysis_coherence"]
    assert e["pre_analysis_survival"]<.5
    assert 0<=e["reported_zero_after_analyzer"]<=1


def test_finite_ramsey_fringe_period():
    pulses=m.pulse_channels(replace(m.Parameters(),gamma_p=0,gamma_s=0))
    p=replace(IDEAL,detuning_hz=2.)
    assert m.fringe_point(0,p,pulses=pulses)["true_ground_after_analyzer"]>.999
    assert m.fringe_point(.25,p,pulses=pulses)["true_ground_after_analyzer"]<1e-5


@pytest.mark.parametrize("sigma",[-1.,float("nan"),float("inf")])
def test_bad_noise_sigma(sigma):
    with pytest.raises(ValueError): m.FrequencyNoise("test",sigma)


@pytest.mark.parametrize("tau",[0.,-1.,float("inf"),float("nan")])
def test_bad_tau(tau):
    with pytest.raises(ValueError): m.FrequencyNoise("test",1.,tau)


@pytest.mark.parametrize("t",[-1.,float("nan"),float("inf")])
def test_bad_time(t):
    with pytest.raises(ValueError): m.idle_channel(t)


@pytest.mark.parametrize("kwargs",[{"nuclear_decay_s":-1},{"electronic_loss_s":float("inf")},
                                  {"pure_dephasing_s":-1},{"intermediate_to_ground":1.1},
                                  {"detuning_hz":float("nan")}])
def test_bad_idle_parameters(kwargs):
    with pytest.raises(ValueError): m.Idle(**kwargs)


def test_bad_pi_channel():
    with pytest.raises(ValueError): m.echo_idle_channel(.1,np.eye(2))


def test_output_files(tmp_path):
    s=m.run(tmp_path)
    assert len(s["cases"])==6
    assert len(s["finite_pulse_cases"])==4
    assert s["cases"]["hypothetical_nuclear_limit"]["echo_T2_s"]==pytest.approx(2*m.NUCLEAR_T1_S)
    for name in ("coherence_summary.json","coherence_envelopes.csv","ramsey_echo_traces.csv"):
        assert (tmp_path/name).stat().st_size>0
