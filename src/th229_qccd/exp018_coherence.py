"""EXP-018: Ramsey, Hahn echo and idle coherence of the Th-229 3+ nuclear qubit.

Gaussian frequency noise with static or Ornstein-Uhlenbeck correlations.
Exact free-evolution averaging, inherited four-state finite pulse channels.
All environmental parameters are illustrative, not device measurements.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
from dataclasses import dataclass, asdict, replace
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from .exp014_branching import G,E,M,LOSS,N,Parameters,ket,projector,vec,unvec
from .exp017_single_qubit import rotation_channel, rx, ry, bloch_metrics
from .exp016_spam import readout_probabilities

NUCLEAR_T1_S=1400./math.log(2.)
Q=np.array([int(i==M)-int(j==M) for j in range(N) for i in range(N)],float)


def nonnegative(name,x):
    if not math.isfinite(x) or x<0:
        raise ValueError(f"{name} must be finite and nonnegative")
    return x


@dataclass(frozen=True)
class FrequencyNoise:
    """One independent Gaussian frequency component, ordinary Hz.

    tau_s=None denotes a constant random offset per sequence;
    positive tau_s denotes stationary OU noise with exp(-|dt|/tau).
    """
    name: str
    sigma_hz: float
    tau_s: float | None=None

    def __post_init__(self):
        nonnegative("sigma_hz",self.sigma_hz)
        if self.tau_s is not None and (not math.isfinite(self.tau_s) or self.tau_s<=0):
            raise ValueError("tau_s must be positive finite or None")


def frequency_from_field(name, sensitivity_hz_per_unit, rms_field, tau_s=None):
    """Linear sensitivity example, not a prediction of Th-229 coefficients."""
    if not math.isfinite(sensitivity_hz_per_unit):
        raise ValueError("sensitivity must be finite")
    return FrequencyNoise(name,abs(sensitivity_hz_per_unit)*nonnegative("rms_field",rms_field),tau_s)


@dataclass(frozen=True)
class Idle:
    nuclear_decay_s: float=1/NUCLEAR_T1_S
    electronic_loss_s: float=Parameters().gamma_s
    pure_dephasing_s: float=0.
    intermediate_decay_s: float=Parameters().gamma_p
    intermediate_to_ground: float=Parameters().branching.to_ground
    detuning_hz: float=0.
    intermediate_detuning_hz: float=Parameters().one_photon_detuning_hz

    def __post_init__(self):
        for name in ("nuclear_decay_s","electronic_loss_s","pure_dephasing_s","intermediate_decay_s"):
            nonnegative(name,getattr(self,name))
        if not 0<=self.intermediate_to_ground<=1:
            raise ValueError("intermediate_to_ground must be in [0,1]")
        if not all(math.isfinite(x) for x in (self.detuning_hz,self.intermediate_detuning_hz)):
            raise ValueError("detunings must be finite")


def phase_variance(t,noise):
    """Variance of integrated phase, radians squared; ordinary Hz input."""
    nonnegative("time",t)
    scale=(2*math.pi*noise.sigma_hz*t)**2
    if t==0 or noise.tau_s is None:
        return scale
    x=t/noise.tau_s
    if x<1e-3:
        factor=1-x/3+x*x/12-x**3/60+x**4/360
    else:
        factor=2*(1+math.expm1(-x)/x)/x
    return scale*factor


def half_statistics(t,noise):
    """Covariance and variance-minus-covariance of two equal adjacent halves.

    Returning the difference directly avoids catastrophic cancellation
    for near-static noise. Both values are nonnegative.
    """
    nonnegative("time",t)
    h=t/2
    scale=(2*math.pi*noise.sigma_hz*h)**2
    if h==0 or noise.tau_s is None:
        return scale,0.
    x=h/noise.tau_s
    if x<1e-3:
        v_minus_c=scale*(2*x/3-x*x/2+7*x**3/30-x**4/12)
        cov=scale*(1-x/2+x*x/6-x**3/24+x**4/120)**2
    else:
        cov=scale*(-math.expm1(-x)/x)**2
        v_minus_c=max(0.,phase_variance(h,noise)-cov)
    return cov,v_minus_c


def filter_variance(t,noises=(),echo=False):
    """Ramsey: Var(phi1+phi2). Echo: Var(phi1-phi2), ideal pi pulse."""
    return sum(2*half_statistics(t,n)[1] if echo else phase_variance(t,n) for n in noises)


def envelope(t,idle=Idle(),noises=(),echo=False,conditional=False):
    """Ideal-pulse coherence magnitude relative to prepared |+>.

    Conditional here removes equal electronic loss only; no removal of
    nuclear relaxation, dephasing, or frequency noise. No measurement claim.
    """
    nonnegative("time",t)
    rate=idle.nuclear_decay_s/2+idle.pure_dephasing_s
    if not conditional:
        rate+=idle.electronic_loss_s
    return math.exp(-rate*t-filter_variance(t,noises,echo)/2)


def coherence_time(idle=Idle(),noises=(),echo=False,conditional=False,max_time_s=1e8):
    """First 1/e time of ideal-pulse envelope, None if not crossed in horizon."""
    if not math.isfinite(max_time_s) or max_time_s<=0:
        raise ValueError("max_time_s must be positive finite")
    def residual(t):
        rate=idle.nuclear_decay_s/2+idle.pure_dephasing_s
        if not conditional:
            rate+=idle.electronic_loss_s
        return rate*t+filter_variance(t,noises,echo)/2-1
    if residual(max_time_s)<0:
        return None
    # Narrow the bracket so short coherence times are accurately resolved.
    hi=min(1.,max_time_s)
    while residual(hi)<0:
        hi=min(hi*2,max_time_s)
    return float(brentq(residual,0.,hi,xtol=1e-13,rtol=1e-12))


def idle_channel(t,idle=Idle()):
    """Exact no-drive four-state channel with nuclear m->g relaxation.

    Population rates: e->g/L, g/m->L equal electronic loss,
    m->g nuclear relaxation. Independent Lindblad channels.
    Diagonal Hamiltonian in inherited rotating frame.
    """
    nonnegative("time",t)
    if t==0:
        return np.eye(N*N,dtype=complex)
    a,b,c=idle.electronic_loss_s,idle.nuclear_decay_s,idle.intermediate_decay_s
    sa,sb,sc=math.exp(-a*t),math.exp(-b*t),math.exp(-c*t)
    diff=abs(c-a)
    integ=t*sa if diff==0 else math.exp(-min(a,c)*t)*(-math.expm1(-diff*t))/diff
    pop=np.zeros((N,N),float)
    pop[G,G]=sa
    pop[G,M]=sa*(-math.expm1(-b*t))
    pop[M,M]=sa*sb
    pop[G,E]=idle.intermediate_to_ground*c*integ
    pop[E,E]=sc
    pop[LOSS,:]=1-pop.sum(axis=0)
    ch=np.zeros((N*N,N*N),complex)
    diag=[i+i*N for i in range(N)]
    ch[np.ix_(diag,diag)]=pop
    rates=[a,c,a+b,0.]
    f=[0.,-idle.intermediate_detuning_hz,-idle.detuning_hz,0.]
    z=[1.,0.,-1.,0.]
    for j in range(N):
        for i in range(N):
            if i==j: continue
            damping=math.exp(-((rates[i]+rates[j])/2+
                               idle.pure_dephasing_s*(z[i]-z[j])**2/4)*t)
            if damping:
                ch[i+j*N,i+j*N]=damping*np.exp(-2j*math.pi*(f[i]-f[j])*t)
    return ch


def ramsey_idle_channel(t,idle=Idle(),noises=()):
    variance=filter_variance(t,noises)
    return np.exp(-Q**2*variance/2)[:,None]*idle_channel(t,idle)


def echo_idle_channel(t,pi_channel,idle=Idle(),noises=()):
    """Exact average D(phi2) A X A D(phi1), for correlated Gaussian phases.

    A is deterministic half-idle channel, X arbitrary fixed pi-pulse
    channel. D commutes with A. Noise during pulses is not included.
    The noisy free-evolution intervals are treated as adjacent in the
    noise process (pulse dead time ignored).
    """
    nonnegative("time",t)
    if np.shape(pi_channel)!=(N*N,N*N):
        raise ValueError("pi_channel must have shape (16,16)")
    a=idle_channel(t/2,idle)
    stats=[half_statistics(t,n) for n in noises]
    cov=sum(s[0] for s in stats)
    diff=sum(s[1] for s in stats)
    var=cov*(Q[:,None]+Q[None,:])**2+diff*(Q[:,None]**2+Q[None,:]**2)
    return (a @ pi_channel @ a)*np.exp(-var/2)


def ideal_pi_channel():
    u=np.eye(N,dtype=complex)
    u[G,G]=u[M,M]=0
    u[G,M]=u[M,G]=-1j
    return np.kron(u.conj(),u)


def pulse_channels(p=Parameters()):
    """Fixed finite-duration control channels inherited from EXP-017."""
    return (rotation_channel(ry(math.pi/2),p),
            rotation_channel(rx(math.pi),p),
            rotation_channel(ry(-math.pi/2),p))


def fringe_point(t,idle=Idle(),noises=(),echo=False,pulses=None,analysis_phase_rad=0.):
    """Prepare g, finite pi/2, idle or echo, analyzer, inherited count POVM."""
    if pulses is None: pulses=pulse_channels()
    if not math.isfinite(analysis_phase_rad):
        raise ValueError("analysis phase must be finite")
    prep,pi,analysis=pulses
    initial=prep @ vec(projector(ket(G)))
    channel=echo_idle_channel(t,pi,idle,noises) if echo else ramsey_idle_channel(t,idle,noises)
    before=unvec(channel @ initial)
    # Phase reference adjustment before the fixed analyzer.
    adjust=np.exp(1j*Q*analysis_phase_rad)
    after=unvec(analysis @ (adjust*vec(before)))
    b=bloch_metrics(before)
    s=b["logical_survival"]
    contrast=2*abs(before[G,M])
    # Ideal |+> overlap while idling; echo uses |+> target as well.
    plus=(ket(G)+ket(M))/math.sqrt(2)
    return {"time_s":t,"echo":echo,"pre_analysis_coherence":float(contrast),
            "pre_analysis_conditional_coherence":float(contrast/s) if s>1e-12 else None,
            "pre_analysis_plus_fidelity":float(np.vdot(plus,before@plus).real),
            "pre_analysis_survival":s,"pre_analysis_full_purity":b["full_purity"],
            "pre_analysis_bloch":b["bloch_unconditional"],
            "true_ground_after_analyzer":float(after[G,G].real),
            "true_isomer_after_analyzer":float(after[M,M].real),
            "outside_after_analyzer":float(after[LOSS,LOSS].real),
            "reported_zero_after_analyzer":float(readout_probabilities(after)[0])}


def run(output_dir=Path("results/EXP-018")):
    dest=Path(output_dir); dest.mkdir(parents=True,exist_ok=True)
    magnetic=frequency_from_field("magnetic proxy",1e6,1e-6)
    laser=FrequencyNoise("laser reference OU",.6,.2)
    electric=frequency_from_field("electric proxy",.2,1.,.05)
    mixed=(magnetic,laser,electric)
    base=Idle(detuning_hz=5.)
    storage=replace(base,electronic_loss_s=0.)
    cases={
        "control_noise_free":(base,()),
        "control_static_magnetic":(base,(magnetic,)),
        "control_mixed_noise":(base,mixed),
        "control_mixed_plus_markov":(replace(base,pure_dephasing_s=.5),mixed),
        "hypothetical_storage_mixed":(storage,mixed),
        "hypothetical_nuclear_limit":(storage,()),
    }
    summary={"status":"theoretical sensitivity model; no measured environmental parameters",
             "nuclear_T1_s":NUCLEAR_T1_S,
             "assumed_field_coefficients":{"magnetic_Hz_per_T":1e6,"magnetic_rms_T":1e-6,
                                           "electric_Hz_per_V_per_m":.2,"electric_rms_V_per_m":1.},
             "coherence_time_definition":"first 1/e crossing of ideal-pulse coherence magnitude; not fitted data",
             "cases":{},"finite_pulse_cases":{}}
    print("EXP-018: Ramsey, Hahn echo and idle coherence, 229Th3+")
    print(f"Nuclear T1 reference: {NUCLEAR_T1_S:.3f} s; nuclear-only 2T1: {2*NUCLEAR_T1_S:.3f} s")
    print("Control electronic loss lifetime: 0.600 s; storage model is hypothetical.")
    print("Ideal-pulse 1/e times (s):")
    print("Case                                      Ramsey     Echo       Conditional Ramsey/Echo")
    envelope_rows=[]
    times=np.unique(np.concatenate(([0.],np.geomspace(1e-4,6000,220),np.linspace(0,1.2,121))))
    for name,(idle,noises) in cases.items():
        r=coherence_time(idle,noises)
        e=coherence_time(idle,noises,True)
        cr=coherence_time(idle,noises,conditional=True)
        ce=coherence_time(idle,noises,True,True)
        summary["cases"][name]={"idle":asdict(idle),"noises":[asdict(n) for n in noises],
            "ramsey_T2star_s":r,"echo_T2_s":e,"conditional_ramsey_1e_s":cr,"conditional_echo_1e_s":ce}
        print(f"{name:40s} {r:10.4f} {e:10.4f} {cr:12.4f} / {ce:.4f}")
        for t in times:
            envelope_rows.append([name,t,envelope(t,idle,noises),envelope(t,idle,noises,True),
                envelope(t,idle,noises,conditional=True),envelope(t,idle,noises,True,True)])
    pulses=pulse_channels()
    rows=[]
    for name in ("control_noise_free","control_static_magnetic","control_mixed_noise","control_mixed_plus_markov"):
        idle,noises=cases[name]
        points={}
        for echo in (False,True):
            label="echo" if echo else "ramsey"
            trace=[fringe_point(float(t),idle,noises,echo,pulses) for t in np.linspace(0,1.2,121)]
            points[label]={"zero_idle":trace[0],"at_0p6_s":trace[60],"at_1p2_s":trace[-1],
                           "pulse_duration_s":.008 if echo else .004}
            for item in trace:
                rows.append([name,label,item["time_s"],item["pre_analysis_coherence"],
                    item["pre_analysis_conditional_coherence"],item["pre_analysis_survival"],
                    item["pre_analysis_plus_fidelity"],item["pre_analysis_full_purity"],
                    *item["pre_analysis_bloch"],item["true_ground_after_analyzer"],
                    item["true_isomer_after_analyzer"],item["outside_after_analyzer"],
                    item["reported_zero_after_analyzer"]])
        summary["finite_pulse_cases"][name]=points
        print(f"{name}: at idle 0.6 s, Ramsey coherence={points['ramsey']['at_0p6_s']['pre_analysis_coherence']:.6f}; "
              f"echo coherence={points['echo']['at_0p6_s']['pre_analysis_coherence']:.6f}; "
              f"echo survival={points['echo']['at_0p6_s']['pre_analysis_survival']:.6f}")
    (dest/"coherence_summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False),encoding="utf-8")
    with (dest/"coherence_envelopes.csv").open("w",newline="",encoding="utf-8") as f:
        w=csv.writer(f); w.writerow(["case","idle_time_s","ramsey","echo","conditional_ramsey","conditional_echo"]); w.writerows(envelope_rows)
    with (dest/"ramsey_echo_traces.csv").open("w",newline="",encoding="utf-8") as f:
        w=csv.writer(f); w.writerow(["case","sequence","idle_time_s","coherence","conditional_coherence","survival",
          "plus_fidelity","full_purity","bloch_x","bloch_y","bloch_z","true_ground","true_isomer","outside","reported_zero"]); w.writerows(rows)
    print("Saved outputs in",dest)
    print("WARNING: echo cannot undo electronic loss, nuclear relaxation or Markov dephasing.")
    print("Noise is illustrative; no physical storage transfer or measured coherence claimed.")
    return summary


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir",type=Path,default=Path("results/EXP-018"))
    run(parser.parse_args().output_dir)
