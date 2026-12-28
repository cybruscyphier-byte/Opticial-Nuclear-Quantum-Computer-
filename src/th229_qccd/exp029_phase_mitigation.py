"""EXP-029: correlated Gaussian phase noise, echo and causal phase tracking.

Uses EXP-018 frequency-noise integrals and EXP-027/028 register channels.
Finite pulse windows have zero longitudinal sensitivity as an approximation;
pulse errors are effective independent depolarization, not physical gate fits.
"""
from __future__ import annotations
import argparse
import csv
import json
import math
from dataclasses import asdict, dataclass, replace
from pathlib import Path

import numpy as np

from .exp021_sidebands import integer, nonnegative, positive
from .exp018_coherence import FrequencyNoise, phase_variance
from .exp024_receiver import probability
from .exp025_teleportation import Memory, memory_factors
from .exp027_register_handoff import Register, local_coefficients, ghz_metrics, register_process_fidelity
from .exp028_adaptive_handoff import Schedule, SchedulerModel


def pulse_centers(family,pulses):
    if family=="ramsey":return np.array([],float)
    j=np.arange(1,pulses+1,dtype=float)
    if family=="cpmg":return (j-.5)/pulses
    if family=="udd":return np.sin(np.pi*j/(2*pulses+2))**2
    raise ValueError("invalid family")


@dataclass(frozen=True)
class Sequence:
    family: str="ramsey"
    pulses: int=0
    pulse_s: float=.004
    depolarize_per_pulse: float=.001
    shift_fraction: float=0.
    def __post_init__(self):
        if self.family not in ("ramsey","cpmg","udd"):raise ValueError("invalid family")
        integer("pulses",self.pulses,0)
        if self.pulses>32 or (self.family=="ramsey" and self.pulses!=0) or (self.family!="ramsey" and self.pulses==0):
            raise ValueError("invalid pulse count")
        nonnegative("pulse duration",self.pulse_s)
        probability("pulse depolarization",self.depolarize_per_pulse)
        if not math.isfinite(self.shift_fraction):raise ValueError("invalid shift")
        centers=pulse_centers(self.family,self.pulses)
        if len(centers) and (centers[0]+self.shift_fraction<=0 or centers[-1]+self.shift_fraction>=1):
            raise ValueError("shift puts pulse outside free evolution")


@dataclass(frozen=True)
class Pilot:
    mode: str="off"
    latency_s: float=.005
    readout_sigma_rad: float=.025
    optical_correlation: float=.995
    def __post_init__(self):
        if self.mode not in ("off","optimal","unity"):raise ValueError("invalid pilot mode")
        nonnegative("pilot latency",self.latency_s)
        nonnegative("pilot readout noise",self.readout_sigma_rad)
        if not -1<=self.optical_correlation<=1:raise ValueError("invalid optical correlation")


@dataclass(frozen=True)
class Noise:
    common: FrequencyNoise=FrequencyNoise("common",.5,.5)
    independent: FrequencyNoise=FrequencyNoise("independent",.2,.1)
    optical_sigma_rad: float=.12
    background: Memory=Memory()
    def __post_init__(self):
        if not isinstance(self.common,FrequencyNoise) or not isinstance(self.independent,FrequencyNoise):
            raise ValueError("frequency noise required")
        if not isinstance(self.background,Memory):raise ValueError("background must be Memory")
        nonnegative("optical phase sigma",self.optical_sigma_rad)


@dataclass(frozen=True)
class Experiment:
    qubits: int=4
    free_s: float=.1
    sequence: Sequence=Sequence()
    pilot: Pilot=Pilot()
    noise: Noise=Noise()
    resource_age_slots: int=1
    handoff_wait_slots: int=1
    def __post_init__(self):
        integer("qubits",self.qubits,2)
        if self.qubits>32:raise ValueError("maximum 32 qubits")
        positive("free time",self.free_s)
        if not isinstance(self.sequence,Sequence) or not isinstance(self.pilot,Pilot) or not isinstance(self.noise,Noise):
            raise ValueError("invalid model configuration")
        integer("resource age",self.resource_age_slots,0)
        integer("handoff wait",self.handoff_wait_slots,0)


def intervals(sequence,free_s,nominal=False,offset_s=0.):
    """Signed sensitive intervals on physical clock, gaps for pulse windows."""
    positive("free time",free_s)
    if not math.isfinite(offset_s):raise ValueError("invalid offset")
    centers=pulse_centers(sequence.family,sequence.pulses)
    if not nominal:centers=centers+sequence.shift_fraction
    edges=np.r_[0.,centers,1.]*free_s
    return [(float(edges[i]+i*sequence.pulse_s+offset_s),
             float(edges[i+1]+i*sequence.pulse_s+offset_s),(-1.)**i)
            for i in range(len(edges)-1)]


def signed_area(segments):
    return math.fsum((b-a)*y for a,b,y in segments)


def covariance_matrix(edges,noise):
    """Covariance of integrated angular frequency on disjoint adjacent cells."""
    edges=np.asarray(edges,float)
    widths=np.diff(edges)
    if len(edges)<2 or not np.all(np.isfinite(edges)) or np.any(widths<=0):raise ValueError("invalid edges")
    n=len(widths);out=np.zeros((n,n),float)
    sigma=2*math.pi*noise.sigma_hz
    if noise.tau_s is None:return sigma*sigma*np.outer(widths,widths)
    tau=noise.tau_s
    for i,dt in enumerate(widths):
        out[i,i]=phase_variance(float(dt),noise)
        for j in range(i+1,n):
            gap=max(0.,edges[j]-edges[i+1])
            # dt * [(1-exp(-x))/x] avoids tau^2 overflow in near-static limit.
            x=dt/tau;y=widths[j]/tau
            a=dt*(-math.expm1(-x)/x) if x else dt
            b=widths[j]*(-math.expm1(-y)/y) if y else widths[j]
            out[i,j]=out[j,i]=sigma*sigma*a*b*math.exp(-gap/tau)
    return out


def weighted_covariance(a,b,noise):
    """Covariance of two piecewise constant filtered phases, including overlaps."""
    if noise.tau_s is None:
        return (2*math.pi*noise.sigma_hz)**2*signed_area(a)*signed_area(b)
    edges=sorted(set(x for seg in list(a)+list(b) for x in seg[:2]))
    if len(edges)<2:return 0.
    mids=[(l+r)/2 for l,r in zip(edges,edges[1:])]
    wa=np.array([sum(s for lo,hi,s in a if lo<=t<hi) for t in mids])
    wb=np.array([sum(s for lo,hi,s in b if lo<=t<hi) for t in mids])
    mat=covariance_matrix(edges,noise)
    return math.fsum((wa[:,None]*mat*wb[None,:]).ravel())


def phase_statistics(config=Experiment()):
    """Joint Gaussian phase of data and delayed classical reference pilot."""
    s=config.sequence;p=config.pilot;n=config.noise;t=config.free_s
    data=intervals(s,t)
    ref=intervals(s,t,nominal=True,offset_s=-p.latency_s)
    v_common=max(0.,weighted_covariance(data,data,n.common))
    v_ind=max(0.,weighted_covariance(data,data,n.independent))
    v_opt=n.optical_sigma_rad**2
    v_signal=v_common+v_opt
    # Pilot is a classical reference, not a measurement of the unknown data.
    v_pilot=max(0.,weighted_covariance(ref,ref,n.common))+v_opt+p.readout_sigma_rad**2
    cross=weighted_covariance(data,ref,n.common)+p.optical_correlation*v_opt
    # Clamp only roundoff from positive semidefinite covariance calculations.
    bound=math.sqrt(v_signal*v_pilot)
    if abs(cross)>bound+1e-9*max(1.,bound):raise RuntimeError("nonphysical pilot covariance")
    cross=min(bound,max(-bound,cross))
    gain=0. if p.mode=="off" else (1. if p.mode=="unity" else cross/v_pilot if v_pilot else 0.)
    residual=max(0.,v_signal+gain*gain*v_pilot-2*gain*cross)
    wall=t+s.pulses*s.pulse_s
    dep=1-(1-s.depolarize_per_pulse)**s.pulses
    return {"common_frequency_variance_rad2":v_common,"independent_frequency_variance_rad2":v_ind,
            "optical_variance_rad2":v_opt,"signal_variance_rad2":v_signal,"pilot_variance_rad2":v_pilot,
            "signal_pilot_covariance_rad2":cross,"tracking_gain":gain,"residual_common_variance_rad2":residual,
            "residual_common_sigma_rad":math.sqrt(residual),"pulse_depolarization":dep,
            "free_s":t,"wall_s":wall,"pulse_overhead_s":wall-t,"signed_area_s":signed_area(data)}


def protective_coefficients(coeff,stats,background):
    """Additional idle/dephasing then pulse-error depolarization."""
    p00,p01,p10,p11,u,v=coeff
    b,c=memory_factors(background,stats["wall_s"])
    c*=math.exp(-stats["independent_frequency_variance_rad2"]/2)
    d=stats["pulse_depolarization"];keep=1-d
    return (keep*(p00+(1-b)*p10)+d/2,keep*(p01+(1-b)*p11)+d/2,
            keep*b*p10+d/2,keep*b*p11+d/2,keep*c*u,keep*c*v)


def handoff_reference(qubits,age=1,wait=1,model=None):
    """Representative EXP-028 prior-conditioned full-delivery channel.

    Fixed resource age and input wait, not a new Monte Carlo scheduler run.
    No preexisting shared phase; the added block supplies that noise.
    """
    if model is None:
        reg=Register(qubits=qubits,bank=replace(Register().bank,capacity=2*qubits,workers=qubits,commit_workers=qubits))
        model=SchedulerModel(Schedule(register=reg))
    if model.reg.qubits!=qubits:raise ValueError("handoff model size mismatch")
    p=model.prior.config.protocol
    pre=memory_factors(p.data_memory,wait*model.slot_s+p.commit_s)
    w=model.estimated_weights(age)
    return local_coefficients(w,pre),model.valid_prob**qubits


def evaluate(config=Experiment(),reference=None,monte_carlo=0,seed=2901):
    integer("monte_carlo",monte_carlo,0);integer("seed",seed,0)
    st=phase_statistics(config);n=config.qubits
    sig=st["residual_common_sigma_rad"]
    identity=local_coefficients([1,0,0,0])
    protected=protective_coefficients(identity,st,config.noise.background)
    ideal=ghz_metrics([protected]*n,sig)
    proc=register_process_fidelity([protected]*n,sig)
    if reference is None:reference=handoff_reference(n,config.resource_age_slots,config.handoff_wait_slots)
    base,p=reference
    combined=protective_coefficients(base,st,config.noise.background)
    handoff=ghz_metrics([combined]*n,sig)
    hp=register_process_fidelity([combined]*n,sig)
    bare=ghz_metrics([base]*n)
    pure_phase=math.exp(-.5*(n*n*st["residual_common_variance_rad2"]+n*st["independent_frequency_variance_rad2"]))
    result={**st,"qubits":n,"pure_phase_coherence":pure_phase,"ideal_input_ghz_fidelity":ideal["ghz_fidelity"],
            "ideal_input_normalized_coherence":ideal["normalized_ghz_coherence"],
            "ideal_input_reference_entanglement_fidelity":proc["entanglement_fidelity"],
            "handoff_base_ghz_fidelity":bare["ghz_fidelity"],"handoff_full_delivery_probability":p,
            "handoff_ghz_fidelity":handoff["ghz_fidelity"],"handoff_normalized_coherence":handoff["normalized_ghz_coherence"],
            "handoff_reference_entanglement_fidelity":hp["entanglement_fidelity"],
            "handoff_average_register_fidelity":hp["average_register_fidelity"],
            "handoff_unconditional_ghz_fidelity":p*handoff["ghz_fidelity"]}
    if monte_carlo:
        # Direct sampling of joint integrated phases, not time-domain noise solver.
        rng=np.random.default_rng(seed)
        cov=np.array([[st["signal_variance_rad2"],st["signal_pilot_covariance_rad2"]],
                      [st["signal_pilot_covariance_rad2"],st["pilot_variance_rad2"]]])
        vals,vecs=np.linalg.eigh(cov)
        pair=rng.normal(size=(monte_carlo,2))@(vecs@np.diag(np.sqrt(np.maximum(vals,0)))).T
        residual=pair[:,0]-st["tracking_gain"]*pair[:,1]
        independent=rng.normal(0,math.sqrt(n*st["independent_frequency_variance_rad2"]),monte_carlo)
        samples=np.cos(n*residual+independent)
        result.update({"mc_samples":monte_carlo,"mc_pure_phase_coherence":float(np.mean(samples)),
                       "mc_standard_error":float(np.std(samples,ddof=1)/math.sqrt(monte_carlo)) if monte_carlo>1 else None})
    return result


def write_csv(path,rows):
    with path.open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)


def run(output_dir=Path("results/EXP-029"),samples=20000,seed=2901):
    integer("samples",samples,1);integer("seed",seed,0)
    dest=Path(output_dir);dest.mkdir(parents=True,exist_ok=True)
    base=Experiment()
    echo=Sequence("cpmg",1);cpmg4=Sequence("cpmg",4);cpmg8=Sequence("cpmg",8);udd4=Sequence("udd",4)
    tracking=Pilot("optimal")
    cases={"ramsey":base,"hahn_echo":replace(base,sequence=echo),
           "cpmg4":replace(base,sequence=cpmg4),"cpmg8":replace(base,sequence=cpmg8),
           "udd4":replace(base,sequence=udd4),"tracking_only":replace(base,pilot=tracking),
           "echo_tracking":replace(base,sequence=echo,pilot=tracking),
           "cpmg4_tracking":replace(base,sequence=cpmg4,pilot=tracking),
           "cpmg8_tracking":replace(base,sequence=cpmg8,pilot=tracking),
           "udd4_tracking":replace(base,sequence=udd4,pilot=tracking),
           "unity_gain_tracking":replace(base,pilot=replace(tracking,mode="unity")),
           "delayed_tracking":replace(base,sequence=echo,pilot=replace(tracking,latency_s=.1)),
           "noisy_pilot":replace(base,sequence=echo,pilot=replace(tracking,readout_sigma_rad=.2)),
           "timing_error":replace(base,sequence=replace(echo,shift_fraction=.05),pilot=tracking),
           "pulse_error_2pct":replace(base,sequence=replace(cpmg4,depolarize_per_pulse=.02),pilot=tracking),
           "fast_common_noise":replace(base,sequence=echo,pilot=tracking,noise=replace(base.noise,common=FrequencyNoise("fast",.5,.005))),
           "uncorrelated_optical_pilot":replace(base,sequence=echo,pilot=replace(tracking,optical_correlation=0.))}
    summary={"status":"theoretical Gaussian phase mitigation; no physical pilot or pulse fidelity calibration",
             "cases":{},"size_sweep":[],"pulse_sweep":[],"latency_sweep":[]}
    rows=[];ref=handoff_reference(4)
    print("EXP-029: Correlated phase-noise mitigation, 229Th3+ nuclear registers")
    for label,cfg in cases.items():
        r=evaluate(cfg,ref,samples,seed)
        summary["cases"][label]={"config":asdict(cfg),**r}
        rows.append({"case":label,**r})
        print(f"{label:30s} residual_sigma={r['residual_common_sigma_rad']:.6f} rad ideal_GHZ={r['ideal_input_ghz_fidelity']:.6f} handoff_GHZ={r['handoff_ghz_fidelity']:.6f}")
    policy=("ramsey","hahn_echo","tracking_only","echo_tracking","cpmg4_tracking","cpmg8_tracking","udd4_tracking")
    for n in (2,4,8,16,32):
        ref=handoff_reference(n)
        for name in policy:
            cfg=replace(cases[name],qubits=n)
            summary["size_sweep"].append({"policy":name,**evaluate(cfg,ref)})
    ref=handoff_reference(4)
    for count in (1,2,4,8,16):
        for family in ("cpmg","udd"):
            cfg=replace(base,sequence=Sequence(family,count),pilot=tracking)
            # Compare a common fixed wall budget by reducing the free window.
            wall=.132
            free=wall-count*cfg.sequence.pulse_s
            if free<=0:continue
            r=evaluate(replace(cfg,free_s=free),ref)
            summary["pulse_sweep"].append({"family":family,"pulses":count,**r})
    for latency in (0.,.001,.005,.01,.02,.05,.1,.2):
        cfg=replace(base,sequence=echo,pilot=replace(tracking,latency_s=latency))
        summary["latency_sweep"].append({"latency_s":latency,**evaluate(cfg,ref)})
    write_csv(dest/"phase_cases.csv",rows)
    write_csv(dest/"phase_size_sweep.csv",summary["size_sweep"])
    write_csv(dest/"pulse_budget_sweep.csv",summary["pulse_sweep"])
    write_csv(dest/"pilot_latency_sweep.csv",summary["latency_sweep"])
    (dest/"phase_summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False),encoding="utf-8")
    print("Saved results in",dest)
    print("WARNING: pulse windows, pilot coupling, noise strengths and errors are sensitivity assumptions.")
    return summary


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir",type=Path,default=Path("results/EXP-029"))
    parser.add_argument("--samples",type=int,default=20000)
    parser.add_argument("--seed",type=int,default=2901)
    a=parser.parse_args();run(a.output_dir,a.samples,a.seed)
