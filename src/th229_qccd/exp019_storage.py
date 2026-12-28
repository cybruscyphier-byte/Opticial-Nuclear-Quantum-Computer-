"""EXP-019: nuclear-qubit electronic-manifold storage and retrieval.

Reduced coherent transfer model, not a spectroscopic transfer prescription.
Five states Cg,Cm,Sg,Sm,L. Candidate storage manifold: 5F5/2.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
from dataclasses import dataclass, asdict, replace
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from .exp018_coherence import FrequencyNoise, phase_variance, NUCLEAR_T1_S

CG,CM,SG,SM,LOSS=range(5)
N=5
CONTROL=(CG,CM)
STORAGE=(SG,SM)
Q=np.array([int(i in (CM,SM))-int(j in (CM,SM)) for j in range(N) for i in range(N)],float)


def nonnegative(name,x):
    if not math.isfinite(x) or x<0:
        raise ValueError(f"{name} must be finite and nonnegative")
    return x


@dataclass(frozen=True)
class Rates:
    control_loss_s: float=1/.6
    storage_loss_s: float=0.
    nuclear_decay_s: float=1/NUCLEAR_T1_S
    control_dephasing_s: float=0.
    storage_dephasing_s: float=0.

    def __post_init__(self):
        for k,v in asdict(self).items(): nonnegative(k,v)


@dataclass(frozen=True)
class Transfer:
    pi_time_s: float=.001
    g_amplitude: float=1.
    m_amplitude: float=1.
    g_detuning_hz: float=0.
    m_detuning_hz: float=0.
    m_relative_phase_rad: float=0.
    which_path_visibility: float=1.
    extra_loss_s: float=0.

    def __post_init__(self):
        if not math.isfinite(self.pi_time_s) or self.pi_time_s<=0:
            raise ValueError("pi_time_s must be positive finite")
        for k in ("g_amplitude","m_amplitude","extra_loss_s"):
            nonnegative(k,getattr(self,k))
        if not all(math.isfinite(x) for x in (self.g_detuning_hz,self.m_detuning_hz,self.m_relative_phase_rad)):
            raise ValueError("detunings and phase must be finite")
        if not 0<=self.which_path_visibility<=1:
            raise ValueError("visibility must be in [0,1]")


@dataclass(frozen=True)
class Storage:
    control_detuning_hz: float=0.
    storage_detuning_hz: float=0.
    noises: tuple[FrequencyNoise,...]=()

    def __post_init__(self):
        if not all(math.isfinite(x) for x in (self.control_detuning_hz,self.storage_detuning_hz)):
            raise ValueError("detunings must be finite")
        if not isinstance(self.noises,tuple) or not all(isinstance(x,FrequencyNoise) for x in self.noises):
            raise ValueError("noises must be a tuple of FrequencyNoise objects")


def ket(i):
    return np.eye(N,dtype=complex)[:,i]


def transition(to,source):
    return np.outer(ket(to),ket(source).conj())


def projector(psi):
    return np.outer(psi,psi.conj())


def vec(a):
    return np.asarray(a).reshape(-1,order="F")


def unvec(v):
    return np.asarray(v).reshape((N,N),order="F")


def liouvillian(h,jumps):
    ident=np.eye(N)
    l=-1j*(np.kron(ident,h)-np.kron(h.T,ident))
    for c in jumps:
        d=c.conj().T@c
        l+=np.kron(c.conj(),c)-.5*(np.kron(ident,d)+np.kron(d.T,ident))
    return l


def collapse_operators(rates=Rates(),extra_loss_s=0.):
    nonnegative("extra_loss_s",extra_loss_s)
    # Independent, fully unresolved loss reservoir; no recovery assumed.
    ops=[math.sqrt(rate+extra_loss_s)*transition(LOSS,i)
         for i,rate in ((CG,rates.control_loss_s),(CM,rates.control_loss_s),
                        (SG,rates.storage_loss_s),(SM,rates.storage_loss_s))]
    ops.extend([math.sqrt(rates.nuclear_decay_s)*transition(CG,CM),
                math.sqrt(rates.nuclear_decay_s)*transition(SG,SM)])
    ops.extend([math.sqrt(rate/2)*(transition(g,g)-transition(m,m))
                for g,m,rate in ((CG,CM,rates.control_dephasing_s),
                                 (SG,SM,rates.storage_dephasing_s))])
    return ops


def transfer_hamiltonian(p=Transfer(),reverse=False):
    """H/hbar. Reverse changes drive sign, not residual detunings."""
    h=np.zeros((N,N),complex)
    sign=-1 if reverse else 1
    omega=math.pi/p.pi_time_s
    for c,s,amp,d,phase in ((CG,SG,p.g_amplitude,p.g_detuning_hz,0.),
                            (CM,SM,p.m_amplitude,p.m_detuning_hz,p.m_relative_phase_rad)):
        h[s,c]=sign*omega*amp*np.exp(1j*phase)/2
        h[c,s]=h[s,c].conjugate()
        h[s,s]=-2*math.pi*d
    return h


def visibility_channel(v):
    """Overlap proxy for unobserved nuclear-state distinguishability.

    Real visibility v: random common nuclear Z with probability (1-v)/2.
    Applies to both electronic manifolds; no measurement heralding.
    """
    if not 0<=v<=1: raise ValueError("visibility must be in [0,1]")
    z=np.diag([1.,-1.,1.,-1.,1.])
    return (1+v)/2*np.eye(N*N)+(1-v)/2*np.kron(z,z)


def transfer_channel(p=Transfer(),rates=Rates(),reverse=False):
    l=liouvillian(transfer_hamiltonian(p,reverse),collapse_operators(rates,p.extra_loss_s))
    return visibility_channel(p.which_path_visibility) @ expm(l*p.pi_time_s)


def idle_channel(t,storage=Storage(),rates=Rates()):
    """Un driven storage/idle map; common nuclear frequency-noise reference.

    Gaussian noise is averaged over the entire idle interval, assuming
    independent noise components. Same differential phase acts in both
    electronic manifolds. No noise during transfer pulses is sampled.
    """
    nonnegative("time",t)
    if t==0: return np.eye(N*N,dtype=complex)
    h=np.diag([0.,-2*math.pi*storage.control_detuning_hz,
               0.,-2*math.pi*storage.storage_detuning_hz,0.]).astype(complex)
    channel=expm(liouvillian(h,collapse_operators(rates))*t)
    variance=sum(phase_variance(t,n) for n in storage.noises)
    return np.exp(-Q**2*variance/2)[:,None]*channel


def phase_correction(angle_rad):
    """Hypothetical calibrated common nuclear frame correction."""
    if not math.isfinite(angle_rad): raise ValueError("correction must be finite")
    return np.diag(np.exp(1j*Q*angle_rad))


def roundtrip_channel(t,forward=Transfer(),backward=None,storage=Storage(),rates=Rates(),
                      correction_rad=0.):
    if backward is None: backward=forward
    return (phase_correction(correction_rad) @ transfer_channel(backward,rates,True)
            @ idle_channel(t,storage,rates) @ transfer_channel(forward,rates))


def logical_channel_metrics(channel,source=CONTROL,target=CONTROL):
    """Six-state leakage-inclusive fidelity for identity between logical bases.

    Entanglement fidelity is overlap with a maximally entangled reference,
    with output outside target code counted as failure.
    """
    states=[(1.,0.),(0.,1.)]+[(1/math.sqrt(2),p/math.sqrt(2)) for p in (1,-1,1j,-1j)]
    fidelities=[]; survival=[]; lost=[]; wrong=[]; coherences=[]
    other=STORAGE if target==CONTROL else CONTROL
    for coeff in states:
        psi=np.zeros(N,complex); psi[list(source)]=coeff
        goal=np.zeros(N,complex); goal[list(target)]=coeff
        out=unvec(channel @ vec(projector(psi)))
        fidelities.append(float(np.vdot(goal,out@goal).real))
        survival.append(float(sum(out[i,i].real for i in target)))
        wrong.append(float(sum(out[i,i].real for i in other)))
        lost.append(float(out[LOSS,LOSS].real))
        coherences.append(float(2*abs(out[target[0],target[1]])))
    fe=0j
    for i in range(2):
        for j in range(2):
            out=unvec(channel@vec(transition(source[i],source[j])))
            fe+=out[target[i],target[j]]/4
    f=float(np.mean(fidelities)); s=float(np.mean(survival))
    return {"average_fidelity":f,"entanglement_fidelity":float(fe.real),
            "target_manifold_survival":s,"wrong_manifold_population":float(np.mean(wrong)),
            "outside_population":float(np.mean(lost)),
            "survival_weighted_conditional_fidelity":f/s if s>1e-12 else None,
            "logical_zero_transfer":fidelities[0],"logical_one_transfer":fidelities[1],
            "plus_state_coherence":coherences[2],"six_input_fidelities":fidelities}


def repeated_cycles(channel,count):
    """Repeat full map with no reset. Random averaged noise independent per cycle."""
    if isinstance(count,bool) or not isinstance(count,(int,np.integer)) or count<0:
        raise ValueError("count must be a nonnegative integer")
    return logical_channel_metrics(np.linalg.matrix_power(channel,count))


def run(output_dir=Path("results/EXP-019")):
    dest=Path(output_dir); dest.mkdir(parents=True,exist_ok=True)
    rates=Rates()
    ideal_rates=Rates(control_loss_s=0.,nuclear_decay_s=0.)
    base=Transfer()
    ideal=Storage()
    cases={
        "ideal_coherent":(base,base,ideal,ideal_rates,0.),
        "nominal_no_noise":(base,base,ideal,rates,0.),
        "five_pct_m_amplitude":(replace(base,m_amplitude=.95),replace(base,m_amplitude=.95),ideal,rates,0.),
        "m_detuning_100hz":(replace(base,m_detuning_hz=100.),replace(base,m_detuning_hz=100.),ideal,rates,0.),
        "phase_matched_0p3rad":(replace(base,m_relative_phase_rad=.3),replace(base,m_relative_phase_rad=.3),ideal,rates,0.),
        "phase_mismatch_0p3rad":(replace(base,m_relative_phase_rad=.3),base,ideal,rates,0.),
        "phase_mismatch_corrected":(replace(base,m_relative_phase_rad=.3),base,ideal,rates,-.3),
        "visibility_0p99_each":(replace(base,which_path_visibility=.99),replace(base,which_path_visibility=.99),ideal,rates,0.),
        "fully_distinguishable":(replace(base,which_path_visibility=0.),replace(base,which_path_visibility=0.),ideal,rates,0.),
        "extra_transfer_loss_10_per_s":(replace(base,extra_loss_s=10.),replace(base,extra_loss_s=10.),ideal,rates,0.),
        "storage_noise_0p01hz_ou":(base,base,Storage(noises=(FrequencyNoise("common nuclear phase",.01,1.),)),rates,0.),
        "storage_noise_0p1hz_static":(base,base,Storage(noises=(FrequencyNoise("common nuclear phase",.1),)),rates,0.),
        "storage_dephasing_0p01_per_s":(base,base,ideal,replace(rates,storage_dephasing_s=.01),0.),
        "storage_loss_0p01_per_s":(base,base,ideal,replace(rates,storage_loss_s=.01),0.),
        "storage_detuning_0p01hz":(base,base,Storage(storage_detuning_hz=.01),rates,0.),
    }
    summary={"status":"hypothetical effective transfer and storage model, not experimental calibration",
             "candidate_storage":"5F5/2; specific hyperfine path and coherent implementation unverified",
             "basis":["control_g","control_m","storage_g","storage_m","outside"],
             "cases":{},"repeated_cycles":[]}
    print("EXP-019: Nuclear-qubit storage and coherent retrieval, 229Th3+")
    print("7S control -> candidate 5F storage -> 7S control. Assumed effective pi time: 1 ms.")
    print("Control lifetime assumption 0.6 s; storage loss and noise are sensitivity inputs.")
    print("Scenario                               Write F      Roundtrip F (1s)    Target survival")
    rows=[]
    times=(0.,.01,.1,.6,1.,5.,10.,30.,60.,100.,300.,1000.)
    for name,(f,b,s,r,correction) in cases.items():
        write=logical_channel_metrics(transfer_channel(f,r),CONTROL,STORAGE)
        end=logical_channel_metrics(roundtrip_channel(1.,f,b,s,r,correction))
        summary["cases"][name]={"forward":asdict(f),"backward":asdict(b),"storage":asdict(s),"rates":asdict(r),
             "correction_rad":correction,"write_metrics":write,"roundtrip_1s":end}
        print(f"{name:37s} {write['average_fidelity']:10.6f} {end['average_fidelity']:19.6f} {end['target_manifold_survival']:18.6f}")
        for t in times:
            m=logical_channel_metrics(roundtrip_channel(t,f,b,s,r,correction))
            direct=logical_channel_metrics(idle_channel(t+f.pi_time_s+b.pi_time_s,s,r))
            rows.append([name,t,m["average_fidelity"],m["entanglement_fidelity"],
                         m["target_manifold_survival"],m["wrong_manifold_population"],m["outside_population"],
                         m["plus_state_coherence"],m["survival_weighted_conditional_fidelity"],direct["average_fidelity"]])
    print("Nominal storage versus remaining in control, equal total elapsed time:")
    for t in (.6,10.,60.,1000.):
        st=logical_channel_metrics(roundtrip_channel(t))["average_fidelity"]
        direct=logical_channel_metrics(idle_channel(t+2*base.pi_time_s))["average_fidelity"]
        print(f"  idle {t:7.1f} s: storage F={st:.6f}; control F={direct:.6g}")
    print("Repeated cycles with 10 ms storage each (no reset):")
    for label,f,b in (("nominal",base,base),("visibility_0p99",replace(base,which_path_visibility=.99),replace(base,which_path_visibility=.99)),
                      ("phase_mismatch",replace(base,m_relative_phase_rad=.03),base)):
        ch=roundtrip_channel(.01,f,b)
        for count in (1,2,4,8,16,32,100):
            m=repeated_cycles(ch,count)
            summary["repeated_cycles"].append({"case":label,"count":count,**m})
            if count in (1,32,100):
                print(f"  {label:20s} {count:3d}: F={m['average_fidelity']:.6f} survival={m['target_manifold_survival']:.6f}")
    (dest/"storage_summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False),encoding="utf-8")
    with (dest/"storage_sweep.csv").open("w",newline="",encoding="utf-8") as f:
        w=csv.writer(f); w.writerow(["case","storage_s","average_fidelity","entanglement_fidelity","target_survival",
         "wrong_manifold","outside","plus_coherence","conditional_fidelity","direct_idle_equal_elapsed_fidelity"]); w.writerows(rows)
    with (dest/"repeated_storage.csv").open("w",newline="",encoding="utf-8") as f:
        w=csv.writer(f); w.writerow(["case","count","average_fidelity","target_survival","outside","plus_coherence"])
        for e in summary["repeated_cycles"]:
            w.writerow([e[k] for k in ("case","count","average_fidelity","target_manifold_survival","outside_population","plus_state_coherence")])
    print("Saved outputs in",dest)
    print("WARNING: effective transfer rates, visibility and long-lived storage assumptions are unverified.")
    return summary


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir",type=Path,default=Path("results/EXP-019"))
    run(parser.parse_args().output_dir)
