"""EXP-021: coherent quantized motion and sidebands of a 229Th3+ nuclear qubit.

Single-mode effective electron-bridge drive. All trap, noise and
scattering values are sensitivity assumptions, not measured hardware.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
from dataclasses import dataclass, asdict
from pathlib import Path

import numpy as np
from scipy.constants import hbar
from scipy.special import eval_genlaguerre, gammaln
from scipy.linalg import eigh
from scipy.sparse import csr_matrix, eye, kron, diags
from scipy.sparse.linalg import expm_multiply

from .exp014_branching import Parameters
from .exp018_coherence import NUCLEAR_T1_S

MASS_KG=3.803135075e-25
WAVELENGTHS_NM=(269.660,329.910)  # EXP-008 nominal geometry, not setpoints
G,M,LOSS=range(3)
NOMINAL_PI_S=Parameters().pulse_s


def nonnegative(name,value):
    if not math.isfinite(value) or value<0:
        raise ValueError(f"{name} must be finite and nonnegative")
    return value


def positive(name,value):
    if not math.isfinite(value) or value<=0:
        raise ValueError(f"{name} must be positive finite")
    return value


def integer(name,x,minimum=0):
    if isinstance(x,bool) or not isinstance(x,(int,np.integer)) or x<minimum:
        raise ValueError(f"{name} must be an integer >= {minimum}")
    return int(x)


def sideband_order(s):
    if isinstance(s,bool) or not isinstance(s,(int,np.integer)) or s not in (-1,0,1):
        raise ValueError("sideband must be -1, 0 or +1")
    return int(s)


@dataclass(frozen=True)
class Mode:
    frequency_hz: float=1e6
    beam_angle_deg: float=0.
    mode_angle_deg: float=0.
    mass_kg: float=MASS_KG
    wavelength1_nm: float=WAVELENGTHS_NM[0]
    wavelength2_nm: float=WAVELENGTHS_NM[1]

    def __post_init__(self):
        for k in ("frequency_hz","mass_kg","wavelength1_nm","wavelength2_nm"):
            positive(k,getattr(self,k))
        for angle in (self.beam_angle_deg,self.mode_angle_deg):
            if not math.isfinite(angle) or not 0<=angle<=180:
                raise ValueError("angles must be in [0,180]")


@dataclass(frozen=True)
class Noise:
    heating_quanta_s: float=0.
    electronic_loss_s: float=Parameters().gamma_s
    scattering_loss_s: float=5.05
    nuclear_decay_s: float=1/NUCLEAR_T1_S
    pure_dephasing_s: float=0.

    def __post_init__(self):
        for k,v in asdict(self).items(): nonnegative(k,v)


def zero_point_length(mode=Mode()):
    return math.sqrt(hbar/(2*mode.mass_kg*2*math.pi*mode.frequency_hz))


def effective_k(mode=Mode()):
    """Magnitude of two absorbed wavevectors, stable near opposite beams."""
    k1=2*math.pi/(mode.wavelength1_nm*1e-9)
    k2=2*math.pi/(mode.wavelength2_nm*1e-9)
    return math.hypot(k1-k2,2*math.sqrt(k1*k2)*math.cos(math.radians(mode.beam_angle_deg)/2))


def eta(mode=Mode()):
    return effective_k(mode)*math.cos(math.radians(mode.mode_angle_deg))*zero_point_length(mode)


def thermal_weights(nbar,cutoff):
    """Normalized truncated geometric distribution and omitted tail."""
    nonnegative("nbar",nbar); integer("cutoff",cutoff,2)
    q=nbar/(1+nbar)
    w=(1-q)*q**np.arange(cutoff)
    tail=q**cutoff
    return w/w.sum(),float(tail)


def displacement_element(m,n,ld):
    """Exact oscillator matrix element <m|exp(i eta(a+a†))|n>."""
    integer("m",m);integer("n",n)
    if not math.isfinite(ld):raise ValueError("eta must be finite")
    k=min(m,n); d=abs(m-n)
    return (math.exp(-ld*ld/2+(gammaln(k+1)-gammaln(k+d+1))/2)*
            (1j*ld)**d*eval_genlaguerre(k,d,ld*ld))


def sideband_element(n,s,ld):
    integer("n",n);s=sideband_order(s)
    return 0j if n+s<0 else displacement_element(n+s,n,ld)


def rabi_hz(n,s,ld,pi_s=NOMINAL_PI_S):
    positive("pi_s",pi_s)
    return abs(sideband_element(n,s,ld))/(2*pi_s)


def calibrated_pi_s(n,s,ld,pi_s=NOMINAL_PI_S):
    f=rabi_hz(n,s,ld,pi_s)
    return None if f<1e-14 else .5/f


def two_level_probability(t,f_hz,detuning_hz=0.):
    nonnegative("time",t);nonnegative("f_hz",f_hz)
    if not math.isfinite(detuning_hz): raise ValueError("detuning must be finite")
    total=math.hypot(f_hz,detuning_hz)
    return 0. if total==0 else (f_hz/total)**2*math.sin(math.pi*total*t)**2


def thermal_excitation(t,s,ld,nbar,cutoff=40,detuning_hz=0.,pi_s=NOMINAL_PI_S):
    w,tail=thermal_weights(nbar,cutoff)
    # Blue transition from the last represented initial n is analytic,
    # not artificially removed at the computational boundary.
    p=sum(w[n]*two_level_probability(t,rabi_hz(n,s,ld,pi_s),detuning_hz) for n in range(cutoff))
    return float(p),tail


def exact_coherent_excitation(t,detuning_hz,mode=Mode(),nbar=0.,cutoff=16,pi_s=NOMINAL_PI_S):
    """Full finite oscillator Hamiltonian; no resolved-sideband approximation.

    H/hbar=omega*a†a - 2pi*delta |m><m| + (Omega/2 D + h.c.).
    No dissipation. Delta is absolute offset from carrier in ordinary Hz.
    """
    nonnegative("time",t);positive("pi_s",pi_s)
    if not math.isfinite(detuning_hz):raise ValueError("detuning must be finite")
    w,tail=thermal_weights(nbar,cutoff)
    d=np.array([[displacement_element(i,j,eta(mode)) for j in range(cutoff)] for i in range(cutoff)])
    h=np.zeros((2*cutoff,2*cutoff),complex)
    h[:cutoff,:cutoff]=np.diag(2*math.pi*mode.frequency_hz*np.arange(cutoff))
    h[cutoff:,cutoff:]=np.diag(2*math.pi*(mode.frequency_hz*np.arange(cutoff)-detuning_hz))
    h[cutoff:,:cutoff]=math.pi/(2*pi_s)*d
    h[:cutoff,cutoff:]=h[cutoff:,:cutoff].conj().T
    vals,u=eigh(h)
    propagator=(u*np.exp(-1j*vals*t))@u.conj().T
    probs=np.abs(propagator[cutoff:,:cutoff])**2
    return float(np.sum(probs*w[None,:])),tail


def trans(to,source):
    a=np.zeros((3,3),complex);a[to,source]=1
    return csr_matrix(a)


def resolved_hamiltonian(s,ld,cutoff,detuning_hz=0.,pi_s=NOMINAL_PI_S):
    """Resolved-sideband rotating frame, cyclic detuning relative to its line."""
    s=sideband_order(s);integer("cutoff",cutoff,2);positive("pi_s",pi_s)
    if not math.isfinite(detuning_hz):raise ValueError("detuning must be finite")
    d=np.zeros((cutoff,cutoff),complex)
    for n in range(cutoff):
        if 0<=n+s<cutoff:d[n+s,n]=sideband_element(n,s,ld)
    h=kron(trans(M,G),csr_matrix(d)*math.pi/(2*pi_s),format="csr")
    return h+h.getH()-2*math.pi*detuning_hz*kron(trans(M,M),eye(cutoff),format="csr")


def collapse_operators(cutoff,noise=Noise()):
    integer("cutoff",cutoff,2)
    ident=eye(cutoff,format="csr")
    a=diags(np.sqrt(np.arange(1,cutoff)),1,format="csr")
    active=trans(G,G)+trans(M,M)
    out=[]
    # Equal up/down coefficients: d<n>/dt = heating_quanta_s for
    # an unbounded oscillator, away from the cutoff.
    if noise.heating_quanta_s:
        out.extend(math.sqrt(noise.heating_quanta_s)*kron(active,op,format="csr")
                   for op in (a,a.getH()))
    for source in (G,M):
        r=noise.electronic_loss_s+noise.scattering_loss_s
        if r:out.append(math.sqrt(r)*kron(trans(LOSS,source),ident,format="csr"))
    if noise.nuclear_decay_s:
        out.append(math.sqrt(noise.nuclear_decay_s)*kron(trans(G,M),ident,format="csr"))
    if noise.pure_dephasing_s:
        out.append(math.sqrt(noise.pure_dephasing_s/2)*kron(trans(G,G)-trans(M,M),ident,format="csr"))
    return out


def generator(h,ops):
    d=h.shape[0];ident=eye(d,format="csr",dtype=complex)
    result=-1j*(kron(ident,h,format="csr")-kron(h.T,ident,format="csr"))
    for c in ops:
        q=c.getH()@c
        result+=kron(c.conjugate(),c,format="csr")-.5*(kron(ident,q,format="csr")+kron(q.T,ident,format="csr"))
    return result.tocsr()


def evolve(t,s,mode=Mode(),noise=Noise(),nbar=0.,cutoff=24,detuning_hz=0.,
           pi_s=NOMINAL_PI_S,fock=None,drive=True,points=41):
    """Unconditional sparse Lindblad propagation; loss has zero target overlap."""
    nonnegative("time",t);integer("points",points,2)
    w,tail=thermal_weights(nbar,cutoff)
    if fock is not None:
        integer("fock",fock)
        if fock>=cutoff:raise ValueError("fock outside cutoff")
        w=np.eye(cutoff)[fock];tail=0.
    h=resolved_hamiltonian(s,eta(mode),cutoff,detuning_hz,pi_s)
    if not drive:h=h*0
    # scattering loss is drive-active only
    if not drive:noise=Noise(noise.heating_quanta_s,noise.electronic_loss_s,0.,
                             noise.nuclear_decay_s,noise.pure_dephasing_s)
    l=generator(h,collapse_operators(cutoff,noise))
    d=3*cutoff
    init=np.zeros(d*d,complex);init[np.arange(cutoff)*(d+1)]=w
    times=np.linspace(0,t,points)
    vs=np.repeat(init[None,:],points,axis=0) if t==0 else expm_multiply(l,init,start=0.,stop=t,num=points,
                                                               traceA=l.diagonal().sum())
    rows=[]
    for time,v in zip(times,vs):
        p=np.real(v[np.arange(d)*(d+1)]).reshape(3,cutoff)
        surv=float(p[:2].sum())
        rows.append({"time_s":float(time),"ground":float(p[G].sum()),"isomer":float(p[M].sum()),
                     "outside":float(p[LOSS].sum()),"survival":surv,
                     "nbar_active":float(p[:2].sum(axis=0)@np.arange(cutoff)/surv) if surv>1e-12 else None,
                     "top_active_probability":float(p[:2,-1].sum()),
                     "trace":float(p.sum())})
    return {"rows":rows,"thermal_tail":tail,"cutoff":cutoff,"final_density":vs[-1].reshape((d,d),order="F")}


def spin_motion_metrics(rho,cutoff):
    """Conditional active spin-mode negativity and purity, not two-ion entanglement."""
    a=rho[:2*cutoff,:2*cutoff]
    survival=float(np.trace(a).real)
    if survival<=1e-12:return {"survival":survival,"negativity":None,"spin_purity":None}
    tensor=(a/survival).reshape(2,cutoff,2,cutoff)
    pt=tensor.transpose(2,1,0,3).reshape(2*cutoff,2*cutoff)
    eig=np.linalg.eigvalsh((pt+pt.conj().T)/2)
    spin=np.trace(tensor,axis1=1,axis2=3)
    return {"survival":survival,"negativity":float(-eig[eig<0].sum()),
            "spin_purity":float(np.trace(spin@spin).real)}


def run(output_dir=Path("results/EXP-021")):
    dest=Path(output_dir);dest.mkdir(parents=True,exist_ok=True)
    co=Mode();counter=Mode(beam_angle_deg=180.)
    zero=Noise(0,0,0,0,0)
    summary={"status":"effective theoretical model; not a demonstrated nuclear sideband",
             "mode":asdict(co),"noise":asdict(Noise()),"nominal_pi_s":NOMINAL_PI_S,
             "geometry":{},"rates":[],"thermal":[],"open_cases":{},"cutoff_checks":[]}
    print("EXP-021: Nuclear qubit coherent motional sidebands, 229Th3+")
    print("Effective 4 ms carrier benchmark; 1 MHz single mode; two absorbed photons.")
    for label,mode in (("co",co),("counter",counter)):
        ld=eta(mode);summary["geometry"][label]={"eta":ld,"zero_point_m":zero_point_length(mode),
                         "k_eff_rad_m":effective_k(mode)}
        print(f"{label:9s} eta={ld:.6f}; carrier n=0 Rabi={rabi_hz(0,0,ld):.3f} Hz; blue n=0 Rabi={rabi_hz(0,1,ld):.3f} Hz")
        for n in range(6):
            for s in (-1,0,1):
                summary["rates"].append({"geometry":label,"n":n,"sideband":s,"rabi_hz":rabi_hz(n,s,ld),
                                         "pi_s":calibrated_pi_s(n,s,ld)})
    ld=eta(co)
    print("Thermal excitation: carrier at n=0 pi time, red/blue at n=1/0 pi time:")
    for nb in (0.,.05,.5,2.,5.):
        entries={"nbar":nb,"eta_rms":abs(ld)*math.sqrt(2*nb+1)}
        for s in (-1,0,1):
            t=calibrated_pi_s(1 if s==-1 else 0,s,ld)
            entries[str(s)],entries["thermal_tail"]=thermal_excitation(t,s,ld,nb,100)
        summary["thermal"].append(entries)
        print(f"  nbar={nb:5.2f} carrier={entries['0']:.6f} red={entries['-1']:.6f} blue={entries['1']:.6f}")
    # Identical short-pulse red/blue ratio is a thermometry check.
    summary["weak_sideband_thermometry"]=[]
    for nb in (0.,.05,.5,2.,5.):
        red,_=thermal_excitation(.0001,-1,ld,nb,100)
        blue,_=thermal_excitation(.0001,1,ld,nb,100)
        summary["weak_sideband_thermometry"].append({"nbar":nb,"red_blue_ratio":red/blue,
                                                    "expected":nb/(1+nb)})
    scenarios=[
        ("carrier_cooled",0,co,.05,None,Noise()),
        ("blue_n0_ideal",1,co,0.,0,zero),
        ("red_n1_ideal",-1,co,0.,1,zero),
        ("red_n0_dark",-1,co,0.,0,zero),
        ("blue_cooled_nominal",1,co,.05,None,Noise()),
        ("blue_heating_10",1,co,.05,None,Noise(10.)),
        ("blue_heating_100",1,co,.05,None,Noise(100.)),
        ("blue_counter_nominal",1,counter,.05,None,Noise()),
    ]
    rows=[]
    print("Resolved open-system pulse cases (unconditional isomer population):")
    for label,s,mode,nb,fock,noise in scenarios:
        t=calibrated_pi_s(1 if s==-1 else 0,s,eta(mode))
        result=evolve(t,s,mode,noise,nb,32,fock=fock)
        end=result["rows"][-1]
        summary["open_cases"][label]={"sideband":s,"mode":asdict(mode),"noise":asdict(noise),
          "initial_nbar":nb,"fock":fock,"thermal_tail":result["thermal_tail"],**end}
        print(f"  {label:24s} t={t*1000:8.3f} ms Pm={end['isomer']:.6f} outside={end['outside']:.6f} nbar={end['nbar_active']:.6f}")
        rows.extend({"case":label,**r} for r in result["rows"])
    summary["spin_motion_half_blue"]={}
    for label,noise in (("ideal",zero),("nominal",Noise()),("heating_100",Noise(100.))):
        state=evolve(calibrated_pi_s(0,1,ld)/2,1,co,noise,0.,24,fock=0,points=2)
        summary["spin_motion_half_blue"][label]=spin_motion_metrics(state["final_density"],24)
    print("Half-blue-pulse spin-motion negativity (conditional):",
          f"{summary['spin_motion_half_blue']['ideal']['negativity']:.6f} ideal,",
          f"{summary['spin_motion_half_blue']['heating_100']['negativity']:.6f} heating")
    # Full Hamiltonian check: all sidebands retained, closed system only.
    spectrum=[]
    for s in (-1,0,1):
        t=calibrated_pi_s(1 if s==-1 else 0,s,ld)
        for offset in np.linspace(-500,500,51):
            p,_=exact_coherent_excitation(t,s*co.frequency_hz+float(offset),co,.05,16)
            r,_=thermal_excitation(t,s,ld,.05,16,float(offset))
            spectrum.append({"sideband":s,"offset_hz":float(offset),"absolute_detuning_hz":s*co.frequency_hz+float(offset),
                             "pulse_s":t,"full_coherent":p,"resolved_coherent":r})
    summary["spectral_centers"]=[x for x in spectrum if x["offset_hz"]==0]
    for cutoff in (16,24,32,48):
        end=evolve(calibrated_pi_s(0,1,ld),1,co,Noise(100.),.05,cutoff,points=2)
        summary["cutoff_checks"].append({"cutoff":cutoff,"thermal_tail":end["thermal_tail"],**end["rows"][-1]})
    print("Strong-heating cutoff convergence:")
    for x in summary["cutoff_checks"]:
        print(f"  N={x['cutoff']:2d} Pm={x['isomer']:.6f} top={x['top_active_probability']:.3e}")
    (dest/"sideband_summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False),encoding="utf-8")
    for filename,data in (("sideband_traces.csv",rows),("sideband_spectrum.csv",spectrum),
                          ("sideband_couplings.csv",summary["rates"])):
        with (dest/filename).open("w",newline="",encoding="utf-8") as f:
            w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
    print("Saved outputs in",dest)
    print("WARNING: sideband drive, scattering sink and heating are model assumptions; no two-ion gate or measured nuclear sideband claimed.")
    return summary


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output-dir",type=Path,default=Path("results/EXP-021"))
    run(p.parse_args().output_dir)
