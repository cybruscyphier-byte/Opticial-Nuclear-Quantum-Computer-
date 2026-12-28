"""EXP-023: effective nuclear-to-photon dual-rail emitter, 229Th3+.

Coherent branch Hamiltonian and single-excitation output wavepackets.
Candidate common final ion state and optical couplings are hypothetical.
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

from .exp021_sidebands import NOMINAL_PI_S, nonnegative, positive, integer
from .exp014_branching import Parameters

S,E,C=range(3)
CAVITY_DRIVE_HZ=1/(2*NOMINAL_PI_S)


@dataclass(frozen=True)
class Branch:
    drive_hz: float=CAVITY_DRIVE_HZ
    cavity_g_hz: float=1000.
    excited_detuning_hz: float=0.
    cavity_detuning_hz: float=0.
    drive_phase_rad: float=0.
    output_offset_hz: float=0.
    excited_loss_s: float=1000.
    source_loss_s: float=Parameters().gamma_s
    kappa_external_s: float=2*math.pi*3600
    kappa_internal_s: float=2*math.pi*400
    collection_efficiency: float=1.

    def __post_init__(self):
        for k in ("drive_hz","cavity_g_hz","excited_loss_s","source_loss_s",
                  "kappa_external_s","kappa_internal_s"):
            nonnegative(k,getattr(self,k))
        for k in ("excited_detuning_hz","cavity_detuning_hz","drive_phase_rad","output_offset_hz"):
            if not math.isfinite(getattr(self,k)):raise ValueError(f"{k} must be finite")
        if not 0<=self.collection_efficiency<=1:raise ValueError("collection efficiency must be in [0,1]")


@dataclass(frozen=True)
class Interface:
    branch0: Branch=Branch()
    branch1: Branch=Branch()
    duration_s: float=.04
    residual_ion_overlap: float=1.
    phase_correction_rad: float=0.

    def __post_init__(self):
        positive("duration_s",self.duration_s)
        if not isinstance(self.branch0,Branch) or not isinstance(self.branch1,Branch):
            raise ValueError("branches must be Branch objects")
        if not 0<=self.residual_ion_overlap<=1:raise ValueError("overlap must be in [0,1]")
        if not math.isfinite(self.phase_correction_rad):raise ValueError("phase correction must be finite")


def hamiltonian(b=Branch()):
    """H/hbar in rad/s, rotating frame (source, intermediate, cavity excitation).

    Coupling for branch j is an effective Raman chain to a candidate
    common final ion state and one photon in logical rail j.
    """
    h=np.diag([0.,2*math.pi*b.excited_detuning_hz,2*math.pi*b.cavity_detuning_hz]).astype(complex)
    h[E,S]=math.pi*b.drive_hz*np.exp(1j*b.drive_phase_rad)
    h[S,E]=h[E,S].conjugate()
    h[C,E]=h[E,C]=2*math.pi*b.cavity_g_hz
    return h


def amplitude_generator(b=Branch()):
    rates=[b.source_loss_s,b.excited_loss_s,b.kappa_external_s+b.kappa_internal_s]
    return -1j*hamiltonian(b)-.5*np.diag(rates)


def cooperativity_proxy(b=Branch()):
    """4 g^2/(kappa gamma) in energy-decay rate convention; not mapping probability."""
    denom=(b.kappa_external_s+b.kappa_internal_s)*b.excited_loss_s
    if denom==0:return None
    return 4*(2*math.pi*b.cavity_g_hz)**2/denom


def amplitude_trace(b,t,points=201):
    nonnegative("time",t);integer("points",points,2)
    step=t/(points-1)
    u=expm(amplitude_generator(b)*step)
    v=np.array([1.,0.,0.],complex)
    values=[]
    for _ in range(points):
        values.append(v.copy());v=u@v
    return np.linspace(0,t,points),np.array(values)


def branch_integrals(b,t,points=201):
    """Exact interval propagator for density and accumulated loss/flux.

    This computes no-jump density without renormalization and the
    cumulative first-event probabilities. No time quadrature of narrow
    temporal features is needed, including short-lived intermediates.
    """
    nonnegative("time",t);integer("points",points,2)
    m=amplitude_generator(b)
    l=np.kron(np.eye(3),m)+np.kron(m.conj(),np.eye(3))
    a=np.zeros((13,13),complex);a[:9,:9]=l
    a[9,S+3*S]=b.source_loss_s
    a[10,E+3*E]=b.excited_loss_s
    a[11,C+3*C]=b.kappa_external_s
    a[12,C+3*C]=b.kappa_internal_s
    step=expm(a*t/(points-1))
    v=np.zeros(13,complex);v[0]=1
    rows=[]
    for time in np.linspace(0,t,points):
        p=np.diag(v[:9].reshape(3,3,order="F")).real
        loss=v[9:].real
        rows.append({"time_s":float(time),"source":float(p[S]),"intermediate":float(p[E]),
                     "cavity":float(p[C]),"source_loss":float(loss[0]),"excited_loss":float(loss[1]),
                     "external_photon":float(loss[2]),"internal_loss":float(loss[3]),
                     "collected_photon":float(loss[2]*b.collection_efficiency),
                     "probability_balance":float(p.sum()+loss.sum())})
        v=step@v
    return rows


def integrated_overlap(b0,b1,t,points=201):
    """Integral of f0(t) f1*(t) in a shared temporal reference.

    The logical rails are orthogonal; overlap refers to unresolved
    temporal/spectral mode functions after factoring out the rail label.
    Independent rail rotating-frame carrier offsets are made explicit.
    """
    nonnegative("time",t);integer("points",points,2)
    m0,m1=amplitude_generator(b0),amplitude_generator(b1)
    l=np.kron(np.eye(3),m0)+np.kron(m1.conj(),np.eye(3))
    l-=2j*math.pi*(b0.output_offset_hz-b1.output_offset_hz)*np.eye(9)
    a=np.zeros((10,10),complex);a[:9,:9]=l
    a[9,C+3*C]=math.sqrt(b0.kappa_external_s*b1.kappa_external_s*
                             b0.collection_efficiency*b1.collection_efficiency)
    step=expm(a*t/(points-1))
    v=np.zeros(10,complex);v[0]=1
    out=[]
    for _ in range(points):
        out.append(v[9]);v=step@v
    return np.array(out)


def success_gram(config=Interface(),points=201):
    b0,b1=config.branch0,config.branch1
    r0=branch_integrals(b0,config.duration_s,points)
    r1=branch_integrals(b1,config.duration_s,points)
    overlap=integrated_overlap(b0,b1,config.duration_s,points)
    # A local rail-1 phase correction e^(i phi) changes rho01 by e^(-i phi).
    c=overlap[-1]*config.residual_ion_overlap*np.exp(-1j*config.phase_correction_rad)
    p0,p1=r0[-1]["collected_photon"],r1[-1]["collected_photon"]
    gram=np.array([[p0,c],[c.conjugate(),p1]],complex)
    if np.linalg.eigvalsh(gram).min()<-1e-7 or max(p0,p1)>1+1e-7:
        raise RuntimeError("nonphysical emission Gram matrix")
    return gram,r0,r1,overlap


def output_channel(rho,gram):
    """CPTP map to (rail0, rail1, failure) for a density matrix or matrix unit.

    Failure is a mathematical orthogonal flag collecting every non-target
    outcome, not a demonstrated nondestructive herald or recoverable source.
    """
    rho=np.asarray(rho,complex);gram=np.asarray(gram,complex)
    if rho.shape!=(2,2) or gram.shape!=(2,2):raise ValueError("expected 2x2 matrices")
    if not np.all(np.isfinite(gram)) or not np.allclose(gram,gram.conj().T,atol=1e-10) or np.linalg.eigvalsh(gram).min()<-1e-9 or np.max(np.diag(gram).real)>1+1e-9:
        raise ValueError("gram must be positive semidefinite with diagonals <=1")
    out=np.zeros((3,3),complex);out[:2,:2]=rho*gram
    out[2,2]=np.trace(rho)-np.trace(out[:2,:2])
    return out


def channel_metrics(gram):
    """Leakage-inclusive Haar state-average and reference-entanglement overlap."""
    p0,p1=map(float,np.diag(gram).real);c=gram[0,1]
    s=(p0+p1)/2
    fe=(p0+p1+2*c.real)/4
    avg=(2*fe+s)/3
    # For the maximally entangled reference, successful block has trace s.
    # Its partial transpose has negative eigenvalue -|c|/2; flag branch
    # contributes no negativity.
    return {"rail0_success":p0,"rail1_success":p1,"mean_success":s,"failure":1-s,
            "worst_basis_success":min(p0,p1),"branch_success_imbalance":abs(p0-p1),
            "coherence_real":float(c.real),"coherence_imag":float(c.imag),
            "normalized_mode_and_ion_overlap":float(abs(c)/math.sqrt(p0*p1)) if p0*p1>1e-24 else None,
            "unconditional_entanglement_fidelity":float(fe),
            "conditional_reference_bell_fidelity":float(fe/s) if s>1e-12 else None,
            "unconditional_average_fidelity":float(avg),
            "survival_weighted_conditional_fidelity":float(avg/s) if s>1e-12 else None,
            "unconditional_reference_negativity":float(abs(c)/2),
            "conditional_reference_negativity":float(abs(c)/(2*s)) if s>1e-12 else None}


def reference_state(gram):
    """Reference qubit untouched; output photon/failure is dimension 3."""
    out=np.zeros((6,6),complex)
    for i in range(2):
        for j in range(2):
            x=np.zeros((2,2),complex);x[i,j]=1
            out[3*i:3*i+3,3*j:3*j+3]=output_channel(x,gram)/2
    return out


def evaluate(config=Interface(),points=201):
    gram,r0,r1,overlap=success_gram(config,points)
    m=channel_metrics(gram)
    p0,p1=map(float,np.diag(gram).real)
    m["normalized_photonic_mode_overlap"]=float(abs(overlap[-1])/math.sqrt(p0*p1)) if p0*p1>1e-24 else None
    m["overlap_phase_rad"]=float(np.angle(overlap[-1]))
    m["attempt_rate_upper_bound_hz"]=1/config.duration_s
    m["collected_photon_rate_upper_bound_hz"]=m["mean_success"]/config.duration_s
    return {"metrics":m,"gram":gram,"branch0_trace":r0,"branch1_trace":r1,"overlap":overlap}


def run(output_dir=Path("results/EXP-023")):
    dest=Path(output_dir);dest.mkdir(parents=True,exist_ok=True)
    base=Branch()
    ideal=replace(base,excited_loss_s=0.,source_loss_s=0.,kappa_external_s=2*math.pi*4000,kappa_internal_s=0.)
    cases={
        "matched_loss_free":Interface(ideal,ideal),
        "matched_nominal":Interface(),
        "short_lived_1ns_auxiliary":Interface(replace(base,excited_loss_s=1e9),replace(base,excited_loss_s=1e9)),
        "drive1_minus_10pct":Interface(base,replace(base,drive_hz=.9*base.drive_hz)),
        "coupling1_minus_20pct":Interface(base,replace(base,cavity_g_hz=.8*base.cavity_g_hz)),
        "cavity1_detuning_500hz":Interface(base,replace(base,cavity_detuning_hz=500.)),
        "excited1_detuning_500hz":Interface(base,replace(base,excited_detuning_hz=500.)),
        "phase1_0p3rad":Interface(base,replace(base,drive_phase_rad=.3)),
        "phase1_corrected":Interface(base,replace(base,drive_phase_rad=.3),phase_correction_rad=-.3),
        "output_offset_10hz":Interface(base,replace(base,output_offset_hz=10.)),
        "output_offset_100hz":Interface(base,replace(base,output_offset_hz=100.)),
        "residual_ion_overlap_0p9":Interface(residual_ion_overlap=.9),
        "distinct_final_ions":Interface(residual_ion_overlap=0.),
        "collection_50pct":Interface(replace(base,collection_efficiency=.5),replace(base,collection_efficiency=.5)),
        "collection1_50pct":Interface(base,replace(base,collection_efficiency=.5)),
    }
    summary={"status":"hypothetical effective dual-rail emitter; common final ion and couplings unverified",
             "basis":["rail0","rail1","failure"],"cases":{},"duration_sweep":[]}
    rows=[];wave=[]
    print("EXP-023: Nuclear-photonic interface Hamiltonian, 229Th3+")
    print("Dual rail, single excitation, two candidate coherent Raman chains. Emission only.")
    print("Case                              Success     F avg(uncond) F avg(cond)  Ref Bell(cond)  Mode overlap")
    for label,config in cases.items():
        r=evaluate(config);m=r["metrics"]
        summary["cases"][label]={"config":asdict(config),"branch0":r["branch0_trace"][-1],
           "branch1":r["branch1_trace"][-1],"branch0_cooperativity_proxy":cooperativity_proxy(config.branch0),
           "branch1_cooperativity_proxy":cooperativity_proxy(config.branch1),**m}
        print(f"{label:33s} {m['mean_success']:12.6g} {m['unconditional_average_fidelity']:13.6g} "
              f"{m['survival_weighted_conditional_fidelity']:11.6f} {m['conditional_reference_bell_fidelity']:14.6f} "
              f"{m['normalized_photonic_mode_overlap']:13.6f}")
        rows.append({"case":label,**m})
        if label in ("matched_nominal","output_offset_100hz","distinct_final_ions","short_lived_1ns_auxiliary"):
            times,a0=amplitude_trace(config.branch0,config.duration_s)
            _,a1=amplitude_trace(config.branch1,config.duration_s)
            for i,t in enumerate(times):
                f0=math.sqrt(config.branch0.kappa_external_s*config.branch0.collection_efficiency)*a0[i,C]*np.exp(-2j*math.pi*config.branch0.output_offset_hz*t)
                f1=math.sqrt(config.branch1.kappa_external_s*config.branch1.collection_efficiency)*a1[i,C]*np.exp(-2j*math.pi*config.branch1.output_offset_hz*t)
                wave.append({"case":label,"time_s":float(t),"flux0_s":float(abs(f0)**2),"flux1_s":float(abs(f1)**2),
                             "f0_real":float(f0.real),"f0_imag":float(f0.imag),"f1_real":float(f1.real),"f1_imag":float(f1.imag),
                             "p0_cumulative":r["branch0_trace"][i]["collected_photon"],
                             "p1_cumulative":r["branch1_trace"][i]["collected_photon"],
                             "overlap_real":float(r["overlap"][i].real),"overlap_imag":float(r["overlap"][i].imag)})
    print("Matched nominal emission-window sweep (upper bound, excludes reset/overhead):")
    for t in (.001,.005,.01,.02,.04,.08,.16):
        m=evaluate(Interface(duration_s=t),points=2)["metrics"]
        summary["duration_sweep"].append({"duration_s":t,**m})
        print(f"  {t*1000:6.1f} ms: success={m['mean_success']:.6f}; photon rate upper bound={m['collected_photon_rate_upper_bound_hz']:.3f}/s")
    (dest/"photonic_summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False),encoding="utf-8")
    for file,data in (("photonic_sweep.csv",rows),("photon_wavepackets.csv",wave),("emission_duration_sweep.csv",summary["duration_sweep"])):
        with (dest/file).open("w",newline="",encoding="utf-8") as f:
            w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
    print("Saved outputs in",dest)
    print("WARNING: 1 ms auxiliary lifetime, cavity coupling, collection and common final ion are hypothetical; no receiving ion or heralded handoff claimed.")
    return summary


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output-dir",type=Path,default=Path("results/EXP-023"))
    run(p.parse_args().output_dir)
