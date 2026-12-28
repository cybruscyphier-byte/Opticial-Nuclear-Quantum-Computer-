"""EXP-022: effective two-ion nuclear-qubit MS gate, 229Th3+.

Single selected axial mode, Lamb-Dicke force, exact Gaussian reduced
spin map with diffusion, and independent finite-Fock Lindblad check.
All nuclear drive and loss parameters are sensitivity assumptions.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
from dataclasses import dataclass, asdict, replace
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix, eye, kron, diags
from scipy.sparse.linalg import expm_multiply

from .exp021_sidebands import (Mode,eta,thermal_weights,generator,nonnegative,
                              positive,integer,NOMINAL_PI_S)
from .exp018_coherence import NUCLEAR_T1_S
from .exp014_branching import Parameters

I=np.eye(2,dtype=complex)
X=np.array([[0,1],[1,0]],complex)
Y=np.array([[0,-1j],[1j,0]],complex)
Z=np.diag([1.,-1.]).astype(complex)
XX=np.kron(X,X)
TARGET=(np.eye(4)+1j*XX)/math.sqrt(2)
GG=np.array([1,0,0,0],complex)
BELL=TARGET@GG
HAD=np.array([[1,1],[1,-1]],complex)/math.sqrt(2)


@dataclass(frozen=True)
class Gate:
    axial_hz: float=1e6
    selected_mode: str="com"
    beam_angle_deg: float=0.
    mode_angle_deg: float=0.
    carrier_pi_s: float=NOMINAL_PI_S
    amplitude1: float=1.
    amplitude2: float=1.
    phase1_rad: float=0.
    phase2_rad: float=0.
    detuning_error_hz: float=0.
    duration_scale: float=1.

    def __post_init__(self):
        for k in ("axial_hz","carrier_pi_s","duration_scale"):positive(k,getattr(self,k))
        for k in ("amplitude1","amplitude2"):nonnegative(k,getattr(self,k))
        if self.selected_mode not in ("com","stretch"):raise ValueError("mode must be com or stretch")
        Mode(frequency_hz=self.axial_hz,beam_angle_deg=self.beam_angle_deg,mode_angle_deg=self.mode_angle_deg)
        for k in ("phase1_rad","phase2_rad","detuning_error_hz"):
            if not math.isfinite(getattr(self,k)):raise ValueError(f"{k} must be finite")
        if abs(eta(Mode(frequency_hz=self.axial_hz,beam_angle_deg=self.beam_angle_deg,
                        mode_angle_deg=self.mode_angle_deg)))<1e-12:
            raise ValueError("zero projected coupling cannot calibrate a gate")


@dataclass(frozen=True)
class Noise:
    nbar: float=.05
    heating_quanta_s: float=0.
    electronic_loss_s: float=Parameters().gamma_s
    scattering_loss_s: float=10.10
    nuclear_decay_s: float=1/NUCLEAR_T1_S
    pure_dephasing_s: float=0.

    def __post_init__(self):
        for k,v in asdict(self).items():nonnegative(k,v)


def collective_modes(gate=Gate()):
    """Two equal masses in a harmonic axial well, linearized Coulomb modes."""
    d={}
    for label,f,sign in (("com",gate.axial_hz,1),("stretch",math.sqrt(3)*gate.axial_hz,-1)):
        ld=eta(Mode(frequency_hz=f,beam_angle_deg=gate.beam_angle_deg,mode_angle_deg=gate.mode_angle_deg))/math.sqrt(2)
        d[label]={"frequency_hz":f,"participation":[1/math.sqrt(2),sign/math.sqrt(2)],
                  "eta1":ld,"eta2":sign*ld}
    return d


def gate_parameters(gate=Gate()):
    mode=collective_modes(gate)[gate.selected_mode]
    omega=math.pi/gate.carrier_pi_s
    nominal=abs(mode["eta1"])*omega/2
    # g_i in rad/s. For the selected stretch mode relative phase pi
    # is automatically applied to ion 2 to compensate its mode sign.
    # Actual laser phase errors remain explicit, relative to that convention.
    g1=nominal*gate.amplitude1
    g2=nominal*gate.amplitude2
    d0=4*nominal
    d=d0+2*math.pi*gate.detuning_error_hz
    t=2*math.pi/d0*gate.duration_scale
    return {"mode":mode,"g1_rad_s":g1,"g2_rad_s":g2,"nominal_detuning_hz":d0/(2*math.pi),
            "actual_detuning_hz":d/(2*math.pi),"delta_rad_s":d,"gate_time_s":t}


def basis(gate):
    def b(phi):return np.diag([1.,np.exp(1j*phi)])@HAD
    return np.kron(b(gate.phase1_rad),b(gate.phase2_rad))


def phase_space(t,delta):
    """Displacement per force, geometric phase per force^2, diffusion integral.

    H/hbar=delta*n + S*(a+a†). Stable at delta=0 and small delta*t.
    """
    nonnegative("time",t)
    if not math.isfinite(delta):raise ValueError("delta must be finite")
    x=delta*t
    if abs(x)<1e-3:
        a=-1j*t*np.exp(-1j*x/2)*np.sinc(x/(2*math.pi))
        ph=t*t*(x/6-x**3/120+x**5/5040)
        integ=t**3*(1/3-x*x/60+x**4/2520)
    else:
        a=np.expm1(-1j*x)/delta
        ph=(x-math.sin(x))/(delta*delta)
        integ=2*(t-math.sin(x)/delta)/(delta*delta)
    return a,ph,integ


def force_eigenvalues(p):
    a,b=p["g1_rad_s"],p["g2_rad_s"]
    return np.array([a+b,a-b,-a+b,-a-b])


def gaussian_multiplier(gate=Gate(),noise=Noise(),time_s=None):
    """Exact reduced spin Schur multiplier in force eigenbasis.

    Thermal harmonic mode plus independent balanced diffusion D[a]+D[a†].
    Nuclear T1 and pure dephasing are excluded here (included separately
    in the finite-Fock numerical check).
    """
    p=gate_parameters(gate);t=p["gate_time_s"] if time_s is None else time_s
    a,ph,integ=phase_space(t,p["delta_rad_s"])
    s=force_eigenvalues(p)
    diff=s[:,None]-s[None,:]
    phase=ph*(s[:,None]**2-s[None,:]**2)
    decay=((noise.nbar+.5)*abs(a)**2+noise.heating_quanta_s*integ)*diff**2
    return np.exp(1j*phase-decay),a,ph


def survival_factor(t,noise):
    # Independent, equal, irreversible first-event erasure on both ions.
    return math.exp(-2*(noise.electronic_loss_s+noise.scattering_loss_s)*t)


def reduced_spin(rho,gate=Gate(),noise=Noise(),time_s=None,unconditional=False):
    p=gate_parameters(gate);t=p["gate_time_s"] if time_s is None else time_s
    c,_,_=gaussian_multiplier(gate,noise,t)
    v=basis(gate)
    out=v@(c*(v.conj().T@rho@v))@v.conj().T
    return out*survival_factor(t,noise) if unconditional else out


def concurrence(rho):
    # rho is normalized two-qubit density.
    yy=np.kron(Y,Y)
    eig,u=np.linalg.eigh((rho+rho.conj().T)/2)
    root=(u*np.sqrt(np.maximum(eig,0)))@u.conj().T
    q=root@yy@rho.conj()@yy@root
    vals=np.sqrt(np.maximum(np.linalg.eigvalsh((q+q.conj().T)/2),0))[::-1]
    return float(max(0.,vals[0]-sum(vals[1:])))


def negativity(rho):
    pt=rho.reshape(2,2,2,2).transpose(2,1,0,3).reshape(4,4)
    e=np.linalg.eigvalsh((pt+pt.conj().T)/2)
    return float(-e[e<0].sum())


def bell_metrics(rho,survival):
    fidelity=float(np.vdot(BELL,rho@BELL).real)
    return {"conditional_bell_fidelity":fidelity,"unconditional_bell_fidelity":fidelity*survival,
            "conditional_concurrence":concurrence(rho),"conditional_negativity":negativity(rho),
            "logical_survival":survival,"outside_probability":1-survival,
            "Pgg_conditional":float(rho[0,0].real),"Pmm_conditional":float(rho[3,3].real),
            "coherence_gg_mm_abs":float(abs(rho[0,3])),
            "coherence_gg_mm_imag":float(rho[0,3].imag)}


def gate_metrics(gate=Gate(),noise=Noise()):
    p=gate_parameters(gate);t=p["gate_time_s"]
    c,a,ph=gaussian_multiplier(gate,noise)
    v=basis(gate)
    # F_e relative to TARGET, using diagonal Kraus operators in force basis.
    w=np.diag(v.conj().T@TARGET.conj().T@v)
    fe=float(np.real(w@c@w.conj())/16)
    surv=survival_factor(t,noise)
    avg=(4*fe+1)/5
    r=bell_metrics(reduced_spin(np.outer(GG,GG.conj()),gate,noise),surv)
    r.update({"conditional_entanglement_fidelity":fe,"unconditional_entanglement_fidelity":fe*surv,
              "conditional_average_gate_fidelity":avg,"unconditional_average_gate_fidelity":avg*surv,
              "gate_time_s":t,"attempt_rate_upper_bound_hz":1/t,"surviving_attempt_rate_upper_bound_hz":surv/t,"ideal_loop_phase_rad":2*p["g1_rad_s"]*p["g2_rad_s"]*ph,
              "max_residual_displacement":float(max(abs(force_eigenvalues(p)*a))),
              "mean_coherent_excess_phonons":float((p["g1_rad_s"]**2+p["g2_rad_s"]**2)*abs(a)**2),
              "mean_phonons_gg":float(noise.nbar+noise.heating_quanta_s*t+
                  (p["g1_rad_s"]**2+p["g2_rad_s"]**2)*abs(a)**2),
              "eta_rms":abs(p["mode"]["eta1"])*math.sqrt(2*noise.nbar+1)})
    return r


def finite_hamiltonian(gate,cutoff):
    integer("cutoff",cutoff,2)
    p=gate_parameters(gate);v=basis(gate)
    s=csr_matrix((v*force_eigenvalues(p))@v.conj().T)
    a=diags(np.sqrt(np.arange(1,cutoff)),1,format="csr")
    h=kron(eye(4),diags(p["delta_rad_s"]*np.arange(cutoff)),format="csr")
    h=h+kron(s,a+a.getH(),format="csr")
    return h.tocsr(),a


def finite_bell(gate=Gate(),noise=Noise(),cutoff=16,points=2,time_s=None):
    """Independent finite-Fock Lindblad check on Bell input only.

    Trace-preserving conditional active map plus exact external erasure weight.
    Includes nuclear relaxation and pure dephasing during drive in addition
    to diffusion. These two noncommuting channels are absent from the Gaussian
    average gate fidelity. Numerical evolution is unconditional on motion.
    """
    integer("points",points,2)
    p=gate_parameters(gate);t=p["gate_time_s"] if time_s is None else time_s
    nonnegative("time",t)
    w,tail=thermal_weights(noise.nbar,cutoff)
    h,a=finite_hamiltonian(gate,cutoff);ops=[]
    if noise.heating_quanta_s:
        ops.extend(math.sqrt(noise.heating_quanta_s)*kron(eye(4),op,format="csr") for op in (a,a.getH()))
    lowering=np.array([[0,1],[0,0]],complex)
    for first in (True,False):
        if noise.nuclear_decay_s:
            spin=np.kron(lowering,I) if first else np.kron(I,lowering)
            ops.append(math.sqrt(noise.nuclear_decay_s)*kron(csr_matrix(spin),eye(cutoff),format="csr"))
        if noise.pure_dephasing_s:
            spin=np.kron(Z,I) if first else np.kron(I,Z)
            ops.append(math.sqrt(noise.pure_dephasing_s/2)*kron(csr_matrix(spin),eye(cutoff),format="csr"))
    l=generator(h,ops)
    init=np.kron(np.outer(GG,GG.conj()),np.diag(w)).reshape(-1,order="F")
    vs=np.repeat(init[None,:],points,axis=0) if t==0 else expm_multiply(l,init,start=0.,stop=t,num=points,
                                                                traceA=l.diagonal().sum())
    rows=[];d=4*cutoff
    for time,state in zip(np.linspace(0,t,points),vs):
        rho=state.reshape(d,d,order="F")
        tensor=rho.reshape(4,cutoff,4,cutoff)
        spin=np.trace(tensor,axis1=1,axis2=3)
        motion=np.trace(tensor,axis1=0,axis2=2)
        r=bell_metrics(spin,survival_factor(float(time),noise))
        r.update({"time_s":float(time),"trace_active":float(np.trace(rho).real),
                  "nbar":float(np.diag(motion).real@np.arange(cutoff)),
                  "top_probability":float(motion[-1,-1].real),
                  "spin_motion_product_distance":float(np.abs(np.linalg.eigvalsh(
                       (rho-np.kron(spin,motion)+(rho-np.kron(spin,motion)).conj().T)/2
                  )).sum()/2)})
        rows.append(r)
    return {"rows":rows,"thermal_tail":tail,"cutoff":cutoff,"final_spin":spin,"final_density":rho}


def spectator_estimate(gate=Gate()):
    """Independent off-resonant spectator contribution indicator only.

    Same bichromatic beat note and nominal force model; not included in
    fidelity. In stretch selection, compensation reverses spectator sign.
    """
    modes=collective_modes(gate);p=gate_parameters(gate)
    other="stretch" if gate.selected_mode=="com" else "com"
    d=2*math.pi*(modes[other]["frequency_hz"]-p["mode"]["frequency_hz"])+p["delta_rad_s"]
    a,ph,_=phase_space(p["gate_time_s"],d)
    g=abs(modes[other]["eta1"])*math.pi/(2*gate.carrier_pi_s)
    s1=g*gate.amplitude1;s2=-g*gate.amplitude2
    return {"mode":other,"detuning_hz":d/(2*math.pi),
            "max_residual_displacement_bound":float(abs(a)*(abs(s1)+abs(s2))),
            "XX_phase_estimate_rad":float(2*s1*s2*ph)}


def run(output_dir=Path("results/EXP-022")):
    dest=Path(output_dir);dest.mkdir(parents=True,exist_ok=True)
    base=Gate();nom=Noise();ideal=Noise(nbar=0.,electronic_loss_s=0.,scattering_loss_s=0.,nuclear_decay_s=0.)
    cases={
        "ideal_com":(base,ideal),
        "thermal_nbar_5":(base,replace(ideal,nbar=5.)),
        "nominal_two_tone_loss":(base,nom),
        "electronic_loss_only":(base,replace(nom,scattering_loss_s=0.)),
        "single_tone_loss_proxy":(base,replace(nom,scattering_loss_s=5.05)),
        "heating_1":(base,replace(nom,heating_quanta_s=1.)),
        "heating_10":(base,replace(nom,heating_quanta_s=10.)),
        "heating_100":(base,replace(nom,heating_quanta_s=100.)),
        "amplitude2_minus_5pct":(replace(base,amplitude2=.95),nom),
        "phase2_0p1rad":(replace(base,phase2_rad=.1),nom),
        "detuning_plus_1hz":(replace(base,detuning_error_hz=1.),nom),
        "duration_plus_5pct":(replace(base,duration_scale=1.05),nom),
        "counter_propagating":(replace(base,beam_angle_deg=180.),nom),
        "stretch_compensated":(replace(base,selected_mode="stretch"),nom),
    }
    summary={"status":"effective MS sensitivity model; no demonstrated nuclear two-ion gate",
             "collective_modes":collective_modes(),"target":"(|gg> + i|mm>)/sqrt(2); convert to Phi+ with local -pi/2 phase",
             "analytic_cases":{},"numerical_checks":{},"cutoff_checks":[]}
    rows=[]
    print("EXP-022: Two-ion nuclear-qubit MS entanglement, 229Th3+")
    print("One selected axial mode, 125 Hz assumed per-tone carrier Rabi frequency.")
    print("Case                              gate ms   Bell F(uncond)  Bell F(cond)  Gate F(uncond)  Survival")
    for label,(g,n) in cases.items():
        m=gate_metrics(g,n);summary["analytic_cases"][label]={"gate":asdict(g),"noise":asdict(n),
                "parameters":gate_parameters(g),"spectator_indicator":spectator_estimate(g),**m}
        rows.append({"case":label,**m})
        print(f"{label:32s} {1000*m['gate_time_s']:8.3f} {m['unconditional_bell_fidelity']:14.6f} "
              f"{m['conditional_bell_fidelity']:13.6f} {m['unconditional_average_gate_fidelity']:15.6f} {m['logical_survival']:10.6f}")
    traces=[]
    # Numerical check at selected time slices and with noncommuting noise.
    for label,g,n,cutoff in (("ideal",base,ideal,16),
        ("diffusion_10",base,replace(ideal,nbar=.05,heating_quanta_s=10.),24),
        ("detuned",replace(base,detuning_error_hz=1.),replace(ideal,nbar=.05),16),
        ("nominal_plus_nuclear_dephasing",base,replace(nom,pure_dephasing_s=1.,heating_quanta_s=10.),24)):
        out=finite_bell(g,n,cutoff,points=13)
        last=out["rows"][-1];a=gate_metrics(g,n)["conditional_bell_fidelity"]
        summary["numerical_checks"][label]={"gate":asdict(g),"noise":asdict(n),"thermal_tail":out["thermal_tail"],
            "cutoff":cutoff,"analytic_excluding_nuclear_and_dephasing":a,**last}
        traces.extend({"case":label,**r} for r in out["rows"])
        print(f"Finite {label:30s} Bell cond={last['conditional_bell_fidelity']:.6f}; product distance={last['spin_motion_product_distance']:.6f}")
    for k in (12,20,28):
        out=finite_bell(base,replace(ideal,nbar=.05,heating_quanta_s=100.),k)
        summary["cutoff_checks"].append({"cutoff":k,"thermal_tail":out["thermal_tail"],**out["rows"][-1]})
    print("Heating 100/s cutoff checks:",[(x["cutoff"],round(x["conditional_bell_fidelity"],6),
                                            round(x["top_probability"],8)) for x in summary["cutoff_checks"]])
    (dest/"entanglement_summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False),encoding="utf-8")
    for file,data in (("ms_gate_sweep.csv",rows),("ms_bell_traces.csv",traces),("ms_cutoff_checks.csv",summary["cutoff_checks"])):
        with (dest/file).open("w",newline="",encoding="utf-8") as f:
            w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
    print("Saved outputs in",dest)
    print("WARNING: Gaussian gate averages omit nuclear relaxation and internal dephasing, included only in finite Bell checks.")
    print("Assumed nuclear force, loss and heating are not measured device performance.")
    return summary


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output-dir",type=Path,default=Path("results/EXP-022"))
    run(p.parse_args().output_dir)
