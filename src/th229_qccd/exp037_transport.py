"""EXP-037: nuclear-state-preserving single-mode QCCD transport, 229Th3+.
Exact harmonic displacement for prescribed trajectories, Gaussian frequency
noise and phenomenological recooling. Not an electrode or hardware design.
"""
from __future__ import annotations
import argparse
import csv
import json
import math
from dataclasses import asdict,dataclass,replace
from pathlib import Path
import numpy as np
from numpy.polynomial import Polynomial
from scipy.constants import hbar,elementary_charge
from .exp013_three_level import ELECTRONIC_7S_LIFETIME_S
from .exp018_coherence import NUCLEAR_T1_S
from .exp021_sidebands import MASS_KG,integer,positive,nonnegative
from .exp022_entanglement import Gate,Noise,gate_metrics
from .exp024_receiver import probability
from .exp025_teleportation import idle_channel
from .exp032_temporal_qec import SPECIES,ENCODING

PROFILES={"linear":(1.,), "cubic":(0.,6.,-6.), "quintic":(0.,0.,30.,-60.,30.)}
CHARGE_C=3*elementary_charge


@dataclass(frozen=True)
class Transport:
    profile:str="quintic"
    distance_m:float=200e-6
    shuttle_s:float=20.3e-6
    frequency_hz:float=1e6
    frequency_error_fraction:float=0.
    trips:int=10
    dwell_s:float=100e-6
    initial_nbar:float=.05
    heating_quanta_s:float=10.
    zone_a_detuning_hz:float=0.
    zone_b_detuning_hz:float=100.
    common_noise_hz:float=10.
    independent_noise_hz:float=10.
    nuclear_decay_s_inv:float=1/NUCLEAR_T1_S
    pure_dephasing_s_inv:float=.1
    electronic_loss_s_inv:float=0.
    cooling_s:float=.001
    cooling_rate_s_inv:float=2000.
    cooling_target_nbar:float=.05
    cooling_contrast:float=.999
    cooling_loss_probability:float=.001
    gate_detuning_error_hz:float=1.

    def __post_init__(self):
        if self.profile not in PROFILES:raise ValueError("unknown trajectory")
        for k in ("shuttle_s","frequency_hz"):positive(k,getattr(self,k))
        for k in ("distance_m","dwell_s","initial_nbar","heating_quanta_s",
                  "common_noise_hz","independent_noise_hz","nuclear_decay_s_inv",
                  "pure_dephasing_s_inv","electronic_loss_s_inv","cooling_s",
                  "cooling_rate_s_inv","cooling_target_nbar"):nonnegative(k,getattr(self,k))
        for k in ("zone_a_detuning_hz","zone_b_detuning_hz","frequency_error_fraction","gate_detuning_error_hz"):
            if not math.isfinite(getattr(self,k)):raise ValueError(k+" must be finite")
        positive("actual frequency",self.actual_frequency)
        integer("trips",self.trips,0)
        probability("cooling contrast",self.cooling_contrast)
        probability("cooling loss",self.cooling_loss_probability)

    @property
    def actual_frequency(self):return self.frequency_hz*(1+self.frequency_error_fraction)

    @property
    def omega(self):return 2*math.pi*self.actual_frequency


def x_zpf(frequency_hz,mass_kg=MASS_KG):
    positive("frequency",frequency_hz);positive("mass",mass_kg)
    return math.sqrt(hbar/(2*mass_kg*2*math.pi*frequency_hz))


def heating_from_spectrum(s_e,frequency_hz):
    """One-sided E-field spectrum per angular-frequency convention:
    variance=(1/2pi)integral_0^infty S_E(omega)domega.
    Secular approximation, no micromotion sidebands.
    """
    nonnegative("spectrum",s_e);positive("frequency",frequency_hz)
    return CHARGE_C**2*s_e/(4*MASS_KG*hbar*2*math.pi*frequency_hz)


def velocity_fourier(profile,theta):
    """Integral_0^1 f'(u) exp(i theta u) du, stable at zero.
    Recurrence via polynomial endpoint derivatives for |theta|>=4;
    absolutely convergent Taylor series otherwise.
    """
    if profile not in PROFILES or not math.isfinite(theta):raise ValueError("invalid trajectory or frequency")
    p=Polynomial(PROFILES[profile])
    if abs(theta)<4:
        terms=0j
        factor=1+0j
        for k in range(60):
            moment=sum(c/(j+k+1) for j,c in enumerate(p.coef))
            terms+=factor*moment
            factor*=1j*theta/(k+1)
        return terms
    out=0j
    e=np.exp(1j*theta)
    for k in range(p.degree()+1):
        d=p.deriv(k)
        out+=(-1)**k*(d(1)*e-d(0))/(1j*theta)**(k+1)
    return complex(out)


def displacement(config,direction=1):
    """Complex final relative-well coherent amplitude from a ground state."""
    if direction not in (-1,1):raise ValueError("direction must be +/-1")
    theta=config.omega*config.shuttle_s
    return -direction*config.distance_m/(2*x_zpf(config.actual_frequency))*np.exp(-1j*theta)*velocity_fourier(config.profile,theta)


def rotate(alpha,omega,t):
    return alpha*np.exp(-1j*omega*t)


def recool(alpha,nbar,config):
    """Phase-insensitive thermal damping, independent internal penalty."""
    t=config.cooling_s
    decay=math.exp(-config.cooling_rate_s_inv*t)
    return rotate(alpha,config.omega,t)*math.sqrt(decay),config.cooling_target_nbar+(nbar-config.cooling_target_nbar)*decay


def memory_metrics(config,elapsed,phase,phase_variance,coolings):
    b=math.exp(-config.nuclear_decay_s_inv*elapsed)
    c=math.exp(-(config.nuclear_decay_s_inv/2+config.pure_dephasing_s_inv)*elapsed-phase_variance/2)*config.cooling_contrast**coolings
    survival=math.exp(-config.electronic_loss_s_inv*elapsed)*(1-config.cooling_loss_probability)**coolings
    # Traced internal channel in surviving subspace: AD plus Z dephasing.
    # c is coherence magnitude, phase rotates off-diagonal by exp(i phase).
    favg=(3+b+2*c*math.cos(phase))/6
    corrected=(3+b+2*c)/6
    return {"population_survival_factor":b,"coherence_magnitude":c,"phase_rad":phase,
            "phase_variance_rad2":phase_variance,"logical_survival":survival,
            "conditional_average_fidelity":favg,
            "conditional_phase_corrected_fidelity":corrected,
            "unconditional_average_fidelity":survival*favg,
            "unconditional_phase_corrected_fidelity":survival*corrected,
            "plus_state_fidelity":(1+c*math.cos(phase))/2,
            "plus_state_purity":(1+(1-b)**2+c*c)/2}


def internal_state(rho,metrics,phase_corrected=False):
    """Surviving-subspace channel on arbitrary 2x2 input."""
    b=metrics["population_survival_factor"];c=metrics["coherence_magnitude"]
    out=idle_channel(rho,b,c)
    if not phase_corrected:
        out[0,1]*=np.exp(1j*metrics["phase_rad"])
        out[1,0]*=np.exp(-1j*metrics["phase_rad"])
    return out


def downstream_gate(config,nbar):
    """Thermal-equivalent occupation sensitivity, not coherent-mode mapping.

    Map total occupation into EXP-022 selected two-ion mode as a proxy.
    A real single-ion displacement need not thermalize or map wholly
    into that mode; the returned gate metric is not a composed channel.
    """
    g=Gate(axial_hz=config.actual_frequency,detuning_error_hz=config.gate_detuning_error_hz)
    n=Noise(nbar=nbar,heating_quanta_s=config.heating_quanta_s)
    r=gate_metrics(g,n)
    valid=r["eta_rms"]<=.3
    return {"conditional_bell_fidelity":r["conditional_bell_fidelity"] if valid else None,
            "unconditional_bell_fidelity":r["unconditional_bell_fidelity"] if valid else None,
            "eta_rms":r["eta_rms"],"gate_time_s":r["gate_time_s"],
            "within_assumed_ld_indicator_limit":valid}


def simulate(config=Transport()):
    alpha=0j;n=config.initial_nbar;elapsed=0.;phase=0.;sum_sq=0.;coolings=0
    rows=[];kick=displacement(config)
    for i in range(config.trips):
        direction=1 if i%2==0 else -1
        alpha=rotate(alpha,config.omega,config.shuttle_s)+direction*kick
        n+=config.heating_quanta_s*config.shuttle_s
        after_shuttle=n+abs(alpha)**2
        alpha=rotate(alpha,config.omega,config.dwell_s)
        n+=config.heating_quanta_s*config.dwell_s
        before_cooling=n+abs(alpha)**2
        if config.cooling_s>0:
            alpha,n=recool(alpha,n,config);coolings+=1
        dt=config.shuttle_s+config.dwell_s+config.cooling_s
        elapsed+=dt;sum_sq+=dt*dt
        end=config.zone_b_detuning_hz if direction==1 else config.zone_a_detuning_hz
        # Symmetric trajectory: integral of linearly position-dependent
        # detuning is the mean of endpoint offsets times shuttle time.
        phase+=2*math.pi*((config.zone_a_detuning_hz+config.zone_b_detuning_hz)*config.shuttle_s/2
                          +end*(config.dwell_s+config.cooling_s))
        variance=(2*math.pi)**2*(config.common_noise_hz**2*elapsed**2+config.independent_noise_hz**2*sum_sq)
        q=memory_metrics(config,elapsed,phase,variance,coolings)
        rows.append({"trip":i+1,"direction":direction,"elapsed_s":elapsed,
                     "nbar_after_shuttle":after_shuttle,"nbar_before_cooling":before_cooling,
                     "thermal_nbar":n,"coherent_nbar":float(abs(alpha)**2),
                     "total_nbar":float(n+abs(alpha)**2),"alpha_real":float(alpha.real),"alpha_imag":float(alpha.imag),**q})
    if rows:
        last=rows[-1]
    else:
        last={"trip":0,"direction":0,"elapsed_s":0.,"nbar_after_shuttle":n,"nbar_before_cooling":n,
              "thermal_nbar":n,"coherent_nbar":0.,"total_nbar":n,"alpha_real":0.,"alpha_imag":0.,
              **memory_metrics(config,0,0,0,0)}
    # Idle benchmark uses same elapsed time and noise cadence, no transport
    # or cooling penalties. Same bath rate; same starting occupation.
    var=(2*math.pi)**2*(config.common_noise_hz**2*elapsed**2+config.independent_noise_hz**2*sum_sq)
    bench=memory_metrics(config,elapsed,2*math.pi*config.zone_a_detuning_hz*elapsed,var,0)
    bench["total_nbar"]=config.initial_nbar+config.heating_quanta_s*elapsed
    return {"config":asdict(config),"actual_frequency_hz":config.actual_frequency,
            "single_trip_excess_phonons":float(abs(kick)**2),
            "final":last,"rows":rows,"stationary_same_time":bench,
            "later_ms_thermal_equivalent_proxy":downstream_gate(config,last["total_nbar"]),
            "stationary_ms_thermal_proxy":downstream_gate(config,bench["total_nbar"])}


def run(output_dir=Path("results/EXP-037")):
    dest=Path(output_dir);dest.mkdir(parents=True,exist_ok=True)
    base=Transport();cases={}
    configs={"nominal":base,"no_recooling":replace(base,cooling_s=0.),
             "no_cooling_shifted_dwell":replace(base,cooling_s=0.,dwell_s=base.dwell_s+.25/base.frequency_hz),
             "linear":replace(base,profile="linear"),"cubic":replace(base,profile="cubic"),
             "fast":replace(base,shuttle_s=5.3e-6),"slow":replace(base,shuttle_s=100.3e-6),
             "frequency_error":replace(base,frequency_error_fraction=.01),
             "high_heating":replace(base,heating_quanta_s=1000.),
             "control_exposure":replace(base,electronic_loss_s_inv=1/ELECTRONIC_7S_LIFETIME_S),
             "repeated_100":replace(base,trips=100),
             "hot_initial":replace(base,initial_nbar=5.)}
    print("EXP-037: 229Th3+ nuclear-state-preserving QCCD shuttling")
    print(f"Mass={MASS_KG:.9e} kg; charge=3e; nuclear T1 anchor={NUCLEAR_T1_S:.3f} s")
    rows=[]
    for label,cfg in configs.items():
        x=simulate(cfg);cases[label]=x;r=x["final"]
        print(f"{label:20s} kick_n={x['single_trip_excess_phonons']:.6g} final_n={r['total_nbar']:.6g} corrected_Favg={r['unconditional_phase_corrected_fidelity']:.6f} MS_proxy={x['later_ms_thermal_equivalent_proxy']['conditional_bell_fidelity']}")
        rows.extend({"case":label,**r} for r in x["rows"])
    sweeps=[]
    for profile in PROFILES:
        for t in (5.3e-6,10.3e-6,20.3e-6,50.3e-6,100.3e-6):
            for err in (-.01,0.,.01):
                c=replace(base,profile=profile,shuttle_s=t,frequency_error_fraction=err)
                sweeps.append({"profile":profile,"shuttle_s":t,"frequency_error_fraction":err,
                               "coherent_excess_phonons":float(abs(displacement(c))**2)})
    spectrum=[{"s_e":se,"heating_quanta_s":heating_from_spectrum(se,base.actual_frequency)}
              for se in (0.,1e-15,1e-14,1e-13,1e-12)]
    summary={"species":SPECIES,"encoding":ENCODING,"mass_kg":MASS_KG,"charge_C":CHARGE_C,
             "nuclear_T1_s":NUCLEAR_T1_S,"status":"prescribed one-mode harmonic trajectory and phenomenological memory/recooling; no hardware or electrode validation",
             "cases":cases,"trajectory_sweep":sweeps,"electric_field_spectrum_sweep":spectrum}
    for file,data in (("transport_traces.csv",rows),("trajectory_sweep.csv",sweeps),("electric_field_spectrum.csv",spectrum)):
        with (dest/file).open("w",newline="",encoding="utf-8") as f:
            w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
    (dest/"transport_summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False),encoding="utf-8")
    print("Saved",dest)
    return summary


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir",type=Path,default=Path("results/EXP-037"))
    run(parser.parse_args().output_dir)
