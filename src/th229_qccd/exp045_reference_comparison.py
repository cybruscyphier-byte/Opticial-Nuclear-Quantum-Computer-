"""EXP-045: matched-protocol sensitivity comparison, 229Th3+ vs 40Ca+."""
from __future__ import annotations
import argparse,csv,json,math
from dataclasses import dataclass,asdict,replace
from pathlib import Path
import numpy as np
from scipy.constants import hbar,elementary_charge,atomic_mass,c
from .exp018_coherence import Idle,FrequencyNoise,coherence_time,filter_variance,envelope,NUCLEAR_T1_S
from .exp022_entanglement import I,X,Y,Z,HAD,TARGET,phase_space
from .exp037_transport import velocity_fourier,x_zpf
from .exp039_advanced_rb import (S,GATES,group,key,superop,unitary,local_pair_channel,
    compile_channels,direct_metrics,sequences,fit_decay)
from .exp021_sidebands import MASS_KG

TH_SOURCE="https://www.nature.com/articles/s41586-024-07296-1"
CA_SOURCE="https://arxiv.org/abs/physics/0002026"
LENGTHS=(0,1,2,4,8,16,32)

def valid(name,v,minimum=0,strict=False):
    if not math.isfinite(v) or v<minimum or (strict and v==minimum):
        raise ValueError(name+" invalid")

def probability(name,v):
    valid(name,v)
    if v>1:raise ValueError(name+" above one")

@dataclass(frozen=True)
class Ion:
    name:str
    encoding:str
    mass_kg:float
    charge_e:int
    wavelength_nm:float
    t1_s:float
    t1_low_s:float
    t1_high_s:float
    pi_s:float
    idle_loss_s:float
    driven_loss_s:float
    ms_loss_s:float
    source:str
    def __post_init__(self):
        for k in ("mass_kg","charge_e","wavelength_nm","t1_s","t1_low_s","t1_high_s","pi_s"):
            valid(k,getattr(self,k),strict=True)
        for k in ("idle_loss_s","driven_loss_s","ms_loss_s"):valid(k,getattr(self,k))
        if not self.t1_low_s<=self.t1_s<=self.t1_high_s:raise ValueError("invalid lifetime bounds")
    @property
    def frequency_hz(self):return c/(self.wavelength_nm*1e-9)

TH=Ion("229Th3+","nuclear ground/isomer, active 7S control manifold",MASS_KG,3,
       148.382183,NUCLEAR_T1_S,1100/math.log(2),2000/math.log(2),.004,
       1/.6,1/.6-math.log(.98)/.004,1/.6+10.10,TH_SOURCE)
CA=Ion("40Ca+","electronic optical S1/2-D5/2",40*atomic_mass,1,
       729.,1.168,1.161,1.175,20e-6,0.,0.,0.,CA_SOURCE)

@dataclass(frozen=True)
class Environment:
    trap_hz:float=1e6
    heating_th_quanta_s:float=10.
    nbar:float=.05
    slow_frequency_hz:float=1.
    ou_frequency_hz:float=.6
    ou_tau_s:float=.2
    pure_dephasing_s:float=.1
    frequency_policy:str="equal_hz"
    angle_error_fraction:float=.01
    ms_detuning_hz:float=1.
    transport_distance_m:float=200e-6
    shuttle_s:float=20.3e-6
    dwell_s:float=.0001
    cooling_s:float=.001
    cooling_rate_s:float=2000.
    cooling_target_nbar:float=.05
    transport_phase_hz:float=100.
    cooling_contrast:float=.999
    cooling_loss:float=.001
    prep_flip:float=.005
    readout_flip:float=.01
    def __post_init__(self):
        for k in ("trap_hz","ou_tau_s","shuttle_s"):valid(k,getattr(self,k),strict=True)
        for k in ("heating_th_quanta_s","nbar","slow_frequency_hz","ou_frequency_hz","pure_dephasing_s",
                  "transport_distance_m","dwell_s","cooling_s","cooling_rate_s","cooling_target_nbar"):
            valid(k,getattr(self,k))
        for k in ("angle_error_fraction","ms_detuning_hz","transport_phase_hz"):
            if not math.isfinite(getattr(self,k)):raise ValueError(k+" invalid")
        for k in ("cooling_contrast","cooling_loss","prep_flip","readout_flip"):probability(k,getattr(self,k))
        if self.frequency_policy not in ("equal_hz","equal_fractional"):raise ValueError("unknown frequency policy")

def frequency_noises(ion,e):
    scale=1. if e.frequency_policy=="equal_hz" else ion.frequency_hz/TH.frequency_hz
    return (FrequencyNoise("common static frequency RMS",e.slow_frequency_hz*scale),
            FrequencyNoise("common OU frequency RMS",e.ou_frequency_hz*scale,e.ou_tau_s))

def heating_spectrum(e):
    return 4*MASS_KG*hbar*2*math.pi*e.trap_hz*e.heating_th_quanta_s/(3*elementary_charge)**2

def heating(ion,e):
    return (ion.charge_e*elementary_charge)**2*heating_spectrum(e)/(4*ion.mass_kg*hbar*2*math.pi*e.trap_hz)

def eta_com(ion,e):
    return 2*math.pi/(ion.wavelength_nm*1e-9)*x_zpf(e.trap_hz,ion.mass_kg)/math.sqrt(2)

def idle_model(ion,e):
    return Idle(nuclear_decay_s=1/ion.t1_s,electronic_loss_s=ion.idle_loss_s,pure_dephasing_s=e.pure_dephasing_s)

def coherence(ion,e):
    p=idle_model(ion,e);ns=frequency_noises(ion,e)
    d={"T1_s":ion.t1_s,"T1_reported_low_s":ion.t1_low_s,"T1_reported_high_s":ion.t1_high_s,
       "intrinsic_relaxation_only_T2_limit_s":2*ion.t1_s,
       "active_population_1e_s":1/(1/ion.t1_s+ion.idle_loss_s)}
    for echo,label in ((False,"ramsey"),(True,"echo")):
        d[label+"_1e_s"]=coherence_time(p,ns,echo)
        d[label+"_conditional_1e_s"]=coherence_time(p,ns,echo,True)
    return d

def local_noise(ion,e,t,loss=None,phase=0.,contrast=1.,extra_survival=1.):
    """Logical trace-nonincreasing amplitude damping and Gaussian dephasing."""
    valid("time",t);b=math.exp(-t/ion.t1_s)
    q=math.exp(-t/(2*ion.t1_s)-e.pure_dephasing_s*t-filter_variance(t,frequency_noises(ion,e))/2)
    q=q*contrast*np.exp(-1j*phase)
    surv=extra_survival*math.exp(-t*(ion.idle_loss_s if loss is None else loss))
    def fn(r):
        return surv*np.array([[r[0,0]+(1-b)*r[1,1],q*r[0,1]],
                              [q.conjugate()*r[1,0],b*r[1,1]]],complex)
    return superop(fn,2)

def avg_metrics(target,channel):
    r=direct_metrics(np.array([target]),np.array([channel]))
    return {"unconditional_fidelity":r["mean_unconditional_fidelity"],
            "survival":r["mean_survival"],"conditional_fidelity":r["survival_weighted_conditional_fidelity"]}

def rot(axis,angle):
    return math.cos(angle/2)*I-1j*math.sin(angle/2)*axis

def single_channels(ion,e,pi_s):
    valid("pi_s",pi_s,strict=True)
    # Fractional pulse-area error; slow frequency noise approximated after drive.
    x=rot(X,math.pi*(1+e.angle_error_fraction))
    h=rot(Y,math.pi/2*(1+e.angle_error_fraction))@Z
    return (local_noise(ion,e,pi_s,ion.driven_loss_s)@unitary(x),
            local_noise(ion,e,pi_s/2,ion.driven_loss_s)@unitary(h))

def ms_channel(ion,e,pi_s):
    valid("pi_s",pi_s,strict=True)
    eta=eta_com(ion,e);g=eta*math.pi/pi_s/2
    delta0=4*g;t=2*math.pi/delta0
    a,ph,integ=phase_space(t,delta0+2*math.pi*e.ms_detuning_hz)
    force=np.array([2,0,0,-2])*g*(1+e.angle_error_fraction)
    diff=force[:,None]-force[None,:]
    mult=np.exp(1j*ph*(force[:,None]**2-force[None,:]**2)
                -((e.nbar+.5)*abs(a)**2+heating(ion,e)*integ)*diff**2)
    basis=np.kron(HAD,HAD)
    m=superop(lambda r:basis@(mult*(basis.conj().T@r@basis))@basis.conj().T)
    n=local_noise(ion,e,t,ion.ms_loss_s)
    out=local_pair_channel(n,n)@m
    return out,t,{"eta_com":eta,"eta_rms_initial":eta*math.sqrt(2*e.nbar+1),
        "eta_rms_heated":eta*math.sqrt(2*(e.nbar+heating(ion,e)*t)+1),
        "nominal_detuning_hz":delta0/(2*math.pi),"nbar_after_diffusion":e.nbar+heating(ion,e)*t,
        "eta_rms_below_0p3":bool(eta*math.sqrt(2*(e.nbar+heating(ion,e)*t)+1)<.3)}

def transport(ion,e):
    omega=2*math.pi*e.trap_hz
    alpha=-e.transport_distance_m/(2*x_zpf(e.trap_hz,ion.mass_kg))*np.exp(-1j*omega*e.shuttle_s)*velocity_fourier("quintic",omega*e.shuttle_s)
    ncoh=abs(alpha)**2;nheat=heating(ion,e)
    before=e.nbar+nheat*(e.shuttle_s+e.dwell_s)+ncoh
    r=e.cooling_rate_s
    if r:
        equilibrium=e.cooling_target_nbar+nheat/r
        after=equilibrium+(before-equilibrium)*math.exp(-r*e.cooling_s)
    else:after=before+nheat*e.cooling_s
    t=e.shuttle_s+e.dwell_s+e.cooling_s
    phase=2*math.pi*e.transport_phase_hz*(e.dwell_s+e.cooling_s)
    contrast=e.cooling_contrast if e.cooling_s else 1.
    survive=1-e.cooling_loss if e.cooling_s else 1.
    ch=local_noise(ion,e,t,phase=phase,contrast=contrast,extra_survival=survive)
    corrected=local_noise(ion,e,t,contrast=contrast,extra_survival=survive)
    return ch,t,{"shuttle_s":e.shuttle_s,"total_overhead_s":t,"motion_excess":ncoh,
        "nbar_before_recooling":before,"nbar_after_recooling":after,
        "uncorrected":avg_metrics(I,ch),"phase_corrected":avg_metrics(I,corrected)}

def profile(ion,e,pi_s):
    xc,hc=single_channels(ion,e,pi_s)
    ms,t,details=ms_channel(ion,e,pi_s)
    tc,tt,transport_details=transport(ion,e)
    bell=TARGET[:,0];rho=(ms@np.diag([1,0,0,0]).ravel()).reshape(4,4)
    bf=float(np.vdot(bell,rho@bell).real);bs=float(np.trace(rho).real)
    return {"ion":ion.name,"encoding":ion.encoding,"transition_frequency_hz":ion.frequency_hz,
            **coherence(ion,e),"pi_s":pi_s,"ms_s":t,"heating_quanta_s":heating(ion,e),
            "same_field_spectrum":heating_spectrum(e),"X":avg_metrics(X,xc),
            "H":avg_metrics(HAD,hc),"MS":avg_metrics(TARGET,ms),
            "bell_unconditional_fidelity":bf,"bell_conditional_fidelity":bf/bs if bs else None,
            "bell_fidelity_weighted_attempt_rate_hz":bf/t,"motion":details,"transport":transport_details,
            "prep_error":e.prep_flip,"measurement_error":e.readout_flip,
            "spam_identity_error":e.prep_flip+e.readout_flip-2*e.prep_flip*e.readout_flip,
            "logical_error_rate":None}

def primitives(ion,e,pi_s,dim):
    _,h=single_channels(ion,e,pi_s)
    if dim==2:return [h,unitary(S)],[pi_s/2,0.]
    # Second ion idles during addressed H; both see identical independent noise.
    spectator=local_noise(ion,e,pi_s/2)
    ms,t,_=ms_channel(ion,e,pi_s)
    return [local_pair_channel(h,spectator),local_pair_channel(spectator,h),
            unitary(GATES[2]),unitary(GATES[3]),ms],[pi_s/2,pi_s/2,0.,0.,t]

def rb_compare(ion,e,pi_s,us,parents,lookup,seq,after_transport=False):
    dim=us.shape[1];n=int(round(math.log2(dim)))
    prim,times=primitives(ion,e,pi_s,dim);ch,durations,_=compile_channels(parents,prim,times)
    p=e.prep_flip;initial=np.diag([1-p,p]);w=np.array([1-e.readout_flip,e.readout_flip])
    if dim==4:initial=np.kron(initial,initial);w=np.kron(w,w)
    tc,tt,_=transport(ion,e)
    if dim==4:tc=local_pair_channel(tc,tc)
    rows=[]
    for m,index in seq.items():
        values=[]
        for ids in index:
            prod=np.eye(dim,dtype=complex);v=initial.ravel();elapsed=0.
            for j,k in enumerate(ids):
                if after_transport and j==len(ids)//2:v=tc@v;elapsed+=tt
                v=ch[k]@v;prod=us[k]@prod;elapsed+=durations[k]
            if after_transport and not len(ids):v=tc@v;elapsed+=tt
            inverse=lookup[key(prod.conj().T)]
            r=(ch[inverse]@v).reshape(dim,dim);elapsed+=durations[inverse]
            d=r.diagonal().real
            values.append([d[0],d.sum(),float(w@d),elapsed])
        arr=np.array(values);means=arr.mean(axis=0);sems=arr.std(axis=0,ddof=1)/math.sqrt(len(arr))
        row={"m":m,"n_sequences":len(arr)}
        for i,k in enumerate(("true_zero","survival","reported_zero","duration_s")):row[k]=float(means[i]);row[k+"_sem"]=float(sems[i])
        row["conditional_zero"]=float(means[0]/means[1]) if means[1]>1e-15 else None
        rows.append(row)
    f=fit_decay([r["m"] for r in rows],[r["conditional_zero"] for r in rows]) if all(r["conditional_zero"] is not None for r in rows) else None
    return {"rows":rows,"conditional_fit":f,"conditional_rb_error_proxy":(dim-1)/dim*(1-f["p"]) if f and f["p"] is not None else None,
            "direct_clifford_metrics":direct_metrics(us,ch),"mean_clifford_duration_s":float(durations.mean())}

def run(output_dir=Path("results/EXP-045"),samples=32,seed=229):
    if isinstance(samples,bool) or not isinstance(samples,int) or samples<2:raise ValueError("samples must be integer >=2")
    if isinstance(seed,bool) or not isinstance(seed,int) or seed<0:raise ValueError("seed must be nonnegative integer")
    dest=Path(output_dir);dest.mkdir(parents=True,exist_ok=True)
    e=Environment();cases={}
    for name,env,matched in (
        ("equal_carrier_duration",e,True),("illustrative_native_speed",e,False),
        ("equal_fractional_frequency_noise",replace(e,frequency_policy="equal_fractional"),False),
        ("low_noise",replace(e,heating_th_quanta_s=1.,slow_frequency_hz=.1,ou_frequency_hz=.06,pure_dephasing_s=.01,angle_error_fraction=.001,ms_detuning_hz=.1),False),
        ("stress",replace(e,heating_th_quanta_s=100.,slow_frequency_hz=10.,ou_frequency_hz=6.,pure_dephasing_s=1.,angle_error_fraction=.03,ms_detuning_hz=5.),False)):
        cases[name]={"environment":asdict(env),"profiles":{ion.name:profile(ion,env,TH.pi_s if matched else ion.pi_s) for ion in (TH,CA)}}
    # Storage-only comparison; no implication of a storage-manifold drive or cooling access.
    storage=coherence(replace(TH,idle_loss_s=0.),e)
    rb={};rbrows=[]
    for dim,generators in ((2,(HAD,S)),(4,GATES)):
        us,parents,lookup=group(generators);seq=sequences(LENGTHS,samples,seed+dim,len(us))
        for mode in ("equal_carrier_duration","illustrative_native_speed"):
            for ion in (TH,CA):
                pi=TH.pi_s if mode=="equal_carrier_duration" else ion.pi_s
                for after in (False,True):
                    name=f"{dim}d_{mode}_{ion.name}_{'transport' if after else 'stationary'}"
                    result=rb_compare(ion,e,pi,us,parents,lookup,seq,after)
                    rb[name]=result
                    rbrows.extend([dict(case=name,**r) for r in result["rows"]])
    lifetime_sweep={ion.name:[coherence(replace(ion,t1_s=t),e) for t in (ion.t1_low_s,ion.t1_s,ion.t1_high_s)] for ion in (TH,CA)}
    summary={"status":"matched-protocol theoretical sensitivity; no hardware superiority claim",
             "ions":[asdict(TH),asdict(CA)],"cases":cases,"hypothetical_th_storage_idle_only":storage,
             "lifetime_bounds_sweep":lifetime_sweep,"rb":rb,"seed":seed,"samples_per_length":samples,
             "unavailable":["matched experimental T2, gate, SPAM, heating and transport data","calibrated species field susceptibility and control powers","logical error comparison (EXP-047 follow-up)"]}
    (dest/"reference_comparison_summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False),encoding="utf-8")
    rows=[]
    for case,data in cases.items():
        for ion,p in data["profiles"].items():
            rows.append({"case":case,"ion":ion,"T1_s":p["T1_s"],"active_ramsey_s":p["ramsey_1e_s"],
                "active_echo_s":p["echo_1e_s"],"X_Favg":p["X"]["unconditional_fidelity"],"MS_Favg":p["MS"]["unconditional_fidelity"],
                "MS_survival":p["MS"]["survival"],"pi_s":p["pi_s"],"MS_s":p["ms_s"],
                "heating_quanta_s":p["heating_quanta_s"],"transport_fidelity":p["transport"]["phase_corrected"]["unconditional_fidelity"],
                "transport_overhead_s":p["transport"]["total_overhead_s"],"spam_identity_error":p["spam_identity_error"]})
    for filename,data in (("comparison_metrics.csv",rows),("matched_rb.csv",rbrows)):
        with (dest/filename).open("w",newline="",encoding="utf-8") as f:
            w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
    print("EXP-045: 229Th3+ nuclear qubit vs 40Ca+ optical reference")
    print("Measured lifetime anchors; all other performance values are model sensitivities.")
    for row in rows:
        print(f"{row['case']:35s} {row['ion']:8s} T1={row['T1_s']:.3f}s  Ramsey={row['active_ramsey_s']:.4g}s  X={row['X_Favg']:.6f}  MS={row['MS_Favg']:.6f}  MS survival={row['MS_survival']:.6f}  heating={row['heating_quanta_s']:.4f}/s")
    print(f"Hypothetical Th storage Ramsey={storage['ramsey_1e_s']:.6g}s; no storage gate assumed.")
    print("RB: exact simulated sequence means, compiled inverses, SPAM, leakage and transport; see matched_rb.csv.")
    print("No experimental gate superiority or logical error rate established.")
    return summary

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir",type=Path,default=Path("results/EXP-045"))
    parser.add_argument("--samples",type=int,default=32)
    parser.add_argument("--seed",type=int,default=229)
    args=parser.parse_args();run(args.output_dir,args.samples,args.seed)
