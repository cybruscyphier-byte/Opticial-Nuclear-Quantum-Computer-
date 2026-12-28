"""EXP-038: two-ion Gaussian QCCD split/merge/reorder/junction model.
Prescribed equilibria and harmonic Coulomb Hessian, not electrode design.
"""
from __future__ import annotations
import argparse
import csv
import json
import math
from dataclasses import dataclass,asdict,replace
from pathlib import Path
import numpy as np
from scipy.constants import epsilon_0,hbar
from scipy.integrate import solve_ivp
from .exp021_sidebands import positive,nonnegative,integer
from .exp024_receiver import probability
from .exp025_teleportation import local_idle
from .exp037_transport import MASS_KG,CHARGE_C,SPECIES,ENCODING,NUCLEAR_T1_S,ELECTRONIC_7S_LIFETIME_S

COULOMB=CHARGE_C**2/(4*math.pi*epsilon_0)
BITS=np.array([[0,0],[0,1],[1,0],[1,1]])
DIFF=BITS[None,:,:]-BITS[:,None,:]
SWAP=np.eye(4)[[0,2,1,3]]
BELL=np.array([1,0,0,1])/math.sqrt(2)

@dataclass(frozen=True)
class Chain:
    axial_hz:float=1e6
    radial_hz:float=2e6
    separated_distance_m:float=25e-6
    junction_distance_m:float=200e-6
    junction_bow_m:float=50e-6
    junction_tilt_rad:float=.3
    split_s:float=30e-6
    junction_s:float=50e-6
    reorder_s:float=40e-6
    frequency_dip:float=.15
    cycles:int=1
    initial_nbar:float=.05
    heating_quanta_s:float=10.
    cooling_s:float=.001
    cooling_rate_s_inv:float=2000.
    cooling_target_nbar:float=.05
    cooling_contrast:float=.999
    cooling_loss_probability:float=.001
    gradient_x_hz_per_m:float=2e5
    gradient_y_hz_per_m:float=1e5
    common_noise_hz:float=10.
    independent_noise_hz:float=10.
    nuclear_decay_s_inv:float=1/NUCLEAR_T1_S
    pure_dephasing_s_inv:float=.1
    electronic_loss_s_inv:float=0.
    rtol:float=2e-8
    def __post_init__(self):
        for k in ("axial_hz","radial_hz","separated_distance_m","split_s","junction_s","reorder_s","rtol"):
            positive(k,getattr(self,k))
        if self.radial_hz<=self.axial_hz:raise ValueError("radial confinement must exceed axial confinement")
        if self.separated_distance_m<=self.initial_spacing:raise ValueError("split spacing must exceed chain spacing")
        for k in ("junction_distance_m","junction_bow_m","initial_nbar","heating_quanta_s","cooling_s",
                  "cooling_rate_s_inv","cooling_target_nbar","common_noise_hz","independent_noise_hz",
                  "nuclear_decay_s_inv","pure_dephasing_s_inv","electronic_loss_s_inv"):
            nonnegative(k,getattr(self,k))
        for k in ("junction_tilt_rad","gradient_x_hz_per_m","gradient_y_hz_per_m"):
            if not math.isfinite(getattr(self,k)):raise ValueError("nonfinite geometry or gradient")
        probability("frequency dip",self.frequency_dip)
        if self.frequency_dip==1:raise ValueError("zero confinement")
        probability("cooling contrast",self.cooling_contrast);probability("cooling loss",self.cooling_loss_probability)
        integer("cycles",self.cycles,0)
    @property
    def omega(self):return 2*math.pi*self.axial_hz
    @property
    def length(self):return math.sqrt(hbar/(MASS_KG*self.omega))
    @property
    def initial_spacing(self):return (2*COULOMB/(MASS_KG*self.omega**2))**(1/3)

@dataclass(frozen=True)
class Stage:
    name:str
    duration_s:float
    center_start_m:float
    center_end_m:float
    spacing_start_m:float
    spacing_end_m:float
    angle_start:float
    angle_end:float
    bow_m:float=0.
    tilt_rad:float=0.
    dip:float=0.


def smooth(u):
    return u**3*(10+u*(-15+6*u)),30*u*u*(1-u)**2


def schedule(c=Chain()):
    d=c.initial_spacing;D=c.separated_distance_m
    out=[]
    for k in range(c.cycles):
        x0=c.junction_distance_m*(k%2);x1=c.junction_distance_m*((k+1)%2)
        a=k*math.pi
        out.extend((Stage("split",c.split_s,x0,x0,d,D,a,a,dip=c.frequency_dip),
                    Stage("junction",c.junction_s,x0,x1,D,D,a,a,c.junction_bow_m,c.junction_tilt_rad,c.frequency_dip),
                    Stage("reorder",c.reorder_s,x1,x1,D,D,a,a+math.pi,dip=c.frequency_dip),
                    Stage("merge",c.split_s,x1,x1,D,d,a+math.pi,a+math.pi,dip=c.frequency_dip)))
    return out


def geometry(stage,u):
    """Prescribed center, separation, orientation and u derivatives."""
    s,v=smooth(u)
    b=math.sin(math.pi*s)**2;db=math.pi*math.sin(2*math.pi*s)*v
    center=np.array([stage.center_start_m+(stage.center_end_m-stage.center_start_m)*s,stage.bow_m*b])
    dc=np.array([(stage.center_end_m-stage.center_start_m)*v,stage.bow_m*db])
    d=stage.spacing_start_m+(stage.spacing_end_m-stage.spacing_start_m)*s
    dd=(stage.spacing_end_m-stage.spacing_start_m)*v
    a=stage.angle_start+(stage.angle_end-stage.angle_start)*s+stage.tilt_rad*b
    da=(stage.angle_end-stage.angle_start)*v+stage.tilt_rad*db
    axis=np.array([math.cos(a),math.sin(a)])
    perpendicular=np.array([-axis[1],axis[0]])
    rel=d*axis;dr=dd*axis+d*da*perpendicular
    root=math.sqrt(2)
    eq=np.r_[root*center,rel/root]
    deq=np.r_[root*dc,dr/root]
    positions=np.stack((center-rel/2,center+rel/2))
    return eq,deq,positions,axis,d,b


def stiffness(config,axis,d,b,dip):
    """Mass-normalized quadratic Hessian in lab COM/relative coordinates."""
    R=np.column_stack((axis,[-axis[1],axis[0]]))
    f=1-dip*b
    ext=R@np.diag([(config.omega*f)**2,(2*math.pi*config.radial_hz*f)**2])@R.T
    rel=ext+2*COULOMB/(MASS_KG*d**3)*(3*np.outer(axis,axis)-np.eye(2))
    k=np.zeros((4,4));k[:2,:2]=ext;k[2:,2:]=rel
    return k


def modes(c,stage,u):
    _,_,_,axis,d,b=geometry(stage,u)
    eig,O=np.linalg.eigh(stiffness(c,axis,d,b,stage.dip))
    if min(eig)<=0:raise ValueError("unstable prescribed harmonic confinement")
    return np.sqrt(eig),O


def mode_transform(c,w,O):
    """Reference q,p -> dimensionless instantaneous normal quadratures."""
    T=np.zeros((8,8))
    T[:4,:4]=np.diag(np.sqrt(w/c.omega))@O.T
    T[4:,4:]=np.diag(np.sqrt(c.omega/w))@O.T
    return T


def initial_motion(c):
    st=Stage("initial",c.split_s,0,0,c.initial_spacing,c.initial_spacing,0,0)
    w,O=modes(c,st,0);inv=np.linalg.inv(mode_transform(c,w,O))
    return np.zeros(8),(c.initial_nbar+.5)*inv@inv.T


def occupation(c,stage,u,mean,cov):
    w,O=modes(c,stage,u);T=mode_transform(c,w,O)
    m=T@mean;V=T@cov@T.T
    n=(np.diag(V)[:4]+np.diag(V)[4:]+m[:4]**2+m[4:]**2-1)/2
    if min(n)<-1e-3:raise RuntimeError("numerically negative occupation")
    return w/(2*math.pi),np.maximum(n,0),m,V


def evolve_stage(c,stage,mean,cov):
    """Gaussian ODE in moving equilibrium coordinates; lab momentum.
    Isotropic reference-quadrature diffusion is a heating proxy, not
    a fixed instantaneous-mode rate. No time-dependent basis jumps.
    """
    t=stage.duration_s
    for u in np.linspace(0,1,33):modes(c,stage,float(u))
    def derivative(u,y):
        _,v,_,axis,d,b=geometry(stage,u)
        k=stiffness(c,axis,d,b,stage.dip)
        A=np.zeros((8,8))
        A[:4,4:]=np.eye(4)*c.omega
        A[4:,:4]=-k/c.omega
        m=y[:8];V=y[8:].reshape(8,8)
        dm=t*A@m;dm[:4]-=v/c.length
        dV=t*(A@V+V@A.T+c.heating_quanta_s*np.eye(8))
        return np.r_[dm,dV.ravel()]
    sol=solve_ivp(derivative,(0,1),np.r_[mean,cov.ravel()],rtol=c.rtol,atol=c.rtol*.01,method="DOP853")
    if not sol.success:raise RuntimeError(sol.message)
    m=sol.y[:8,-1];V=sol.y[8:,-1].reshape(8,8);V=(V+V.T)/2
    return m,V


def recool(c,stage,mean,cov):
    w,O=modes(c,stage,1)
    T=mode_transform(c,w,O);Ti=np.linalg.inv(T)
    m=T@mean;V=T@cov@T.T
    ca=np.diag(np.cos(w*c.cooling_s));sa=np.diag(np.sin(w*c.cooling_s))
    R=np.block([[ca,sa],[-sa,ca]])
    decay=math.exp(-c.cooling_rate_s_inv*c.cooling_s)
    return Ti@(math.sqrt(decay)*R@m),Ti@(decay*R@V@R.T+(1-decay)*(c.cooling_target_nbar+.5)*np.eye(8))@Ti.T


def phase_increment(c,stage):
    # Deterministic gradient integral over each prescribed ion path.
    nodes,weights=np.polynomial.legendre.leggauss(16)
    grad=np.array([c.gradient_x_hz_per_m,c.gradient_y_hz_per_m])
    integral=sum(w*(geometry(stage,(u+1)/2)[2]@grad) for u,w in zip(nodes,weights))/2
    return 2*math.pi*(stage.duration_s*integral+c.cooling_s*(geometry(stage,1)[2]@grad))


def internal_channel(rho,c,elapsed,phase,sum_sq,coolings,correct_phase=False):
    b=math.exp(-c.nuclear_decay_s_inv*elapsed)
    coh=math.exp(-(c.nuclear_decay_s_inv/2+c.pure_dephasing_s_inv)*elapsed)*c.cooling_contrast**coolings
    r=local_idle(local_idle(rho,b,coh,0),b,coh,1)
    variance=(2*math.pi)**2*(c.common_noise_hz**2*elapsed**2*DIFF.sum(axis=2)**2+
                               c.independent_noise_hz**2*sum_sq*np.sum(DIFF**2,axis=2))
    angle=0 if correct_phase else DIFF@phase
    return r*np.exp(1j*angle-variance/2)


def internal_metrics(c,elapsed,phase,sum_sq,coolings,reversed_slots):
    surv=math.exp(-2*c.electronic_loss_s_inv*elapsed)*(1-c.cooling_loss_probability)**(2*coolings)
    def fe(correct):
        z=0.
        for i in range(4):
            for j in range(4):
                r=np.zeros((4,4),complex);r[i,j]=1
                z+=internal_channel(r,c,elapsed,phase,sum_sq,coolings,correct)[i,j].real
        return (1+4*z/16)/5
    raw=fe(False);corr=fe(True)
    rho=internal_channel(np.outer(BELL,BELL),c,elapsed,phase,sum_sq,coolings,True)
    bell=float(np.vdot(BELL,rho@BELL).real)
    r=np.zeros((4,4));r[1,1]=1
    r=internal_channel(r,c,elapsed,phase,sum_sq,coolings,True)
    # Logical identity follows physical ion labels. Spatial slots reverse.
    slot_rho=SWAP@r@SWAP if reversed_slots else r
    tracked=SWAP@slot_rho@SWAP if reversed_slots else slot_rho
    return {"logical_survival":surv,"conditional_average_fidelity":raw,
            "conditional_phase_corrected_average_fidelity":corr,
            "unconditional_phase_corrected_average_fidelity":surv*corr,
            "conditional_bell_fidelity_corrected":bell,
            "unconditional_bell_fidelity_corrected":surv*bell,
            "logical_01_fidelity_tracked":float(tracked[1,1].real),
            "logical_01_fidelity_untracked_slots":float(slot_rho[1,1].real),
            "ion_order_reversed":bool(reversed_slots)}


def simulate(c=Chain()):
    mean,cov=initial_motion(c);phase=np.zeros(2);elapsed=sum_sq=0.;coolings=0
    rows=[];stages=schedule(c)
    for i,stage in enumerate(stages):
        mean,cov=evolve_stage(c,stage,mean,cov)
        w,n,_,_=occupation(c,stage,1,mean,cov)
        relative_rms = math.sqrt(2)*c.length*math.sqrt(np.dot(mean[2:4],mean[2:4])+np.trace(cov[2:4,2:4]))/stage.spacing_end_m
        if c.cooling_s>0:
            mean,cov=recool(c,stage,mean,cov);coolings+=1
        _,n_after,_,_=occupation(c,stage,1,mean,cov)
        dt=stage.duration_s+c.cooling_s;elapsed+=dt;sum_sq+=dt**2
        phase+=phase_increment(c,stage)
        reversed_slots=math.cos(stage.angle_end)<0
        ax=internal_metrics(c,elapsed,phase,sum_sq,coolings,reversed_slots)
        rows.append({"stage":stage.name,"index":i+1,"elapsed_s":elapsed,
                     "spacing_m":stage.spacing_end_m,"angle_rad":stage.angle_end,
                     "relative_rms_over_spacing_before_cooling":relative_rms,
                     "endpoint_linearization_indicator_ok":bool(relative_rms<.1),
                     "mode_frequencies_hz":w.tolist(),"mode_nbar_before_cooling":n.tolist(),
                     "mode_nbar_after_cooling":n_after.tolist(),"total_nbar_before_cooling":float(n.sum()),
                     "total_nbar_after_cooling":float(n_after.sum()),
                     "phase_rad":phase.tolist(),**ax})
    if rows:final=rows[-1]
    else:
        final={"index":0,"elapsed_s":0.,"total_nbar_after_cooling":4*c.initial_nbar,
               **internal_metrics(c,0,phase,0,0,False)}
    stationary=internal_metrics(c,elapsed,np.zeros(2),sum_sq,0,False)
    return {"config":asdict(c),"initial_spacing_m":c.initial_spacing,
            "rows":rows,"final":final,"stationary_same_time_phase_corrected":stationary}


def run(output_dir=Path("results/EXP-038")):
    dest=Path(output_dir);dest.mkdir(parents=True,exist_ok=True)
    base=Chain();cases={};rows=[]
    configs={"nominal":base,"straight_junction":replace(base,junction_bow_m=0,junction_tilt_rad=0),
             "no_recooling":replace(base,cooling_s=0),
             "slow_operations":replace(base,split_s=base.split_s*2,junction_s=base.junction_s*2,reorder_s=base.reorder_s*2),
             "deep_dip":replace(base,frequency_dip=.35),
             "high_heating":replace(base,heating_quanta_s=1000.),
             "repeated_2":replace(base,cycles=2),
             "control_exposure":replace(base,electronic_loss_s_inv=1/ELECTRONIC_7S_LIFETIME_S)}
    print("EXP-038: 229Th3+ QCCD split, junction, reorder and merge")
    print(f"Initial Coulomb equilibrium spacing: {base.initial_spacing*1e6:.5f} um")
    for name,c in configs.items():
        x=simulate(c);cases[name]=x;r=x["final"]
        print(f"{name:20s} final_n={r['total_nbar_after_cooling']:.6g} corrected_Favg={r['unconditional_phase_corrected_average_fidelity']:.6f} tracked_01={r['logical_01_fidelity_tracked']:.6f} slot_reversed={r['ion_order_reversed']}")
        rows.extend({"case":name,**r} for r in x["rows"])
    summary={"species":SPECIES,"encoding":ENCODING,"mass_kg":MASS_KG,"charge_C":CHARGE_C,
             "nuclear_T1_s":NUCLEAR_T1_S,"status":"prescribed planar equilibrium and linearized four-mode Gaussian model; hypothetical simultaneous storage and recooling; no validated junction hardware",
             "cases":cases}
    (dest/"chain_junction_summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False),encoding="utf-8")
    with (dest/"chain_stage_traces.csv").open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    print("Saved",dest)
    return summary


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir",type=Path,default=Path("results/EXP-038"))
    run(parser.parse_args().output_dir)
