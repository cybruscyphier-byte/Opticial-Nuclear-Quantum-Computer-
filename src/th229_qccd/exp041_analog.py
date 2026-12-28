"""EXP-041: 229Th3+ analogue spin Hamiltonian and EPC interruption test."""
from __future__ import annotations
import argparse,csv,json,math
from dataclasses import dataclass,asdict,replace
from pathlib import Path
import numpy as np
from scipy.constants import hbar,epsilon_0,elementary_charge
from scipy.optimize import root
from scipy.sparse import csr_matrix,kron,eye
from scipy.sparse.linalg import expm_multiply
from .exp021_sidebands import Mode,eta,MASS_KG,NOMINAL_PI_S,integer,positive,nonnegative,thermal_weights
from .exp022_entanglement import X,Y,Z,I,Noise as MSNoise
from .exp018_coherence import NUCLEAR_T1_S
from .exp038_chain_junction import SPECIES,ENCODING,CHARGE_C
from .exp026_resource_bank import Bank,ResourceModel
from .exp025_teleportation import Protocol,Memory

LOWER=np.array([[0,1],[0,0]],complex)
PAULIS=(I,X,Z,X@Z)

@dataclass(frozen=True)
class Analog:
    ions:int=4
    trap_hz:float=1e6
    carrier_pi_s:float=NOMINAL_PI_S
    beam_angle_deg:float=0.
    mode_angle_deg:float=0.
    detuning_hz:float=200.
    field_hz:float=2.
    duration_s:float=.12
    segments:int=3
    points_per_segment:int=8
    nbar:float=.05
    heating_quanta_s:float=10.
    nuclear_decay_s_inv:float=1/NUCLEAR_T1_S
    dephasing_s_inv:float=.1
    electronic_loss_s_inv:float=MSNoise().electronic_loss_s
    scattering_loss_s_inv:float=MSNoise().scattering_loss_s
    idle_electronic_loss_s_inv:float=0.
    handoff:str="none" # none, ideal, pause, physical
    commit_s:float=.01
    resource_age_slots:int=0
    coupling_drift_fraction:float=0.
    field_drift_hz:float=0.
    def __post_init__(self):
        integer("ions",self.ions,2)
        if self.ions>6:raise ValueError("dense spin simulation limited to six ions")
        for k in ("trap_hz","carrier_pi_s","duration_s"):positive(k,getattr(self,k))
        for k in ("nbar","heating_quanta_s","nuclear_decay_s_inv","dephasing_s_inv",
                  "electronic_loss_s_inv","scattering_loss_s_inv","idle_electronic_loss_s_inv","commit_s"):
            nonnegative(k,getattr(self,k))
        integer("segments",self.segments,1);integer("points",self.points_per_segment,2)
        integer("resource age",self.resource_age_slots)
        for k in ("detuning_hz","field_hz","coupling_drift_fraction","field_drift_hz"):
            if not math.isfinite(getattr(self,k)):raise ValueError(k+" must be finite")
        if self.detuning_hz==0:raise ValueError("COM resonance is outside elimination model")
        if self.coupling_drift_fraction<=-1:raise ValueError("coupling scale must remain positive")
        if self.handoff not in ("none","ideal","pause","physical"):raise ValueError("unknown handoff")
        Mode(frequency_hz=self.trap_hz,beam_angle_deg=self.beam_angle_deg,mode_angle_deg=self.mode_angle_deg)

def equilibrium(n):
    """Dimensionless axial equilibrium of equal ions in harmonic well."""
    integer("n",n,2)
    def force(x):
        d=x[:,None]-x[None,:];np.fill_diagonal(d,1)
        term=d/abs(d)**3;np.fill_diagonal(term,0)
        return x-term.sum(axis=1)
    sol=root(force,(np.arange(n)-(n-1)/2)*.85,tol=1e-11)
    if not sol.success or max(abs(force(sol.x)))>1e-8 or np.any(np.diff(sol.x)<=0):
        raise RuntimeError("Coulomb equilibrium solver failed")
    return sol.x

def axial_modes(c):
    x=equilibrium(c.ions);d=x[:,None]-x[None,:];np.fill_diagonal(d,np.inf)
    a=2/abs(d)**3;K=np.eye(c.ions)+np.diag(a.sum(axis=1))-a
    lam,v=np.linalg.eigh(K)
    f=np.sqrt(lam)*c.trap_hz
    l=(CHARGE_C**2/(4*math.pi*epsilon_0*MASS_KG*(2*math.pi*c.trap_hz)**2))**(1/3)
    return x*l,f,v

def coupling(c):
    positions,f,v=axial_modes(c)
    ld=np.array([eta(Mode(frequency_hz=float(w),beam_angle_deg=c.beam_angle_deg,
                          mode_angle_deg=c.mode_angle_deg)) for w in f])
    g=v*ld[None,:]*(math.pi/c.carrier_pi_s)/2
    delta=2*math.pi*(c.trap_hz+c.detuning_hz-f)
    if min(abs(delta))<1e-6:raise ValueError("mode resonance is outside elimination model")
    # H/hbar=delta a†a + S(a+a†), H_eff/hbar=-S²/delta.
    J=-2*(g/delta[None,:])@g.T;np.fill_diagonal(J,0.)
    ratio=np.sum(abs(g),axis=0)/abs(delta)
    eta_rms=np.max(abs(v*ld[None,:]))*math.sqrt(2*c.nbar+1)
    # Conservative end-of-drive LD indicator under independent modal heating.
    aggregate_eta=np.max(np.sqrt(np.sum((v*ld[None,:])**2,axis=1)*(2*(c.nbar+c.heating_quanta_s*c.duration_s)+1)))
    receiving_scale=max(1.,1+c.coupling_drift_fraction) if c.handoff in ("ideal","physical") else 1.
    max_field=max(abs(c.field_hz),abs(c.field_hz+c.field_drift_hz)) if c.handoff in ("ideal","physical") else abs(c.field_hz)
    return {"positions_m":positions,"frequencies_hz":f,"participation":v,"eta_single_mode":ld,
            "g_rad_s":g,"delta_rad_s":delta,"J_rad_s":J,
            "max_collective_force_detuning_ratio":float(max(ratio)),
            "max_mode_eta_rms":float(eta_rms),
            "max_aggregate_eta_rms_end_heating_proxy":float(aggregate_eta),
            "elimination_indicator_ok":bool(max(ratio)*math.sqrt(receiving_scale)<.2 and aggregate_eta<.3 and math.pi*max_field/min(abs(delta))<.1)}

def embed(op,i,n):
    if not 0<=i<n:raise ValueError("ion index out of range")
    out=np.ones((1,1),complex)
    for k in range(n):out=np.kron(out,op if k==i else I)
    return out

def ops(n):
    return ([embed(X,i,n) for i in range(n)],[embed(Z,i,n) for i in range(n)],
            [embed(LOWER,i,n) for i in range(n)])

def hamiltonian(J,field_hz,operators=None):
    J=np.asarray(J,float);n=J.shape[0]
    if J.shape!=(n,n) or not np.all(np.isfinite(J)) or not np.allclose(J,J.T) or not np.allclose(J.diagonal(),0):
        raise ValueError("J must be symmetric with zero diagonal")
    xs,zs,_=ops(n) if operators is None else operators
    h=sum((J[i,j]*(xs[i]@xs[j]) for i in range(n) for j in range(i+1,n)),np.zeros_like(xs[0]))
    return h+math.pi*field_hz*sum(zs)

def liouvillian(h,jumps):
    h=csr_matrix(h);d=h.shape[0];idn=eye(d,format="csr",dtype=complex)
    a=-1j*(kron(idn,h,format="csr")-kron(h.T,idn,format="csr"))
    for jump in jumps:
        l=csr_matrix(jump);q=l.conj().T@l
        a+=kron(l.conj(),l,format="csr")-.5*(kron(idn,q,format="csr")+kron(q.T,idn,format="csr"))
    return a

def vec(r):return np.asarray(r).ravel(order="F")
def unvec(r,d):return np.asarray(r).reshape(d,d,order="F")

def dynamics(c,data,operators,segment=0,idle=False):
    xs,zs,ls=operators;d=2**c.ions
    # A fixed mismatch on all receiving sites, rather than accumulating drift.
    scale=1+(c.coupling_drift_fraction if segment and c.handoff in ("ideal","physical") and not idle else 0)
    field=c.field_hz+(c.field_drift_hz if segment and c.handoff in ("ideal","physical") and not idle else 0)
    h=np.zeros((d,d),complex) if idle else hamiltonian(data["J_rad_s"]*scale,field,operators)
    jumps=[]
    for z,l in zip(zs,ls):
        if c.nuclear_decay_s_inv:jumps.append(math.sqrt(c.nuclear_decay_s_inv)*l)
        if c.dephasing_s_inv:jumps.append(math.sqrt(c.dephasing_s_inv/2)*z)
    if not idle and c.heating_quanta_s:
        # Leading displaced-frame diffusion proxy: two balanced jumps
        # contribute 2 Gamma D[S/delta], neglecting residual spin-motion terms.
        for g,delta in zip(data["g_rad_s"].T,data["delta_rad_s"]):
            jumps.append(math.sqrt(2*c.heating_quanta_s)*math.sqrt(scale)*sum(gi*x/delta for gi,x in zip(g,xs)))
    loss=c.ions*(c.idle_electronic_loss_s_inv if idle else c.electronic_loss_s_inv+c.scattering_loss_s_inv)
    return h,liouvillian(h,jumps),loss

def pauli_map(r,weights,n):
    w=np.asarray(weights,float);r=np.asarray(r,complex)
    if w.shape!=(4,) or not np.all(np.isfinite(w)) or min(w)<0 or not np.isclose(w.sum(),1):raise ValueError("invalid Pauli probability")
    for i in range(n):
        out=np.zeros_like(r)
        for p,a in zip(PAULIS,w):
            if a:
                u=embed(p,i,n);out+=a*(u@r@u.conj().T)
        r=out
    return r

def link_prior(c):
    # Conditional on all required heralded resources already reserved.
    p=replace(Protocol(),commit_s=c.commit_s)
    # ResourceModel validates commit slot duration; long pauses are separate
    # idle overhead, not unrealistically longer within a generation slot.
    bank=Bank(protocol=replace(p,commit_s=min(p.commit_s,.01)),capacity=max(2,c.ions),workers=c.ions,commit_workers=c.ions)
    m=ResourceModel(bank)
    t=m.true_given_herald;f=m.false_given_herald*p.false_resource_output_fraction
    valid=(t+f)*(1-p.postcommit_erasure)
    w=(t*m.weights(c.resource_age_slots)+f*np.full(4,.25))/(t+f) if t+f else np.full(4,.25)
    return w,valid**c.ions,{"single_true_given_herald":t,"register_valid_given_reserved_heralds":valid**c.ions,
                           "pauli_weights":w.tolist(),"resource_age_slots":c.resource_age_slots,
                           "generation_slot_s":m.slot_s,"generation_wait_included":False,
                           "single_herald_probability_per_attempt":m.herald}

def pure_target(h,initial,t):
    e,v=np.linalg.eigh(h)
    return v@(np.exp(-1j*e*t)*(v.conj().T@initial))

def observations(r,target,h_ref,operators,survival,n):
    xs,zs,_=operators
    z=np.array([np.trace(r@p).real for p in zs]);x=np.array([np.trace(r@p).real for p in xs])
    corr=np.array([[np.trace(r@a@b).real for b in xs] for a in xs])
    fidelity=float(np.clip(np.vdot(target,r@target).real,0,1))
    # von Neumann entropy of half-register (not an entanglement measure for mixed states)
    a=2**(n//2);b=2**(n-n//2)
    ra=np.trace(r.reshape(a,b,a,b),axis1=1,axis2=3)
    ev=np.maximum(np.linalg.eigvalsh(ra),0);ev=ev[ev>1e-15]
    return {"magnetization_z":float(z.mean()),"magnetization_x":float(x.mean()),
            "site_z":z.tolist(),"xx_correlations":corr.tolist(),
            "mean_connected_xx":float(np.mean([(corr[i,j]-x[i]*x[j]) for i in range(n) for j in range(i+1,n)])),
            "energy_ref_rad_s":float(np.trace(r@h_ref).real),"purity":float(np.trace(r@r).real),
            "half_register_entropy_bits":float(-np.sum(ev*np.log2(ev))),
            "conditional_target_fidelity":fidelity,"survival":survival,
            "unconditional_target_fidelity":survival*fidelity}

def simulate(c=Analog(),initial=None):
    data=coupling(c);operators=ops(c.ions);d=2**c.ions
    psi=np.eye(d,dtype=complex)[:,0] if initial is None else np.asarray(initial,complex)
    if psi.shape!=(d,) or not np.isclose(np.vdot(psi,psi),1):raise ValueError("normalized spin state required")
    h_ref=hamiltonian(data["J_rad_s"],c.field_hz,operators)
    r=np.outer(psi,psi.conj());survival=1.;t=wall=0.;rows=[]
    duration=c.duration_s/c.segments
    if c.handoff=="physical":weights,slink,prior=link_prior(c)
    else:weights=np.array([1.,0,0,0]);slink=1.;prior=None
    def put(stage,segment):
        rows.append({"stage":stage,"segment":segment,"simulated_time_s":t,"wall_time_s":wall,
                     **observations(r,pure_target(h_ref,psi,t),h_ref,operators,survival,c.ions)})
    put("initial",0)
    for k in range(c.segments):
        _,L,loss=dynamics(c,data,operators,k)
        ys=expm_multiply(L,vec(r),start=0,stop=duration,num=c.points_per_segment+1,endpoint=True)
        start=t;startwall=wall;starts=survival
        for i,y in enumerate(ys[1:],1):
            dt=duration*i/c.points_per_segment;t=start+dt;wall=startwall+dt;survival=starts*math.exp(-loss*dt)
            r=unvec(y,d);r=(r+r.conj().T)/2
            put("evolve",k)
        if k<c.segments-1 and c.handoff!="none":
            if c.handoff in ("pause","physical") and c.commit_s:
                _,L,loss=dynamics(c,data,operators,k,idle=True)
                r=unvec(expm_multiply(L*c.commit_s,vec(r)),d);wall+=c.commit_s;survival*=math.exp(-loss*c.commit_s)
            if c.handoff=="physical":r=pauli_map(r,weights,c.ions);survival*=slink
            put("handoff",k)
    return {"parameters":asdict(c),"coupling":{k:v.tolist() if isinstance(v,np.ndarray) else v for k,v in data.items()},
            "link_prior":prior,"rows":rows,"final":rows[-1]}

def finite_motion_check(c=Analog(ions=2),cutoff=10,points=33):
    """Independent coherent two-ion COM oscillator check; no open-system noise."""
    if c.ions!=2:raise ValueError("finite check only two ions")
    integer("cutoff",cutoff,3);integer("points",points,3)
    data=coupling(c);g=data["g_rad_s"][:,0];delta=data["delta_rad_s"][0]
    xs,zs,_=ops(2);S=sum(gi*x for gi,x in zip(g,xs))
    a=np.diag(np.sqrt(np.arange(1,cutoff)),1);num=a.T@a
    hz=math.pi*c.field_hz*sum(zs)
    H=np.kron(hz,np.eye(cutoff))+np.kron(np.eye(4),delta*num)+np.kron(S,a+a.T)
    eff=hz-S@S/delta
    e,v=np.linalg.eigh(H);ee,vv=np.linalg.eigh(eff)
    w,tail=thermal_weights(c.nbar,cutoff)
    start=np.zeros((4*cutoff,cutoff),complex);start[:cutoff,:]=np.eye(cutoff)
    coef=v.conj().T@start;psi=np.array([1,0,0,0],complex)
    rows=[]
    for t in np.linspace(0,c.duration_s,points):
        states=(v@(np.exp(-1j*e*t)[:,None]*coef)).reshape(4,cutoff,cutoff)
        rho=np.einsum("abj,cbj,j->ac",states,states.conj(),w)
        target=vv@(np.exp(-1j*ee*t)*(vv.conj().T@psi))
        mot=np.einsum("abj,abj,j,b->",states,states.conj(),w,np.arange(cutoff)).real
        edge=np.einsum("aj,aj,j->",states[:,-1,:],states[:,-1,:].conj(),w).real
        rows.append({"t_s":float(t),"spin_fidelity":float(np.vdot(target,rho@target).real),
                     "mean_phonons":float(mot),"top_fock_population":float(edge)})
    return {"cutoff":cutoff,"thermal_tail_omitted":float(tail),"max_top_fock_population":max(x["top_fock_population"] for x in rows),
            "minimum_spin_fidelity":min(x["spin_fidelity"] for x in rows),"final":rows[-1],"rows":rows,
            "comparison":"COM only; transverse field retained; coherent dynamics, no diffusion or loss"}

def run(output_dir=Path("results/EXP-041")):
    dest=Path(output_dir);dest.mkdir(parents=True,exist_ok=True)
    base=Analog();ideal=replace(base,heating_quanta_s=0,nuclear_decay_s_inv=0,dephasing_s_inv=0,electronic_loss_s_inv=0,scattering_loss_s_inv=0)
    cases={"ideal":ideal,"inherited_physical":base,"ideal_handoff":replace(ideal,handoff="ideal"),
           "matched_pause":replace(base,handoff="pause"),"epc_reserved_handoff":replace(base,handoff="physical"),
           "epc_geometry_drift":replace(base,handoff="physical",coupling_drift_fraction=-.05,field_drift_hz=.2),
           "high_heating":replace(base,heating_quanta_s=1000),"six_ions":replace(base,ions=6),
           "near_mode_warning":replace(base,detuning_hz=25.,duration_s=.02)}
    result={"species":SPECIES,"encoding":ENCODING,"status":"effective spin-model sensitivity; no calibrated analog hardware",
            "mass_kg":MASS_KG,"charge_C":CHARGE_C,"cases":{}}
    rows=[]
    print("EXP-041: 229Th3+ analogue Ising quench and EPC state handoff")
    for name,c in cases.items():
        r=simulate(c);result["cases"][name]=r;f=r["final"]
        print(f"{name:25s} N={c.ions}  Mz={f['magnetization_z']:.6f}  conditional_F={f['conditional_target_fidelity']:.6f}  survival={f['survival']:.6g}  elimination_indicator={r['coupling']['elimination_indicator_ok']}")
        rows.extend({"case":name,**x} for x in r["rows"])
    q=replace(ideal,ions=2,duration_s=.04)
    result["finite_motion_check"]=finite_motion_check(q)
    result["finite_motion_check_higher_cutoff"]=finite_motion_check(q,14)
    print("Two-ion COM finite-motion minimum overlap:",result["finite_motion_check"]["minimum_spin_fidelity"])
    (dest/"analog_summary.json").write_text(json.dumps(result,indent=2,allow_nan=False),encoding="utf-8")
    for name,items in (("analog_traces.csv",rows),("finite_motion_check.csv",result["finite_motion_check"]["rows"])):
        with (dest/name).open("w",newline="",encoding="utf-8") as f:
            w=csv.DictWriter(f,fieldnames=list(items[0]));w.writeheader();w.writerows(items)
    print("Saved",dest)
    return result

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir",type=Path,default=Path("results/EXP-041"))
    run(parser.parse_args().output_dir)
