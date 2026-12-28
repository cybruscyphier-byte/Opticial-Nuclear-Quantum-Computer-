"""EXP-042: time-dependent Ising annealing of 229Th3+ nuclear spins."""
from __future__ import annotations
import argparse,csv,json,math
from dataclasses import dataclass,asdict,replace
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.sparse.linalg import expm_multiply
from .exp021_sidebands import integer,positive,nonnegative
from .exp041_analog import (Analog,coupling,ops,hamiltonian,liouvillian,vec,unvec,
                             pauli_map,link_prior,SPECIES,ENCODING,MASS_KG,CHARGE_C)
from .exp022_entanglement import HAD

@dataclass(frozen=True)
class Anneal:
    analog:Analog=Analog(duration_s=.12,field_hz=0.)
    driver_hz:float=4.
    bias_hz:tuple=(.30,-.20,.10,-.35)
    profile:str="cosine"
    steps:int=120
    gap_points:int=201
    gap_floor_hz:float=.05
    target_probability:float=.99
    def __post_init__(self):
        if not isinstance(self.analog,Analog):raise ValueError("Analog configuration required")
        if len(self.bias_hz)!=self.analog.ions or not all(math.isfinite(x) for x in self.bias_hz):
            raise ValueError("one finite bias for each ion required")
        positive("driver",self.driver_hz);positive("gap floor",self.gap_floor_hz)
        integer("steps",self.steps,2);integer("gap points",self.gap_points,3)
        if self.steps%self.analog.segments:raise ValueError("steps must divide into equal segments")
        if self.profile not in ("linear","cosine","gap_adapted"):raise ValueError("unknown schedule")
        if not 0<self.target_probability<1:raise ValueError("target probability must be strictly between 0 and 1")

def spin_bits(n):
    return np.array([[1-2*((k>>(n-1-i))&1) for i in range(n)] for k in range(2**n)])

def classical_energies(J,bias_hz):
    """Exact enumeration of native X-basis Ising cost in rad/s."""
    J=np.asarray(J,float);n=len(bias_hz)
    if not np.all(np.isfinite(bias_hz)):raise ValueError("nonfinite bias")
    if J.shape!=(n,n) or not np.all(np.isfinite(J)) or not np.allclose(J,J.T) or not np.allclose(np.diag(J),0):
        raise ValueError("invalid symmetric zero-diagonal J")
    spins=spin_bits(n)
    return .5*np.einsum("bi,ij,bj->b",spins,J,spins)+2*math.pi*(spins@np.asarray(bias_hz))

def xbasis(n):
    u=np.ones((1,1),complex)
    for _ in range(n):u=np.kron(u,HAD)
    return u

def ground_indices(energies):
    e=np.asarray(energies,float)
    if e.ndim!=1 or not len(e) or not np.all(np.isfinite(e)):raise ValueError("invalid energies")
    return np.flatnonzero(e<=e.min()+1e-9*max(1.,float(np.max(abs(e)))))

def matrices(c):
    a=c.analog
    # Include the largest applied field in the elimination-screening check.
    proxy=replace(a,field_hz=max(c.driver_hz,2*max(abs(x) for x in c.bias_hz)))
    data=coupling(proxy);operators=ops(a.ions);xs,zs,ls=operators
    J=data["J_rad_s"];interaction=hamiltonian(J,0,operators)
    bias=2*math.pi*sum(h*x for h,x in zip(c.bias_hz,xs))
    driver=-math.pi*c.driver_hz*sum(zs)
    problem=interaction+bias
    return data,operators,driver,problem,interaction,xs

def spectrum(driver,problem,points=201):
    grid=np.linspace(0,1,points);rows=[]
    for s in grid:
        e=np.linalg.eigvalsh((1-s)*driver+s*problem)
        gs=ground_indices(e);above=len(gs)
        rows.append({"s":float(s),"ground_energy_rad_s":float(e[0]),"gap_hz":float(max(0,e[1]-e[0])/(2*math.pi)),
                     "gap_above_ground_hz":float((e[above]-e[0])/(2*math.pi)) if above<len(e) else None,
                     "ground_degeneracy":above})
    return rows

def schedule_grid(profile,gaps,gap_floor_hz):
    if profile!="gap_adapted":return None
    s=np.array([r["s"] for r in gaps]);gap=np.maximum([r["gap_hz"] for r in gaps],gap_floor_hz)
    weights=1/gap**2
    u=np.r_[0.,np.cumsum((weights[:-1]+weights[1:])*np.diff(s)/2)]
    return u/u[-1],s

def schedule(u,profile,grid=None):
    if not 0<=u<=1:raise ValueError("normalized time outside [0,1]")
    if profile=="linear":return float(u)
    if profile=="cosine":return float(.5*(1-math.cos(math.pi*u)))
    if profile=="gap_adapted" and grid is not None:return float(np.interp(u,*grid))
    raise ValueError("invalid profile or missing gap grid")

def generators(c,data,operators,driver,problem,interaction,xs):
    a=c.analog;d=2**a.ions;_,zs,ls=operators
    local=[]
    for z,l in zip(zs,ls):
        if a.nuclear_decay_s_inv:local.append(math.sqrt(a.nuclear_decay_s_inv)*l)
        if a.dephasing_s_inv:local.append(math.sqrt(a.dephasing_s_inv/2)*z)
    heat=[]
    if a.heating_quanta_s:
        for g,delta in zip(data["g_rad_s"].T,data["delta_rad_s"]):
            heat.append(math.sqrt(2*a.heating_quanta_s)*sum(gi*x/delta for gi,x in zip(g,xs)))
    zero=np.zeros((d,d),complex)
    idle=liouvillian(zero,local)
    A=liouvillian(driver,[])
    B=liouvillian(problem,heat)
    # If receiver mismatch is enabled, J rescales and bias has common shift.
    new_problem=problem+a.coupling_drift_fraction*interaction+2*math.pi*a.field_drift_hz*sum(xs)
    Bnew=liouvillian(new_problem,[math.sqrt(1+a.coupling_drift_fraction)*q for q in heat])
    return idle,A,B,Bnew

def ground_probability(r,xb,inds):
    p=np.diag(xb.conj().T@r@xb).real
    return float(np.clip(p[inds].sum(),0,1)),p

def tts(prob,wall,target=.99):
    """Independent-repeat latency proxy; excludes omitted setup/readout."""
    if not 0<prob<=1:return None
    if prob==1:return float(wall)
    return float(math.ceil(math.log1p(-target)/math.log1p(-prob))*wall)

def simulate(c=Anneal()):
    a=c.analog;n=a.ions;dim=2**n
    data,operators,driver,problem,interaction,xs=matrices(c)
    gaps=spectrum(driver,problem,c.gap_points);grid=schedule_grid(c.profile,gaps,c.gap_floor_hz)
    energies=classical_energies(data["J_rad_s"],c.bias_hz);inds=ground_indices(energies);xb=xbasis(n)
    rank=len(inds)
    # The driver ground state is |0...0> in computational/nuclear basis.
    r=np.zeros((dim,dim),complex);r[0,0]=1.
    idle,A,B,Bnew=generators(c,data,operators,driver,problem,interaction,xs)
    if a.handoff=="physical":w,link_surv,prior=link_prior(a)
    else:w=np.array([1,0,0,0]);link_surv=1.;prior=None
    dt=a.duration_s/c.steps;loss=n*(a.electronic_loss_s_inv+a.scattering_loss_s_inv)
    per_segment=c.steps//a.segments;wall=0.;surv=1.;rows=[]
    def record(step,stage):
        u=step/c.steps;s=schedule(u,c.profile,grid)
        ref=(1-s)*driver+s*problem
        ev,v=np.linalg.eigh(ref);ii=ground_indices(ev)
        instantaneous=float(np.clip(np.trace(v[:,ii].conj().T@r@v[:,ii]).real,0,1))
        p,px=ground_probability(r,xb,inds)
        rows.append({"stage":stage,"step":step,"s":s,"anneal_time_s":step*dt,"wall_time_s":wall,
                     "conditional_ground_probability":p,"survival":surv,"unconditional_ground_probability":surv*p,
                     "instantaneous_reference_ground_probability":instantaneous,"energy_problem_rad_s":float(px@energies),
                     "excess_energy_rad_s":float(px@energies-energies.min()),"gap_hz":float(max(0,ev[1]-ev[0])/(2*math.pi)),
                     "purity":float(np.trace(r@r).real)})
    record(0,"initial")
    for step in range(1,c.steps+1):
        s=schedule((step-.5)/c.steps,c.profile,grid)
        after_handoff=step>per_segment and a.handoff in ("ideal","physical")
        L=idle+(1-s)*A+s*(Bnew if after_handoff else B)
        r=unvec(expm_multiply(dt*L,vec(r)),dim);r=(r+r.conj().T)/2
        wall+=dt;surv*=math.exp(-loss*dt)
        record(step,"anneal")
        if step<c.steps and step%per_segment==0 and a.handoff!="none":
            if a.handoff in ("pause","physical") and a.commit_s:
                r=unvec(expm_multiply(a.commit_s*idle,vec(r)),dim);wall+=a.commit_s
                surv*=math.exp(-n*a.idle_electronic_loss_s_inv*a.commit_s)
            if a.handoff=="physical":r=pauli_map(r,w,n);surv*=link_surv
            record(step,"handoff")
    final=rows[-1];p,distribution=ground_probability(r,xb,inds)
    final["time_to_solution_proxy_s"]=tts(final["unconditional_ground_probability"],wall,c.target_probability)
    final["x_basis_distribution"]=distribution.tolist()
    # Stable exact enumeration, not a quantum advantage demonstration.
    result={"parameters":asdict(c),"coupling":{k:v.tolist() if isinstance(v,np.ndarray) else v for k,v in data.items()},
            "problem":{"energies_rad_s":energies.tolist(),"ground_energy_rad_s":float(energies.min()),
                       "ground_indices":inds.tolist(),"ground_bitstrings":[format(i,f"0{n}b") for i in inds],
                       "ground_degeneracy":rank,"uniform_random_ground_probability":rank/dim,"uniform_random_mean_energy_rad_s":float(energies.mean()),"x_basis_bit_convention":"0=+X, 1=-X"},
            "spectrum":gaps,"minimum_sampled_gap_hz":min(x["gap_hz"] for x in gaps),
            "minimum_gap_s":min(gaps,key=lambda x:x["gap_hz"])["s"],
            "link_prior":prior,"rows":rows,"final":final}
    return result

def coherent_reference(c):
    """Independent adaptive state-vector ODE check for continuous ideal schedule."""
    if c.analog.handoff!="none":raise ValueError("reference is stationary coherent evolution")
    _,_,driver,problem,_,_=matrices(c)
    gaps=spectrum(driver,problem,c.gap_points);grid=schedule_grid(c.profile,gaps,c.gap_floor_hz)
    dim=len(driver);psi=np.eye(dim,dtype=complex)[:,0]
    def fun(u,p):
        s=schedule(float(np.clip(u,0,1)),c.profile,grid)
        return -1j*c.analog.duration_s*((1-s)*driver+s*problem)@p
    sol=solve_ivp(fun,(0,1),psi,rtol=1e-10,atol=1e-12,method="DOP853")
    if not sol.success:raise RuntimeError(sol.message)
    state=sol.y[:,-1];state/=np.linalg.norm(state)
    return abs(xbasis(c.analog.ions).conj().T@state)**2

def run(output_dir=Path("results/EXP-042")):
    dest=Path(output_dir);dest.mkdir(parents=True,exist_ok=True)
    base=Anneal()
    ideal=replace(base,analog=replace(base.analog,heating_quanta_s=0,nuclear_decay_s_inv=0,
                  dephasing_s_inv=0,electronic_loss_s_inv=0,scattering_loss_s_inv=0))
    def modify(c,**kw):return replace(c,analog=replace(c.analog,**kw))
    cases={"ideal_fast":modify(ideal,duration_s=.02),"ideal_nominal":ideal,"ideal_slow":modify(ideal,duration_s=.8),
           "ideal_long":replace(modify(ideal,duration_s=4.),steps=600),
           "ideal_linear_slow":replace(modify(ideal,duration_s=.8),profile="linear"),
           "ideal_gap_adapted_slow":replace(modify(ideal,duration_s=.8),profile="gap_adapted"),
           "inherited_physical":base,"physical_fast":modify(base,duration_s=.03),
           "physical_long_warning":modify(base,duration_s=.5),
           "ideal_epc":modify(ideal,handoff="ideal"),"matched_pause":modify(base,handoff="pause"),
           "epc_reserved":modify(base,handoff="physical"),
           "epc_mismatch":modify(base,handoff="physical",coupling_drift_fraction=-.05,field_drift_hz=.05),
           "degenerate_ferromagnet":replace(ideal,bias_hz=(0.,)*4),
           "antiferromagnetic":modify(ideal,detuning_hz=-200.),
           "six_ion_ideal":replace(ideal,analog=replace(ideal.analog,ions=6),bias_hz=(.3,-.2,.1,-.35,.15,-.25))}
    result={"species":SPECIES,"encoding":ENCODING,"mass_kg":MASS_KG,"charge_C":CHARGE_C,
            "status":"small effective-Hamiltonian annealing sensitivity; no hardware or speedup claim","cases":{}}
    trace=[];spec=[];summary=[]
    print("EXP-042: 229Th3+ transverse-field Ising quantum annealing")
    for name,c in cases.items():
        r=simulate(c);result["cases"][name]=r;f=r["final"]
        print(f"{name:25s} N={c.analog.ions} ground={f['conditional_ground_probability']:.6f} survival={f['survival']:.6g} unconditional={f['unconditional_ground_probability']:.6g} gap={r['minimum_sampled_gap_hz']:.6g}Hz screen={r['coupling']['elimination_indicator_ok']}")
        trace.extend({"case":name,**{k:v for k,v in x.items() if k not in ("time_to_solution_proxy_s","x_basis_distribution")}} for x in r["rows"])
        spec.extend({"case":name,**x} for x in r["spectrum"])
        summary.append({"case":name,"ions":c.analog.ions,"profile":c.profile,"minimum_sampled_gap_hz":r["minimum_sampled_gap_hz"],
                        "screen":r["coupling"]["elimination_indicator_ok"],**f})
    ref=coherent_reference(ideal);approx=np.array(result["cases"]["ideal_nominal"]["final"]["x_basis_distribution"])
    fine=simulate(replace(ideal,steps=2*ideal.steps))
    slow_ref=coherent_reference(cases["ideal_long"])
    slow_approx=np.array(result["cases"]["ideal_long"]["final"]["x_basis_distribution"])
    result["numerical_check"]={"long_anneal_max_population_error":float(max(abs(slow_approx-slow_ref))),"max_midpoint_vs_adaptive_population_error":float(max(abs(approx-ref))),
             "max_fine_midpoint_vs_adaptive_population_error":float(max(abs(np.array(fine["final"]["x_basis_distribution"])-ref)))}
    print("Independent ODE maximum population difference:",result["numerical_check"]["max_midpoint_vs_adaptive_population_error"])
    (dest/"annealing_summary.json").write_text(json.dumps(result,indent=2,allow_nan=False),encoding="utf-8")
    for name,rows in (("annealing_traces.csv",trace),("annealing_spectrum.csv",spec),("annealing_cases.csv",summary)):
        with (dest/name).open("w",newline="",encoding="utf-8") as f:
            writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
    print("Saved",dest)
    return result

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir",type=Path,default=Path("results/EXP-042"))
    run(parser.parse_args().output_dir)
