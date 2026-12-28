"""EXP-043: local two-sided remote entanglement migration, separate EPC networking."""
from __future__ import annotations
import argparse,csv,json,math
from dataclasses import dataclass,asdict,replace
from pathlib import Path
import numpy as np
from .exp021_sidebands import positive,nonnegative,integer
from .exp024_receiver import probability
from .exp025_teleportation import (Memory,Protocol,memory_factors,local_idle,bell_weights,
                                   pauli_weights,PAULIS,PHI)
from .exp026_resource_bank import Bank,ResourceModel
from .exp022_entanglement import X,Y,Z,I
from .exp018_coherence import NUCLEAR_T1_S

BELL=np.outer(PHI,PHI.conj())
REFERENCE="171Yb+ two-ion DFS logical memory + 138Ba+ sympathetic-coolant concept"
THORIUM="229Th3+ nuclear-ground/isomer alternative"

@dataclass(frozen=True)
class Network:
    platform:str="yb_reference"
    cycles:int=6
    hold_s:float=600.
    roles:int=3
    reset_s:float=.1
    distance_km:float=10000.
    signal_speed_m_s:float=2e8
    processing_s:float=.001
    initial_fidelity:float=.95
    t1_rate_s_inv:float=0.
    tphi_rate_s_inv:float=1/37800.
    common_static_hz:float=0.
    site_static_hz:float=0.
    local_attempt_s:float=.02
    local_true_probability:float=.8
    local_false_probability:float=.001
    resource_fidelity:float=.99
    local_commit_s:float=.01
    local_depolarizing:float=.002
    bit_error:float=.001
    false_valid_fraction:float=.5
    postcommit_erasure:float=.001
    resource_hold_s:float=.005
    max_resource_age_s:float=1.
    deadline_slots:int=30
    ideal_interface:bool=False
    def __post_init__(self):
        if self.platform not in ("yb_reference","thorium_alternative"):raise ValueError("invalid platform")
        integer("cycles",self.cycles);integer("roles",self.roles,2);integer("deadline slots",self.deadline_slots,1)
        for k in ("hold_s","reset_s","distance_km","processing_s","t1_rate_s_inv","tphi_rate_s_inv",
                  "common_static_hz","site_static_hz","local_commit_s","resource_hold_s","max_resource_age_s"):
            nonnegative(k,getattr(self,k))
        positive("signal speed",self.signal_speed_m_s);positive("attempt",self.local_attempt_s)
        if self.signal_speed_m_s>299792458:raise ValueError("signal speed exceeds vacuum light speed")
        for k in ("initial_fidelity","local_true_probability","local_false_probability","resource_fidelity",
                  "local_depolarizing","bit_error","false_valid_fraction","postcommit_erasure"):
            probability(k,getattr(self,k))
        if self.local_true_probability+self.local_false_probability>1:raise ValueError("herald probabilities exceed one")
        if not isinstance(self.ideal_interface,bool):raise ValueError("ideal flag must be bool")
    @property
    def memory(self):return Memory(self.t1_rate_s_inv,self.tphi_rate_s_inv)
    @property
    def one_way_s(self):return self.distance_km*1000/self.signal_speed_m_s
    @property
    def precommit_s(self):return 2*self.one_way_s+self.processing_s
    @property
    def postcommit_s(self):return self.one_way_s+self.processing_s

def werner(f):
    probability("Bell fidelity",f)
    return f*BELL+(1-f)*(np.eye(4)-BELL)/3

class LocalLink:
    """Hypothetical local Yb interface or inherited Th local bridge proxy."""
    def __init__(self,c):
        self.config=c
        if c.platform=="thorium_alternative":
            m=ResourceModel(Bank(protocol=Protocol()))
            self.true=m.true;self.false=m.false;self.slot=m.slot_s
            self.raw=m.raw if m.raw is not None else np.eye(4)/4
            self.resource_memory=m.config.protocol.resource_memory
            p=m.config.protocol
            self.fixed_hold=p.resource_hold_s;self.commit=p.commit_s;self.erase=p.postcommit_erasure
            self.false_valid=p.false_resource_output_fraction
            self.xerr=p.x_bit_error;self.zerr=p.z_bit_error;self.depol=p.local_depolarizing_probability
        else:
            self.true=c.local_true_probability;self.false=c.local_false_probability;self.slot=c.local_attempt_s
            self.raw=werner(c.resource_fidelity);self.resource_memory=c.memory
            self.fixed_hold=c.resource_hold_s;self.commit=c.local_commit_s;self.erase=c.postcommit_erasure
            self.false_valid=c.false_valid_fraction
            self.xerr=self.zerr=c.bit_error;self.depol=c.local_depolarizing
        if c.ideal_interface:
            self.true=1.;self.false=0.;self.erase=0.
        self.herald=self.true+self.false
        self.cache={}
    def weights(self,age):
        if self.config.ideal_interface:return np.array([1.,0,0,0])
        key=round(age,9)
        if key not in self.cache:
            b,coh=memory_factors(self.resource_memory,self.fixed_hold+max(0,age))
            r=local_idle(local_idle(self.raw,b,coh,0),b,coh,1)
            self.cache[key]=pauli_weights(bell_weights(r),self.xerr,self.zerr,self.depol)
        return self.cache[key]

def schedule(c,link,seed):
    """One attempt slot per endpoint, one local Bell resource per endpoint.
    Both sides must be ready before consuming either old remote half.
    """
    integer("seed",seed);rng=np.random.default_rng(seed)
    now=0.;site=0;ready=np.zeros((2,c.roles));visits=[0];events=[]
    count={k:0 for k in ("attempts_a","attempts_b","true_heralds","false_heralds","expired","discarded_timeout",
                          "consumed","flags","false_delivered","handoffs","reuses","resets_started","control_messages")}
    outcome="complete"
    def idle(t,reason):
        nonlocal now
        if t>0:events.append({"kind":"idle","site":site,"duration_s":float(t),"reason":reason});now+=t
    for k in range(c.cycles):
        idle(c.hold_s,"hold")
        dest=(site+1)%c.roles
        stock=[None,None];prepared=False
        # Deadline counts generation/receiver-ready waiting slots; precommit
        # and postcommit message delay separately charged after reservation.
        for _ in range(c.deadline_slots+1):
            for i,item in enumerate(stock):
                if item is not None and now-item[0]+c.precommit_s>c.max_resource_age_s+1e-9:
                    stock[i]=None;count["expired"]+=1
            if all(x is not None for x in stock) and np.all(ready[:,dest]<=now+1e-9):
                prepared=True;break
            if _==c.deadline_slots:break
            for i,name in enumerate(("attempts_a","attempts_b")):
                if stock[i] is None:
                    count[name]+=1;u=rng.random()
                    if u<link.true:stock[i]=(now+link.slot,True);count["true_heralds"]+=1
                    elif u<link.herald:stock[i]=(now+link.slot,False);count["false_heralds"]+=1
            idle(link.slot,"prepare_wait")
        if not prepared:
            count["discarded_timeout"]+=sum(x is not None for x in stock)
            outcome="precommit_timeout";break
        idle(c.precommit_s,"eqcmp_precommit");count["control_messages"]+=2
        ages=[max(0.,now-x[0]) for x in stock]
        flags=[(not x[1] and rng.random()>=link.false_valid) or rng.random()<link.erase for x in stock]
        count["consumed"]+=2;count["flags"]+=sum(flags)
        count["false_delivered"]+=sum(not x[1] and not f for x,f in zip(stock,flags))
        events.append({"kind":"handoff","site":site,"destination":dest,"duration_s":link.commit,
                       "resource_ages_s":ages,"true":[x[1] for x in stock],"flags":flags})
        now+=link.commit
        if any(flags):
            idle(c.postcommit_s,"eqcmp_abort_resolution");count["control_messages"]+=1
            outcome="postcommit_erasure";break
        count["handoffs"]+=1;count["resets_started"]+=2;ready[:,site]=now+c.reset_s
        if dest in visits:count["reuses"]+=2
        site=dest;visits.append(site)
        idle(c.postcommit_s,"eqcmp_completion");count["control_messages"]+=1
    if count["true_heralds"]+count["false_heralds"]!=count["consumed"]+count["expired"]+count["discarded_timeout"]:
        raise RuntimeError("local resource balance failed")
    return {**count,"outcome":outcome,"wall_s":now,"sites_visited":visits,"events":events,
            "remote_pairs_initial":1,"remote_pairs_final":int(outcome!="postcommit_erasure"),
            "remote_pairs_at_requested_destination":int(outcome=="complete"),
            "long_distance_quantum_transmissions":0}

def offsets(c,seed):
    rng=np.random.default_rng(seed)
    return rng.normal(0,c.common_static_hz)+rng.normal(0,c.site_static_hz,(2,c.roles))

def idle_pair(r,c,t,offset):
    b,coh=memory_factors(c.memory,t)
    r=local_idle(local_idle(r,b,coh,0),b,coh,1)
    st=np.array([0.,offset[1],offset[0],offset.sum()])
    p=np.exp(-2j*math.pi*t*st)
    return p[:,None]*r*p.conj()[None,:]

def pauli_side(r,w,side):
    if side not in (0,1):raise ValueError("invalid endpoint")
    w=np.asarray(w,float)
    if w.shape!=(4,) or not np.all(np.isfinite(w)) or min(w)<0 or not np.isclose(sum(w),1):
        raise ValueError("invalid Pauli weights")
    out=np.zeros((4,4),complex)
    for p,a in zip(PAULIS,w):
        u=np.kron(p,I) if side==0 else np.kron(I,p)
        out+=a*(u@r@u.conj().T)
    return out

def explicit_local_swap(r):
    """Ideal bilateral SWAP on A_old,A_new,B_old,B_new, fresh new roles |00>.
    Return old and new pair reduced states; not a remote quantum gate.
    """
    rho=np.asarray(r,complex)
    if rho.shape!=(4,4):raise ValueError("remote pair required")
    whole=np.zeros((16,16),complex)
    idx=[0,2,8,10] # old A/B bits, new bits 0
    whole[np.ix_(idx,idx)]=rho
    perm=[((k&8)>>1)|((k&4)<<1)|((k&2)>>1)|((k&1)<<1) for k in range(16)]
    out=whole[np.ix_(perm,perm)].reshape((2,)*8)
    # reorder into (old pair, new pair, old bra, new bra)
    q=out.transpose(0,2,1,3,4,6,5,7).reshape(4,4,4,4)
    return np.trace(q,axis1=1,axis2=3),np.trace(q,axis1=0,axis2=2)

def propagate(c,link,plan,off,stationary=False,retain_timeout=False):
    if plan["outcome"]!="complete" and not (retain_timeout and plan["outcome"]=="precommit_timeout"):return None
    rho=werner(c.initial_fidelity)
    for e in plan["events"]:
        site=0 if stationary else e["site"]
        rho=idle_pair(rho,c,e["duration_s"],off[:,site])
        if e["kind"]=="handoff" and not stationary:
            for side in (0,1):
                w=link.weights(e["resource_ages_s"][side]+e["duration_s"]) if e["true"][side] else np.full(4,.25)
                rho=pauli_side(rho,w,side)
    return rho

def bell_metrics(r):
    rho=np.asarray(r,complex)
    corr=[float(np.trace(rho@np.kron(p,p)).real) for p in (X,Y,Z)]
    f=float(np.trace(rho@BELL).real)
    pt=rho.reshape(2,2,2,2).transpose(0,3,2,1).reshape(4,4)
    neg=float(-np.minimum(np.linalg.eigvalsh(pt),0).sum())
    return {"fidelity":f,"xx":corr[0],"yy":corr[1],"zz":corr[2],
            "witness_fidelity":(1+corr[0]-corr[1]+corr[2])/4,
            "negativity":neg,"bell_witness_certifies":bool(f>.5+1e-12),
            "purity":float(np.trace(rho@rho).real)}

def witness_sample(r,shots,seed,alpha=.05):
    integer("shots per basis",shots,1)
    if not 0<alpha<1:raise ValueError("invalid alpha")
    m=bell_metrics(r);rng=np.random.default_rng(seed)
    empirical=[2*rng.binomial(shots,np.clip((m[k]+1)/2,0,1))/shots-1 for k in ("xx","yy","zz")]
    f=(1+empirical[0]-empirical[1]+empirical[2])/4
    # Union bound for three independent +/-1 sample means.
    eps=math.sqrt(2*math.log(6/alpha)/shots)
    lower=max(0.,f-3*eps/4)
    return {"shots_per_basis":shots,"independent_sacrificial_pairs":3*shots,
            "empirical_fidelity":float(f),"conservative_lower_bound":float(lower),
            "confidence_at_least":1-alpha,"witness_certifies":bool(lower>.5),
            "note":"synthetic independent copies of pooled conditional state; not a nondestructive single-pair test"}

def aggregate(states,n):
    valid=[x for x in states if x is not None]
    q=len(valid)/n
    if not valid:return {"delivery_probability":0.,"unconditional_bell_overlap":0.,"conditional":None},None
    pooled=np.mean(valid,axis=0)
    m=bell_metrics(pooled)
    return {"delivery_probability":q,"unconditional_bell_overlap":q*m["fidelity"],"conditional":m,
            "mean_individual_negativity_diagnostic":float(np.mean([bell_metrics(r)["negativity"] for r in valid]))},pooled

def case(c,trials=200,seed=229,shots=500):
    integer("trials",trials,2);integer("seed",seed);integer("shots",shots,1)
    link=LocalLink(c);records=[];moving=[];matched=[];stationary=[]
    for i in range(trials):
        plan=schedule(c,link,seed+i)
        off=offsets(c,seed+i+1000003)
        rho=propagate(c,link,plan,off)
        same=propagate(c,link,plan,off,True)
        retained=propagate(c,link,plan,off,retain_timeout=True) if plan["outcome"]=="precommit_timeout" else None
        resident=idle_pair(werner(c.initial_fidelity),c,c.cycles*c.hold_s,off[:,0])
        moving.append(rho);stationary.append(resident)
        if same is not None:matched.append(same)
        records.append({"trial":i,**{k:v for k,v in plan.items() if k!="events"},
                        "moving_fidelity":bell_metrics(rho)["fidelity"] if rho is not None else None,
                        "matched_fidelity":bell_metrics(same)["fidelity"] if same is not None else None,
                        "stationary_fidelity":bell_metrics(resident)["fidelity"],
                        "timeout_retained_pair_fidelity":bell_metrics(retained)["fidelity"] if retained is not None else None})
    a,pooled=aggregate(moving,trials);b,_=aggregate(matched,len(matched)) if matched else (None,None)
    d,_=aggregate(stationary,trials)
    valid=[r for r in records if r["moving_fidelity"] is not None]
    diff=np.array([r["moving_fidelity"]-r["matched_fidelity"] for r in valid])
    config=asdict(c)
    meta={"platform":REFERENCE if c.platform=="yb_reference" else THORIUM,
          "effective_T2_s":1/c.memory.coherence_rate if c.memory.coherence_rate else None,
          "local_herald_probability":link.herald,"local_attempt_slot_s":link.slot,
          "local_commit_s":link.commit,"eqcp_reserved_roles":6,"eqp_memory_roles":c.roles,
          "local_interface_ancilla_roles":2,"logical_roles_per_endpoint":6+c.roles+2,
          "one_way_classical_s":c.one_way_s}
    timeout_f=[r["timeout_retained_pair_fidelity"] for r in records if r["timeout_retained_pair_fidelity"] is not None]
    summary={"trials":trials,"mean_timeout_retained_pair_fidelity":float(np.mean(timeout_f)) if timeout_f else None,"migrated":a,"stationary_matched_completed":b,"stationary_hold_only":d,
             "paired_fidelity_difference":float(diff.mean()) if len(diff) else None,
             "paired_sem":float(diff.std(ddof=1)/math.sqrt(len(diff))) if len(diff)>1 else None,
             "mean_wall_s":float(np.mean([r["wall_s"] for r in records])),
             "mean_completed_wall_s":float(np.mean([r["wall_s"] for r in valid])) if valid else None,
             "mean_local_attempts":float(np.mean([r["attempts_a"]+r["attempts_b"] for r in records])),
             "mean_handoffs":float(np.mean([r["handoffs"] for r in records])),
             "mean_reuses":float(np.mean([r["reuses"] for r in records])),
             "mean_control_messages":float(np.mean([r["control_messages"] for r in records])),
             "timeouts":sum(r["outcome"]=="precommit_timeout" for r in records),
             "postcommit_aborts":sum(r["outcome"]=="postcommit_erasure" for r in records),
             "witness_sample":witness_sample(pooled,shots,seed+999) if pooled is not None else None}
    return {"config":config,"platform":meta,"summary":summary,"example_plan":schedule(c,link,seed),"records":records}

def run(output_dir=Path("results/EXP-043"),trials=200,seed=229,shots=500):
    dest=Path(output_dir);dest.mkdir(parents=True,exist_ok=True)
    base=Network()
    # Reference coherence is user's proposed networking scenario, not a verified measurement.
    ideal=replace(base,initial_fidelity=1.,t1_rate_s_inv=0.,tphi_rate_s_inv=0.,ideal_interface=True)
    th=replace(base,platform="thorium_alternative",t1_rate_s_inv=1/NUCLEAR_T1_S,
               tphi_rate_s_inv=1/1740-1/(2*NUCLEAR_T1_S))
    clean=replace(base,ideal_interface=True)
    configs={"ideal_migration":ideal,"yb_reference":base,"yb_local_distance":replace(base,distance_km=0),
             "yb_two_roles":replace(base,roles=2),"yb_independent_static":replace(clean,site_static_hz=1e-4),
             "yb_common_static":replace(clean,common_static_hz=1e-4),"yb_markov_ideal_link":clean,
             "thorium_candidate":th,"short_coherence_sensitivity":replace(base,tphi_rate_s_inv=1/1600),
             "weak_local_link":replace(base,local_true_probability=.1,local_false_probability=.01,deadline_slots=10)}
    result={"status":"conditional on one initially established remote Bell resource; not hardware networking",
            "reference_memory":REFERENCE,"computing_alternative":THORIUM,"cases":{}}
    rows=[]
    print("EXP-043: EPC local remote-entanglement migration (one initial remote pair)")
    for name,c in configs.items():
        a=case(c,trials,seed,shots);summary=a["summary"]
        result["cases"][name]={k:v for k,v in a.items() if k!="records"}
        r=summary["migrated"];f=r["conditional"]["fidelity"] if r["conditional"] else None
        print(f"{name:28s} completion={r['delivery_probability']:.4f} conditional_F={f if f is not None else 'N/A'} unconditional={r['unconditional_bell_overlap']:.6f} wall={summary['mean_wall_s']:.4f}s")
        rows.extend({"case":name,**r} for r in a["records"])
    (dest/"network_migration_summary.json").write_text(json.dumps(result,indent=2,allow_nan=False),encoding="utf-8")
    with (dest/"network_migration_trials.csv").open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    print("Saved",dest)
    return result

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir",type=Path,default=Path("results/EXP-043"))
    parser.add_argument("--trials",type=int,default=200)
    parser.add_argument("--seed",type=int,default=229)
    parser.add_argument("--shots",type=int,default=500)
    args=parser.parse_args()
    run(args.output_dir,args.trials,args.seed,args.shots)
