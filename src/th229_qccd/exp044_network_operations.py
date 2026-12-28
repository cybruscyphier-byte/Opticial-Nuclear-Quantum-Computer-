"""EXP-044: finite remote entanglement inventory, purification and distributed operations."""
from __future__ import annotations
import argparse,csv,hashlib,hmac,json,math
from dataclasses import dataclass,asdict,replace
from pathlib import Path
from functools import lru_cache
import numpy as np
from .exp021_sidebands import integer,positive,nonnegative
from .exp024_receiver import probability
from .exp025_teleportation import Memory,BELLS,pauli_weights
from .exp030_purification import Operations,weights,werner,aged_weights,parity_round
from .exp043_network_migration import REFERENCE

@dataclass(frozen=True)
class NetworkOps:
    distance_km:float=60.
    alpha_db_km:float=.2
    launch_success:float=.8
    raw_fidelity:float=.94
    false_herald:float=.001
    generation_overhead_s:float=.02
    signal_speed_m_s:float=2e8
    direct_capacity:int=3
    segment_capacity:int=2
    initial_pairs:int=0
    ticks:int=240
    target_deliveries:int=5
    target_fidelity:float=.88
    max_age_s:float=5.
    route:str="hybrid"
    purification:str="adaptive"
    max_purification_depth:int=3
    memory:Memory=Memory(0,1/37800.)
    operations:Operations=Operations(memory=Memory(0,1/37800.))
    swap_bit_error:float=.002
    swap_depolarization:float=.005
    swap_s:float=.01
    delivery_s:float=.01
    tamper_probability:float=0.
    replay_probability:float=0.
    def __post_init__(self):
        for k in ("distance_km","alpha_db_km","generation_overhead_s","max_age_s","swap_s","delivery_s"):nonnegative(k,getattr(self,k))
        positive("signal speed",self.signal_speed_m_s)
        if self.signal_speed_m_s>299792458:raise ValueError("superluminal signal speed")
        for k in ("launch_success","raw_fidelity","false_herald","target_fidelity","swap_bit_error",
                  "swap_depolarization","tamper_probability","replay_probability"):
            probability(k,getattr(self,k))
        if self.tamper_probability+self.replay_probability>1:raise ValueError("control fault probabilities exceed 1")
        for k in ("direct_capacity","segment_capacity","ticks","target_deliveries"):integer(k,getattr(self,k),1)
        integer("initial_pairs",self.initial_pairs);integer("max depth",self.max_purification_depth)
        if self.initial_pairs>self.direct_capacity:raise ValueError("initial stock too large")
        if self.direct_capacity+self.segment_capacity>6 or 2*self.segment_capacity>6:raise ValueError("EQCP six-memory capacity exceeded")
        if self.route not in ("direct","relay","hybrid","pre_distributed"):raise ValueError("invalid route")
        if self.purification not in ("none","bit","phase","adaptive"):raise ValueError("invalid purification")
        if not isinstance(self.memory,Memory) or not isinstance(self.operations,Operations):raise ValueError("invalid memory/operation")
        if self.generation_overhead_s==0 and self.distance_km==0:raise ValueError("generation must take nonzero time")
    @property
    def one_way_s(self):return self.distance_km*1000/self.signal_speed_m_s

@dataclass
class Pair:
    id:int
    edge:str
    born:float
    w:np.ndarray
    depth:int=0

class ControlPlane:
    """In-process HMAC demonstration only, not production key management."""
    def __init__(self,key=b"EXP044-synthetic-test-key"):
        self.key=key;self.next_seq=0;self.last_accepted=-1
    def sign(self,action,ids):
        payload={"seq":self.next_seq,"action":action,"ids":list(ids)}
        self.next_seq+=1
        return payload,self.tag(payload)
    def tag(self,payload):
        raw=json.dumps(payload,sort_keys=True,separators=(",",":")).encode()
        return hmac.new(self.key,raw,hashlib.sha256).hexdigest()
    def accept(self,payload,tag,action,ids):
        if not isinstance(payload,dict) or set(payload)!={"seq","action","ids"} or type(payload["seq"]) is not int or not isinstance(tag,str):return False
        if not hmac.compare_digest(self.tag(payload),tag):return False
        if payload["action"]!=action or payload["ids"]!=list(ids):return False
        if payload["seq"]<=self.last_accepted:return False
        self.last_accepted=payload["seq"]
        return True

def link_prior(c,length_km):
    # Illustrative effective single-path optical transmission; not a
    # calibrated mid-point two-photon protocol.
    t=c.launch_success*10**(-c.alpha_db_km*length_km/10)
    f=(1-t)*c.false_herald
    h=t+f
    w=(t*werner(c.raw_fidelity)+f*np.full(4,.25))/h if h else np.full(4,.25)
    return {"true":t,"false":f,"herald":h,"weights":w}

def xor_swap(a,b,bit_error=0.,depol=0.):
    a=weights(a);b=weights(b)
    out=np.array([sum(a[j]*b[i^j] for j in range(4)) for i in range(4)])
    return pauli_weights(out,bit_error,bit_error,depol)

def age(item,now,c):
    if now<item.born-1e-9:raise ValueError("pair from future")
    t=max(0.,now-item.born)
    if c.memory.relaxation_s_inv==0:
        # Exact parity of two independent pure phase-flip channels.
        p=-math.expm1(-2*c.memory.pure_dephasing_s_inv*t)/2
        return (1-p)*item.w+p*item.w[[2,3,0,1]]
    return aged_weights(item.w,c.memory,t)

def choose_purification(c,a,b,duration):
    if c.purification=="none":return None
    bases=("bit","phase") if c.purification=="adaptive" else (c.purification,)
    op=replace(c.operations,round_s=duration,memory=c.memory)
    candidates=[(basis,parity_round(a,b,op,basis)) for basis in bases]
    candidates=[(basis,r) for basis,r in candidates if r["fidelity"] is not None and r["fidelity"]>max(a[0],b[0])+1e-9]
    if not candidates:return None
    # One-step expected fidelity gain, no hidden quantum-state observation.
    return max(candidates,key=lambda x:x[1]["acceptance"]*(x[1]["fidelity"]-max(a[0],b[0])))

@lru_cache(maxsize=4)
def remote_kraus(label):
    """Remote CNOT with one Bell pair, A→B, Z(a), X(b), classical feed-forward.
    Basis A,B,a,b. Four corrected outcome Kraus operators.
    """
    if label not in range(4):raise ValueError("invalid Bell label")
    p1=[k^2 if k&8 else k for k in range(16)]
    p2=[k^4 if k&1 else k for k in range(16)]
    ks=[]
    for m in (0,1):
        for n in (0,1):
            k=np.zeros((4,4),complex)
            for j in range(4):
                v=np.zeros(16,complex);v[4*j:4*j+4]=BELLS[label]
                v=v[p1].reshape(4,2,2)
                z=v[:,m,:].copy()
                if m:z=z[:,::-1]
                full=np.zeros((4,2,2),complex);full[:,m,:]=z
                full=full.ravel()[p2].reshape(4,2,2)
                out=(full[:,m,0]+(-1)**n*full[:,m,1])/math.sqrt(2)
                if n:out[2:]*=-1
                k[:,j]=out
            ks.append(k)
    return tuple(ks)

CNOT=np.eye(4,dtype=complex)[[0,1,3,2]]
def remote_cnot(r,w):
    r=np.asarray(r,complex)
    if r.shape!=(4,4):raise ValueError("two-qubit input required")
    return sum(p*k@r@k.conj().T for i,p in enumerate(weights(w)) for k in remote_kraus(i))

def distributed_fidelity(w,local_depol=0.):
    probability("local gate depolarization",local_depol)
    w=weights(w)
    fe=sum(p*sum(abs(np.trace(CNOT.conj().T@k))**2/16 for k in remote_kraus(i)) for i,p in enumerate(w))
    # Explicit extra surrogate for local implementation error on output.
    fe=(1-local_depol)*fe+local_depol/16
    return float((4*fe+1)/5)

def simulate(c=NetworkOps(),seed=229,trace=False):
    integer("seed",seed);rng=np.random.default_rng(seed)
    stocks={k:[] for k in ("AB","AR","RB")};length={"AB":c.distance_km,"AR":c.distance_km/2,"RB":c.distance_km/2}
    cap={"AB":c.direct_capacity,"AR":c.segment_capacity,"RB":c.segment_capacity}
    prior={k:link_prior(c,l) for k,l in length.items()}
    plane=ControlPlane();last=None;now=0.;serial=0;deliveries=[];events=[]
    counts={k:0 for k in ("attempts_AB","attempts_AR","attempts_RB","heralds_AB","heralds_AR","heralds_RB",
                          "expired","quality_discarded","swap_inputs","swaps","purification_inputs","purification_success","purification_reject",
                          "consumed_deliveries","control_rejected","control_accepted")}
    peak={"A":0,"B":0,"R":0}
    def birth(edge,w,depth=0):
        nonlocal serial
        p=Pair(serial,edge,now,weights(w),depth);serial+=1;stocks[edge].append(p);return p
    for _ in range(c.initial_pairs):birth("AB",werner(c.raw_fidelity))
    def prune():
        for edge in stocks:
            keep=[p for p in stocks[edge] if now-p.born<=c.max_age_s+1e-12]
            counts["expired"]+=len(stocks[edge])-len(keep);stocks[edge]=keep
    def auth(action,ids):
        nonlocal last
        payload,tag=plane.sign(action,ids)
        u=rng.random()
        if u<c.tamper_probability:
            payload={**payload,"action":"tampered"}
        elif u<c.tamper_probability+c.replay_probability and last is not None:
            payload,tag=last
        ok=plane.accept(payload,tag,action,ids)
        counts["control_accepted" if ok else "control_rejected"]+=1
        if ok:last=(payload,tag)
        return ok
    def take(p):stocks[p.edge].remove(p)
    def check_capacity():
        n={k:len(v) for k,v in stocks.items()}
        occ={"A":n["AB"]+n["AR"],"B":n["AB"]+n["RB"],"R":n["AR"]+n["RB"]}
        for k,v in occ.items():
            if v>6:raise RuntimeError("EQCP capacity exceeded")
            peak[k]=max(peak[k],v)
        for k,v in n.items():
            if v>cap[k]:raise RuntimeError("edge capacity exceeded")
    check_capacity()
    gen_dt=c.generation_overhead_s+2*c.one_way_s
    for tick in range(c.ticks):
        prune();action="idle";details={}
        ab=sorted(stocks["AB"],key=lambda p:age(p,now,c)[0],reverse=True)
        task="teleport" if len(deliveries)%2==0 else "remote_cnot"
        send_dt=c.delivery_s+c.one_way_s*(1 if task=="teleport" else 2) # bidirectional CNOT feedforward
        # Deliver only resources predicted to meet target at actual use time.
        usable=[p for p in ab if now+send_dt-p.born<=c.max_age_s+1e-12 and age(p,now+send_dt,c)[0]>=c.target_fidelity]
        if usable:
            p=usable[0];action="deliver";ids=[p.id]
            if auth(action,ids):
                w=age(p,now+send_dt,c);take(p);now+=send_dt
                counts["consumed_deliveries"]+=1
                # Each delivered pair consumed exactly once, alternate tasks.
                score=(2*w[0]+1)/3 if task=="teleport" else distributed_fidelity(w,c.operations.cnot_depolarization)
                deliveries.append({"pair_id":p.id,"time_s":now,"task":task,"bell_fidelity":float(w[0]),
                                   "average_operation_fidelity":float(score),"purification_depth":p.depth})
                details={"pair_id":p.id,"task":task,"bell_fidelity":float(w[0])}
            else:now+=gen_dt;action="auth_reject"
        else:
            # Check all eligible pairs for predicted one-step improvement.
            pur_dt=c.operations.round_s+2*c.one_way_s
            candidates=[]
            for i,p in enumerate(ab):
                for q in ab[i+1:]:
                    if max(p.depth,q.depth)>=c.max_purification_depth or now+pur_dt-min(p.born,q.born)>c.max_age_s:continue
                    decision=choose_purification(c,age(p,now,c),age(q,now,c),pur_dt)
                    if decision:
                        basis,r=decision
                        score=r["acceptance"]*(r["fidelity"]-max(age(p,now,c)[0],age(q,now,c)[0]))
                        candidates.append((score,p,q,basis,r))
            if candidates:
                _,p,q,basis,r=max(candidates,key=lambda x:x[0]);action="purify"
                if auth(action,[p.id,q.id]):
                    take(p);take(q);counts["purification_inputs"]+=2;now+=pur_dt
                    if rng.random()<r["acceptance"]:
                        counts["purification_success"]+=1
                        b=birth("AB",r["weights"],max(p.depth,q.depth)+1)
                        details={"basis":basis,"input_ids":[p.id,q.id],"output_id":b.id,"acceptance_probability":r["acceptance"],"accepted":True}
                    else:counts["purification_reject"]+=1;details={"basis":basis,"input_ids":[p.id,q.id],"acceptance_probability":r["acceptance"],"accepted":False}
                else:now+=gen_dt;action="auth_reject"
            elif c.route in ("relay","hybrid") and stocks["AR"] and stocks["RB"] and len(ab)<cap["AB"]:
                # Fuse precisely two distinct physical quantum-link resources.
                dt=c.swap_s+c.one_way_s/2
                left=[p for p in stocks["AR"] if now+dt-p.born<=c.max_age_s]
                right=[p for p in stocks["RB"] if now+dt-p.born<=c.max_age_s]
                if left and right:
                    p=max(left,key=lambda p:age(p,now+dt,c)[0]);q=max(right,key=lambda p:age(p,now+dt,c)[0])
                    action="swap"
                    if auth(action,[p.id,q.id]):
                        w=xor_swap(age(p,now+dt,c),age(q,now+dt,c),c.swap_bit_error,c.swap_depolarization)
                        take(p);take(q);counts["swap_inputs"]+=2;counts["swaps"]+=1;now+=dt
                        b=birth("AB",w);details={"input_ids":[p.id,q.id],"output_id":b.id}
                    else:now+=gen_dt;action="auth_reject"
            if action=="idle":
                # If a saturated AB stock can't meet fidelity and no beneficial
                # pair purification exists, discard one stale-quality resource.
                if len(ab)>=cap["AB"]:
                    p=min(ab,key=lambda p:age(p,now,c)[0]);take(p);counts["quality_discarded"]+=1
                edges={"direct":("AB",),"relay":("AR","RB"),"hybrid":("AB","AR","RB"),"pre_distributed":()}[c.route]
                chosen=[k for k in edges if len(stocks[k])<cap[k]]
                now+=gen_dt;action="generate" if chosen else "wait"
                generated=[]
                for edge in chosen:
                    counts["attempts_"+edge]+=1
                    if rng.random()<prior[edge]["herald"]:
                        counts["heralds_"+edge]+=1;generated.append(birth(edge,prior[edge]["weights"]).id)
                details={"edges":chosen,"generated_ids":generated}
        check_capacity()
        if trace:events.append({"tick":tick,"action":action,"time_s":now,"inventory":{k:len(v) for k,v in stocks.items()},**details})
        if len(deliveries)>=c.target_deliveries:break
    rem=sum(len(v) for v in stocks.values())
    heralds=sum(counts["heralds_"+e] for e in stocks)
    # Each successful swap or purification yields exactly one new pair.
    if c.initial_pairs+heralds+counts["swaps"]+counts["purification_success"]!=rem+counts["expired"]+counts["quality_discarded"]+counts["swap_inputs"]+counts["purification_inputs"]+counts["consumed_deliveries"]:
        raise RuntimeError("resource inventory does not balance")
    return {**counts,"completed":len(deliveries)==c.target_deliveries,"wall_s":now,"deliveries":deliveries,
            "delivered_count":len(deliveries),"remaining_pairs":rem,"peak_roles":peak,
            "quantum_link_attempts":sum(counts["attempts_"+k] for k in stocks),"events":events,
            "final_inventory":[{"id":p.id,"edge":p.edge,"born_s":p.born,"depth":p.depth,"estimated_fidelity":float(age(p,now,c)[0])} for stock in stocks.values() for p in stock]}

def run(output_dir=Path("results/EXP-044"),trials=80,seed=229):
    integer("trials",trials,2);integer("seed",seed)
    dest=Path(output_dir);dest.mkdir(parents=True,exist_ok=True)
    base=NetworkOps()
    configs={"direct":replace(base,route="direct"),"relay":replace(base,route="relay"),
             "hybrid":base,"no_purification":replace(base,purification="none"),
             "authenticated_faults":replace(base,tamper_probability=.05,replay_probability=.05),
             "predistributed_only":replace(base,route="pre_distributed",initial_pairs=3,target_fidelity=.85),
             "long_distance":replace(base,distance_km=500),
             "short_link":replace(base,distance_km=40)}
    result={"status":"EPC network inventory sensitivity; no physical link or security deployment",
            "reference_memory":REFERENCE,"cases":{}}
    rows=[]
    print("EXP-044: EQCP purification, finite quantum-link supply, EQCMP and EQP delivery")
    for name,c in configs.items():
        runs=[simulate(c,seed+i) for i in range(trials)]
        d=[q for r in runs for q in r["deliveries"]]
        summ={"trials":trials,"completion_fraction":float(np.mean([r["completed"] for r in runs])),
              "mean_deliveries":float(np.mean([r["delivered_count"] for r in runs])),
              "mean_wall_s":float(np.mean([r["wall_s"] for r in runs])),
              "mean_quantum_link_attempts":float(np.mean([r["quantum_link_attempts"] for r in runs])),
              "mean_control_rejected":float(np.mean([r["control_rejected"] for r in runs])),
              "mean_purification_inputs":float(np.mean([r["purification_inputs"] for r in runs])),
              "mean_swaps":float(np.mean([r["swaps"] for r in runs])),
              "mean_bell_fidelity":float(np.mean([q["bell_fidelity"] for q in d])) if d else None,
              "mean_teleport_fidelity":float(np.mean([q["average_operation_fidelity"] for q in d if q["task"]=="teleport"])) if any(q["task"]=="teleport" for q in d) else None,
              "mean_remote_cnot_fidelity":float(np.mean([q["average_operation_fidelity"] for q in d if q["task"]=="remote_cnot"])) if any(q["task"]=="remote_cnot" for q in d) else None,
              "delivery_rate_proxy_hz":sum(r["delivered_count"] for r in runs)/sum(r["wall_s"] for r in runs)}
        result["cases"][name]={"config":asdict(c),"summary":summ,"example":simulate(c,seed,True)}
        print(f"{name:24s} deliveries={summ['mean_deliveries']:.3f} complete={summ['completion_fraction']:.3f} quantum_attempts={summ['mean_quantum_link_attempts']:.2f} F={summ['mean_bell_fidelity']}")
        for i,r in enumerate(runs):rows.append({"case":name,"trial":i,**{k:v for k,v in r.items() if k not in ("deliveries","events")}})
    (dest/"network_operations_summary.json").write_text(json.dumps(result,indent=2,allow_nan=False),encoding="utf-8")
    with (dest/"network_operations_trials.csv").open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    print("Saved",dest)
    return result

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir",type=Path,default=Path("results/EXP-044"))
    parser.add_argument("--trials",type=int,default=80)
    parser.add_argument("--seed",type=int,default=229)
    args=parser.parse_args();run(args.output_dir,args.trials,args.seed)
