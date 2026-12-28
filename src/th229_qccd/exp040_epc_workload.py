"""EXP-040: rolling two-qubit EPC workload with finite re-used memory roles."""
from __future__ import annotations
import argparse,csv,json,math
from dataclasses import dataclass,asdict,replace
from pathlib import Path
import numpy as np
from .exp021_sidebands import integer,nonnegative
from .exp024_receiver import probability
from .exp025_teleportation import memory_factors,local_idle,teleport_channel,Memory
from .exp026_resource_bank import Bank,Resource,ResourceModel,eligible
from .exp038_chain_junction import SPECIES,ENCODING
from .exp039_advanced_rb import (Settings,primitive_channels,unitary,superop,
                                  local_pair_channel,direct_metrics,GATES,I,I4)
from .exp022_entanglement import X

T=np.diag([1,np.exp(1j*math.pi/4)])
IDEALS=(*GATES,np.kron(T,I),np.kron(I,T),np.kron(X,I),np.kron(I,X))
NAMES=("H0","H1","S0","S1","MS","T0","T1","X0","X1")
# Every block uses the same logical register. Includes non-Clifford T.
PATTERN=((0,4,6),(1,5,4),(7,6,3),(4,0,5))
BELL=np.array([1,0,0,1j],complex)/math.sqrt(2)

@dataclass(frozen=True)
class Workload:
    bank:Bank=Bank(capacity=6,workers=4,commit_workers=2,requests=1,
                   warmup_slots=3,deadline_slots=20,minimum_quality=.95,policy="freshest")
    control:Settings=Settings()
    segments:int=4
    memory_sites:int=3
    reset_slots:int=1
    common_static_hz:float=0.
    site_static_hz:float=0.
    ideal_gates:bool=False
    ideal_interface:bool=False
    ideal_idle:bool=False
    def __post_init__(self):
        if not isinstance(self.bank,Bank) or not isinstance(self.control,Settings):raise ValueError("invalid model")
        integer("segments",self.segments,1);integer("memory_sites",self.memory_sites,2)
        integer("reset_slots",self.reset_slots)
        for k in ("common_static_hz","site_static_hz"):nonnegative(k,getattr(self,k))
        if self.bank.commit_workers<2:raise ValueError("two parallel commitment workers required")
        for k in ("ideal_gates","ideal_interface","ideal_idle"):
            if not isinstance(getattr(self,k),bool):raise ValueError("ideal flags must be bool")

def workload(c):
    return tuple(PATTERN[i%len(PATTERN)] for i in range(c.segments))

def gate_model(c):
    ch,t=primitive_channels(c.control)
    # T is an ideal virtual Z phase, same assumption as S.
    ch.extend([unitary(IDEALS[5]),unitary(IDEALS[6])]);t.extend([0.,0.])
    # X = H S^2 H; retain H pulse loss and time, including noise.
    for side in (0,1):
        z=ch[2+side]@ch[2+side]
        ch.append(ch[side]@z@ch[side]);t.append(2*t[side])
    if c.ideal_gates:ch=[unitary(u) for u in IDEALS]
    return ch,t

def target_unitary(blocks):
    u=I4.copy()
    for block in blocks:
        for i in block:u=IDEALS[i]@u
    return u

def idle_map(c,seconds,offset):
    if c.ideal_idle:b=coh=1.
    else:b,coh=memory_factors(c.bank.protocol.data_memory,seconds)
    # Frequency shift sign convention: basis |1> acquires -2pi f t.
    u=np.diag(np.exp(-2j*math.pi*seconds*np.array([0,offset[1],offset[0],sum(offset)])))
    return superop(lambda r:u@local_idle(local_idle(r,b,coh,0),b,coh,1)@u.conj().T)

def phase_map(seconds,offset):
    return unitary(np.diag(np.exp(-2j*math.pi*seconds*np.array([0,offset[1],offset[0],sum(offset)]))))

def transfer_map(weights):
    return local_pair_channel(*[superop(lambda r,w=w:teleport_channel(r,w),2) for w in weights])

def schedule(c,model,times,seed=229):
    """Continue finite stock across blocks; no copy/retry after commitment.
    Gate loss is separately weighted by exact channels on this planned branch.
    """
    integer("seed",seed)
    rng=np.random.default_rng(seed);bank=c.bank;p=bank.protocol;slot_s=model.slot_s
    stock=[];slot=0;site=0;ready=[0]*c.memory_sites;visits=[0];events=[]
    counts={k:0 for k in ("attempts","true_heralds","false_heralds","expired","quality_discarded",
                          "consumed","flagged","false_delivered","resets_started","reuses","completed_blocks","handoffs")}
    max_stock=0;wait_slots=0;generation_slots=0
    def prune():
        nonlocal stock
        keep=[]
        for r in stock:
            if slot-r.born>bank.max_age_slots:counts["expired"]+=1
            elif not c.ideal_interface and not eligible(model,slot-r.born):counts["quality_discarded"]+=1
            else:keep.append(r)
        stock=keep
    def advance(generate):
        nonlocal slot,max_stock,generation_slots
        prune()
        if generate:
            n=min(bank.workers,bank.capacity-len(stock))
            if bank.replenish=="on_demand":n=min(n,max(0,2-len(stock)))
            generation_slots+=int(n>0)
            for _ in range(n):
                counts["attempts"]+=1;u=rng.random()
                if c.ideal_interface or u<model.true:
                    stock.append(Resource(slot+1,True));counts["true_heralds"]+=1
                elif u<model.herald:
                    stock.append(Resource(slot+1,False));counts["false_heralds"]+=1
        slot+=1;max_stock=max(max_stock,len(stock))
    def idle_slots(n,gen,reason):
        if n:events.append({"kind":"idle","site":site,"time_s":n*slot_s,"reason":reason})
        for _ in range(n):advance(gen)
    idle_slots(bank.warmup_slots,bank.replenish=="proactive","warmup")
    outcome="complete"
    for k,block in enumerate(workload(c)):
        total=sum(times[i] for i in block)
        slots=int(math.ceil(total/slot_s-1e-12))
        events.append({"kind":"gates","site":site,"block":k,"gates":list(block),"time_s":total})
        counts["completed_blocks"]+=1
        for _ in range(slots):advance(bank.replenish=="proactive" and k<c.segments-1)
        padding=max(0.,slots*slot_s-total)
        if padding:events.append({"kind":"idle","site":site,"time_s":padding,"reason":"slot_padding"})
        if k==c.segments-1:break
        dest=(site+1)%c.memory_sites
        waited=0;prune()
        while (len(stock)<2 or slot<ready[dest]) and waited<bank.deadline_slots:
            idle_slots(1,True,"precommit_wait");waited+=1;wait_slots+=1;prune()
        if len(stock)<2 or slot<ready[dest]:
            outcome="precommit_timeout";break
        # both resources reserved at one boundary; no latent label in choice.
        chosen=sorted(stock,key=lambda r:r.born,reverse=bank.policy=="freshest")[:2]
        for r in chosen:stock.remove(r)
        counts["consumed"]+=2
        flags=[False if c.ideal_interface else ((not r.true and rng.random()>=p.false_resource_output_fraction)
                                                or rng.random()<p.postcommit_erasure) for r in chosen]
        counts["flagged"]+=sum(flags);counts["false_delivered"]+=sum(not r.true and not f for r,f in zip(chosen,flags))
        ages=[slot-r.born for r in chosen]
        # Entire commit slot is exclusive; generation does not overlap Bell operation.
        events.append({"kind":"handoff","site":site,"destination":dest,"time_s":p.commit_s,
                       "ages":ages,"true":[r.true for r in chosen],"flags":flags})
        advance(False)
        if any(flags):
            events.append({"kind":"idle","site":site,"time_s":slot_s-p.commit_s,"reason":"abort_resolution"})
            outcome="postcommit_erasure";break
        counts["handoffs"]+=1;counts["resets_started"]+=1
        ready[site]=slot+c.reset_slots
        if dest in visits:counts["reuses"]+=1
        site=dest;visits.append(site)
        if slot_s>p.commit_s:events.append({"kind":"idle","site":site,"time_s":slot_s-p.commit_s,"reason":"commit_padding"})
    prune()
    if counts["true_heralds"]+counts["false_heralds"]!=counts["consumed"]+counts["expired"]+counts["quality_discarded"]+len(stock):
        raise RuntimeError("resource conservation failure")
    return {**counts,"outcome":outcome,"events":events,"sites_visited":visits,
            "stock_remaining":len(stock),"peak_stock":max_stock,"wall_s":slot*slot_s,
            "wait_slots":wait_slots,"generation_slots":generation_slots,"slot_s":slot_s}

def offsets(c,seed):
    rng=np.random.default_rng(seed)
    common=rng.normal(0,c.common_static_hz)
    return common+rng.normal(0,c.site_static_hz,(c.memory_sites,2))

def propagate(c,model,plan,ch,times,offset,stationary=False):
    """Exact logical superoperator for the supplied no-flag branch.
    Stationary matched uses same timeline but no physical transfers.
    """
    if plan["outcome"]!="complete":return None
    op=np.eye(16,dtype=complex)
    cache={}
    def idle(t,site):
        k=(t,site)
        if k not in cache:cache[k]=idle_map(c,t,offset[site])
        return cache[k]
    for event in plan["events"]:
        site=0 if stationary else event["site"]
        t=event["time_s"]
        if event["kind"]=="idle":op=idle(t,site)@op
        elif event["kind"]=="gates":
            for i in event["gates"]:
                # Markov gate dynamics already included; quasi-static detuning
                # lumped as phase after each gate, not double-counted idle.
                op=phase_map(times[i],offset[site])@ch[i]@op
        elif event["kind"]=="handoff":
            op=idle(t,site)@op
            if not stationary:
                weights=[np.array([1.,0,0,0]) if c.ideal_interface else
                         model.weights(a) if true else np.full(4,.25)
                         for a,true in zip(event["ages"],event["true"])]
                op=transfer_map(weights)@op
    return op

def fastest(c,ch,times,offset):
    op=np.eye(16,dtype=complex);elapsed=0.
    for block in workload(c):
        for i in block:
            op=phase_map(times[i],offset[0])@ch[i]@op;elapsed+=times[i]
    return op,elapsed

def metrics(op,target,input_state=BELL):
    if op is None:return {"survival":0.,"unconditional_state_fidelity":0.,"conditional_state_fidelity":None,
                          "unconditional_average_fidelity":0.,"average_survival":0.}
    psi=np.array(input_state,complex)
    if psi.shape!=(4,) or not np.isclose(np.vdot(psi,psi),1):raise ValueError("normalized two-qubit state required")
    rho=np.outer(psi,psi.conj())
    out=(op@rho.ravel()).reshape(4,4);ideal=target@psi
    survival=float(np.clip(np.trace(out).real,0,1))
    fidelity=float(np.clip(np.vdot(ideal,out@ideal).real,0,survival))
    d=direct_metrics(np.array([target]),np.array([op]))
    return {"survival":survival,"unconditional_state_fidelity":fidelity,
            "conditional_state_fidelity":fidelity/survival if survival>0 else None,
            "unconditional_average_fidelity":d["mean_unconditional_fidelity"],
            "average_survival":d["mean_survival"]}

def trial(c,model,ch,times,seed):
    plan=schedule(c,model,times,seed);off=offsets(c,seed+1000003)
    target=target_unitary(workload(c))
    roll=metrics(propagate(c,model,plan,ch,times,off),target)
    matched=metrics(propagate(c,model,plan,ch,times,off,True),target) if plan["outcome"]=="complete" else None
    fast,t=fastest(c,ch,times,off)
    return {**{k:v for k,v in plan.items() if k!="events"},"rolling":roll,
            "stationary_matched":matched,"stationary_fast":metrics(fast,target),"stationary_fast_s":t}

def summarize(rows):
    n=len(rows);complete=[r for r in rows if r["outcome"]=="complete"]
    def avg(k):return float(np.mean([r[k] for r in rows]))
    def aggregate(key,selection):
        if not selection:return None
        vals=[r[key] for r in selection];s=float(np.mean([v["survival"] for v in vals]))
        y=np.array([v["unconditional_state_fidelity"] for v in vals]);f=float(y.mean())
        return {"survival":s,"unconditional_state_fidelity":f,"conditional_state_fidelity":f/s if s>0 else None,
                "unconditional_average_fidelity":float(np.mean([v["unconditional_average_fidelity"] for v in vals])),
                "state_fidelity_sem":float(y.std(ddof=1)/math.sqrt(len(y))) if len(y)>1 else None}
    roll=aggregate("rolling",rows)
    wall=avg("wall_s")
    paired=np.array([r["rolling"]["unconditional_state_fidelity"]-r["stationary_matched"]["unconditional_state_fidelity"] for r in complete])
    return {"trials":n,"completed_schedules":len(complete),"schedule_completion_probability":len(complete)/n,
            "timeouts":sum(r["outcome"]=="precommit_timeout" for r in rows),
            "postcommit_aborts":sum(r["outcome"]=="postcommit_erasure" for r in rows),
            "mean_planned_wall_s":wall,"mean_completed_wall_s":float(np.mean([r["wall_s"] for r in complete])) if complete else None,
            "mean_fast_stationary_s":avg("stationary_fast_s"),"mean_attempts":avg("attempts"),"mean_consumed":avg("consumed"),
            "mean_handoffs":avg("handoffs"),"mean_resets_started":avg("resets_started"),"mean_reuses":avg("reuses"),
            "mean_wait_slots":avg("wait_slots"),"peak_stock":max(r["peak_stock"] for r in rows),
            "rolling_all":roll,"rolling_on_completed_schedules":aggregate("rolling",complete),
            "stationary_matched_on_completed_schedules":aggregate("stationary_matched",complete),
            "stationary_fast_all":aggregate("stationary_fast",rows),
            "paired_rolling_minus_matched_fidelity":float(paired.mean()) if len(paired) else None,
            "paired_difference_sem":float(paired.std(ddof=1)/math.sqrt(len(paired))) if len(paired)>1 else None,
            "fidelity_weighted_output_rate_proxy_hz":roll["unconditional_state_fidelity"]/wall if wall>0 else None,
            "valid_output_rate_proxy_hz":roll["survival"]/wall if wall>0 else None}

def run(output_dir=Path("results/EXP-040"),trials=100,seed=229):
    integer("trials",trials,2);integer("seed",seed)
    dest=Path(output_dir);dest.mkdir(parents=True,exist_ok=True)
    base=Workload();ideal=replace(base,ideal_interface=True,ideal_gates=True,ideal_idle=True)
    # Isolate noise-correlation effect under ideal gates/link, not a device prediction.
    configs={"inherited_physical":base,"on_demand":replace(base,bank=replace(base.bank,replenish="on_demand",warmup_slots=0)),
             "two_sites":replace(base,memory_sites=2),"ideal_limit":ideal,
             "independent_static_proxy":replace(ideal,site_static_hz=.5),
             "common_static_proxy":replace(ideal,common_static_hz=.5),
             "markov_only_proxy":replace(ideal,ideal_idle=False)}
    result={"species":SPECIES,"encoding":ENCODING,"status":"two-logical-qubit EPC role-ring workload; model assumptions not device calibration",
            "seed":seed,"trials_per_case":trials,"cases":{}}
    print("EXP-040: 229Th3+ EPC rolling entangled register workload")
    rows=[]
    for name,c in configs.items():
        model=ResourceModel(c.bank);ch,times=gate_model(c)
        runs=[trial(c,model,ch,times,seed+i) for i in range(trials)]
        summary=summarize(runs)
        result["cases"][name]={"config":asdict(c),"summary":summary,
            "logical_gate_blocks":[[NAMES[i] for i in b] for b in workload(c)],
            "example_plan":schedule(c,model,times,seed),"true_herald_probability":model.true,
            "false_herald_probability":model.false,"reserved_data_role_ions":2*c.memory_sites,
            "bank_memory_ion_capacity":2*c.bank.capacity,
            "minimum_modeled_memory_roles":2*c.memory_sites+2*c.bank.capacity}
        print(f"{name:26s} complete={summary['schedule_completion_probability']:.3f}  "
              f"rolling_F={summary['rolling_all']['unconditional_state_fidelity']:.6g}  "
              f"stationary_F={summary['stationary_fast_all']['unconditional_state_fidelity']:.6g}  "
              f"wall={summary['mean_planned_wall_s']:.5f}s reuse={summary['mean_reuses']:.2f}")
        for i,r in enumerate(runs):
            flat={k:v for k,v in r.items() if k not in ("rolling","stationary_matched","stationary_fast")}
            for k in ("rolling","stationary_matched","stationary_fast"):
                fields=r[k] or {f:None for f in r["rolling"]}
                flat.update({k+"_"+f:v for f,v in fields.items()})
            rows.append({"case":name,"trial":i,**flat})
    (dest/"epc_workload_summary.json").write_text(json.dumps(result,indent=2,allow_nan=False),encoding="utf-8")
    with (dest/"epc_workload_trials.csv").open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    print("Saved",dest)
    return result

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir",type=Path,default=Path("results/EXP-040"))
    parser.add_argument("--trials",type=int,default=100)
    parser.add_argument("--seed",type=int,default=229)
    args=parser.parse_args()
    run(args.output_dir,args.trials,args.seed)
