"""EXP-026: finite heralded Bell-resource bank, scheduling and aging.

Slot-based stochastic simulation for the proposed Th2293+ QCCD/EPC
interface. Heralds and hardware parallelism are assumed, not demonstrated.
"""
from __future__ import annotations
import argparse
import csv
import json
import math
from dataclasses import asdict, dataclass, replace
from pathlib import Path

import numpy as np

from .exp021_sidebands import integer
from .exp024_receiver import Link, Transfer, evaluate as evaluate_link, probability
from .exp025_teleportation import (
    Protocol, Memory, resource_from_gram, herald_rates, memory_factors,
    local_idle, bell_weights, pauli_weights,
)


@dataclass(frozen=True)
class Bank:
    protocol: Protocol=Protocol()
    capacity: int=4
    workers: int=2
    commit_workers: int=1
    requests: int=100
    arrival_interval_slots: int=3
    deadline_slots: int=10
    warmup_slots: int=10
    max_age_slots: int=20
    minimum_quality: float=.95
    policy: str="fifo"
    replenish: str="proactive"

    def __post_init__(self):
        if not isinstance(self.protocol,Protocol): raise ValueError("protocol must be Protocol")
        for field in ("capacity","workers","commit_workers","requests","arrival_interval_slots"):
            integer(field,getattr(self,field),1)
        for field in ("deadline_slots","warmup_slots","max_age_slots"):
            integer(field,getattr(self,field),0)
        probability("minimum_quality",self.minimum_quality)
        if self.policy not in ("fifo","freshest"): raise ValueError("invalid policy")
        if self.replenish not in ("proactive","on_demand"): raise ValueError("invalid replenishment")


@dataclass(frozen=True)
class Resource:
    born: int
    true: bool  # latent simulator ground truth; never used by scheduler


def average_fidelity(weights,b=1.,c=1.):
    """Identity-target Pauli channel following amplitude damping/dephasing."""
    probability("b",b);probability("c",c)
    if c*c>b+1e-12: raise ValueError("invalid memory factors")
    w=np.asarray(weights,float)
    if w.shape!=(4,) or np.min(w)<-1e-12 or not np.isclose(w.sum(),1):
        raise ValueError("invalid Pauli weights")
    i,x,z,y=w
    return float((3+c*(i+x-z-y)+c*(i-x-z+y)+b*(i-x+z-y))/6)


class ResourceModel:
    """All quality estimates use only shared model priors and resource age."""
    def __init__(self,config,link_result=None):
        self.config=config
        p=config.protocol
        result=evaluate_link(p.link) if link_result is None else link_result
        raw=resource_from_gram(result["gram"])
        self.p=min(1.,max(0.,float(np.trace(raw).real)))
        self.true,self.false,self.herald=herald_rates(self.p,p.true_herald_efficiency,p.false_herald_probability)
        self.raw=raw/self.p if self.p>0 else None
        self.slot_s=1/result["metrics"]["attempt_rate_upper_bound_hz"]+p.attempt_overhead_s+p.resource_hold_s
        if p.commit_s>self.slot_s: raise ValueError("commit duration exceeds slot")
        self.cache={}
        self.true_given_herald=self.true/self.herald if self.herald else 0.
        self.false_given_herald=self.false/self.herald if self.herald else 0.

    def weights(self,age):
        integer("age",age,0)
        if age not in self.cache:
            p=self.config.protocol
            if self.raw is None:
                w=np.full(4,.25)
            else:
                # Fixed resource hold is included in the preparation slot;
                # age zero still includes that hold. Both memory halves age.
                b,c=memory_factors(p.resource_memory,p.resource_hold_s+age*self.slot_s)
                r=local_idle(local_idle(self.raw,b,c,0),b,c,1)
                w=pauli_weights(bell_weights(r),p.x_bit_error,p.z_bit_error,p.local_depolarizing_probability)
            self.cache[age]=w
        return self.cache[age]

    def quality(self,age):
        """Prior expected fidelity of delivery at age, before data idle noise.

        Non-oracular: true/false latent state is unknown. The denominator
        conditions on a valid-dimensional destination, not on a real Bell pair.
        """
        t=self.true_given_herald
        f=self.false_given_herald*self.config.protocol.false_resource_output_fraction
        if t+f==0: return 0.
        return (t*average_fidelity(self.weights(age))+f*.5)/(t+f)


def eligible(model,age):
    cfg=model.config
    return age<=cfg.max_age_slots and model.quality(age)+1e-12>=cfg.minimum_quality


def select_resource(resources,policy):
    """Only known creation time is used. Stable tie order."""
    if policy not in ("fifo","freshest"): raise ValueError("invalid policy")
    if not resources: raise ValueError("empty bank")
    idx=min if policy=="fifo" else max
    return idx(range(len(resources)),key=lambda i:resources[i].born)


def simulate(config=Bank(),seed=2601,link_result=None,model=None,trace=False):
    integer("seed",seed,0)
    m=ResourceModel(config,link_result) if model is None else model
    if m.config!=config: raise ValueError("model configuration mismatch")
    p=config.protocol
    rng=np.random.default_rng(seed)
    stock=[];queue=[];events=[];timeline=[]
    counts={k:0 for k in ("attempts","true_heralds","false_heralds","expired","quality_discarded",
                          "commits","true_commits","false_commits","true_deliveries","false_deliveries",
                          "postcommit_failures","timeouts","immediate_commits")}
    arrivals=0;fidelity_sum=0.;wait_sum=0.;age_sum=0.;occupied=0;peak=0
    first=config.warmup_slots
    last=first+(config.requests-1)*config.arrival_interval_slots
    horizon=last+config.deadline_slots+1
    for slot in range(horizon):
        # (1) Previously reserved attempts have completed; remove stale stock.
        keep=[]
        for item in stock:
            age=slot-item.born
            if age>config.max_age_slots:counts["expired"]+=1
            elif not eligible(m,age):counts["quality_discarded"]+=1
            else:keep.append(item)
        stock=keep
        # (2) Periodic arrivals; oldest request served first.
        if first<=slot<=last and (slot-first)%config.arrival_interval_slots==0:
            queue.append((arrivals,slot));arrivals+=1
        occupied+=len(stock);peak=max(peak,len(stock))
        # (3) Commit only with an available resource (one use per resource).
        for _ in range(min(len(stock),len(queue),config.commit_workers)):
            rid,born=queue.pop(0)
            item=stock.pop(select_resource(stock,config.policy))
            age=slot-item.born;wait=slot-born
            counts["commits"]+=1;counts["immediate_commits"]+=int(wait==0)
            counts["true_commits" if item.true else "false_commits"]+=1
            age_sum+=age*m.slot_s;wait_sum+=wait*m.slot_s
            f=None
            # Actual ground truth affects only outcomes AFTER the allocation.
            if not item.true and rng.random()>=p.false_resource_output_fraction:
                outcome="postcommit_failure"
            elif rng.random()<p.postcommit_erasure:
                outcome="postcommit_failure"
            elif item.true:
                outcome="true_delivery"
                b,c=memory_factors(p.data_memory,wait*m.slot_s+p.commit_s)
                f=average_fidelity(m.weights(age),b,c)
            else:
                outcome="false_delivery";f=.5
            if outcome=="postcommit_failure":counts["postcommit_failures"]+=1
            else:
                counts["true_deliveries" if item.true else "false_deliveries"]+=1
                fidelity_sum+=f
            events.append({"request":rid,"arrival_slot":born,"end_slot":slot,"waiting_s":wait*m.slot_s,
                           "resource_age_s":age*m.slot_s,"estimated_resource_quality":m.quality(age),
                           "outcome":outcome,"delivery_fidelity":f,"source_retained_fidelity":None})
        # (4) A deadline includes its final eligible slot. Timeouts never commit.
        pending=[]
        for rid,born in queue:
            wait=slot-born
            if wait>=config.deadline_slots:
                counts["timeouts"]+=1;wait_sum+=wait*m.slot_s
                b,c=memory_factors(p.data_memory,wait*m.slot_s)
                events.append({"request":rid,"arrival_slot":born,"end_slot":slot,"waiting_s":wait*m.slot_s,
                               "resource_age_s":None,"estimated_resource_quality":None,
                               "outcome":"timeout","delivery_fidelity":None,
                               "source_retained_fidelity":average_fidelity([1,0,0,0],b,c)})
            else:pending.append((rid,born))
        queue=pending
        done=arrivals==config.requests and not queue
        # (5) Reserve empty memory slots for generation in parallel.
        # A successful pair becomes available at the NEXT slot boundary.
        launched=0
        if not done and (config.replenish=="proactive" or queue):
            launched=min(config.workers,config.capacity-len(stock))
            if config.replenish=="on_demand": launched=min(launched,len(queue))
            for _ in range(launched):
                counts["attempts"]+=1
                u=rng.random()
                if u<m.true:
                    stock.append(Resource(slot+1,True));counts["true_heralds"]+=1
                elif u<m.herald:
                    stock.append(Resource(slot+1,False));counts["false_heralds"]+=1
        if trace:
            timeline.append({"slot":slot,"time_s":slot*m.slot_s,"ready_at_next_boundary":len(stock),
                             "pending_requests":len(queue),"launched":launched,
                             "cumulative_commits":counts["commits"],"cumulative_timeouts":counts["timeouts"]})
        if len(stock)>config.capacity:raise RuntimeError("bank overflow")
        if done:break
    else:raise RuntimeError("simulation did not finish")
    delivered=counts["true_deliveries"]+counts["false_deliveries"]
    heralds=counts["true_heralds"]+counts["false_heralds"]
    if heralds!=counts["commits"]+counts["expired"]+counts["quality_discarded"]+len(stock):
        raise RuntimeError("resource balance failed")
    if len(events)!=config.requests or delivered+counts["postcommit_failures"]+counts["timeouts"]!=config.requests:
        raise RuntimeError("request balance failed")
    # Count through end of final operation; include warm-up in wall time.
    last_completion=max(e["end_slot"]*m.slot_s+(p.commit_s if e["outcome"]!="timeout" else 0.) for e in events)
    # Rate denominator has at least one slot, even for an immediate timeout.
    elapsed=max(m.slot_s,last_completion)
    workload_elapsed=max(m.slot_s,last_completion-first*m.slot_s)
    timeout_f=[e["source_retained_fidelity"] for e in events if e["outcome"]=="timeout"]
    metrics={**counts,"requests":config.requests,"end_stock":len(stock),"slot_s":m.slot_s,
             "link_success":m.p,"herald_probability":m.herald,"planned_demand_rate_hz":1/(config.arrival_interval_slots*m.slot_s),
             "max_raw_generation_rate_hz":min(config.workers,config.capacity)*m.herald/m.slot_s,
             "delivery_fraction":delivered/config.requests,"true_delivery_fraction":counts["true_deliveries"]/config.requests,
             "timeout_fraction":counts["timeouts"]/config.requests,
             "immediate_commit_fraction":counts["immediate_commits"]/config.requests,
             "conditional_delivery_fidelity":fidelity_sum/delivered if delivered else None,
             "unconditional_destination_fidelity":fidelity_sum/config.requests,
             "timeout_source_fidelity":float(np.mean(timeout_f)) if timeout_f else None,
             "mean_wait_s":wait_sum/config.requests,
             "mean_committed_resource_age_s":age_sum/counts["commits"] if counts["commits"] else None,
             "mean_ready_stock":occupied/(slot+1),"peak_ready_stock":peak,
             "wall_elapsed_s":elapsed,"workload_elapsed_s":workload_elapsed,
             "delivery_rate_including_warmup_hz":delivered/elapsed,
             "attempts_per_delivery":counts["attempts"]/delivered if delivered else None}
    return {"metrics":metrics,"events":events,"timeline":timeline}


def replicate(config=Bank(),runs=20,seed=2601):
    integer("runs",runs,1);integer("seed",seed,0)
    m=ResourceModel(config)
    results=[simulate(config,seed+i,model=m)["metrics"] for i in range(runs)]
    means={}
    for key in results[0]:
        vals=[r[key] for r in results if r[key] is not None]
        means[key]=float(np.mean(vals)) if vals else None
    keys=("delivery_fraction","immediate_commit_fraction","mean_wait_s","conditional_delivery_fidelity",
          "unconditional_destination_fidelity","delivery_rate_including_warmup_hz")
    stats={}
    for key in keys:
        vals=[r[key] for r in results if r[key] is not None]
        if not vals:stats[key]={"mean":None,"sd":None,"standard_error":None,"runs_defined":0};continue
        sd=float(np.std(vals,ddof=1)) if len(vals)>1 else None
        stats[key]={"mean":float(np.mean(vals)),"sd":sd,"standard_error":sd/math.sqrt(len(vals)) if sd is not None else None,
                    "runs_defined":len(vals)}
    # Pooled per-request delivery fidelity (rather than averaging per-run)
    total_deliveries=sum(r["true_deliveries"]+r["false_deliveries"] for r in results)
    means["pooled_conditional_delivery_fidelity"]=sum(r["unconditional_destination_fidelity"]*r["requests"] for r in results)/total_deliveries if total_deliveries else None
    return {"means":means,"statistics":stats,"replicates":results}


def write_csv(path,rows):
    with path.open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)


def run(output_dir=Path("results/EXP-026"),runs=20,seed=2601):
    dest=Path(output_dir);dest.mkdir(parents=True,exist_ok=True)
    base=Bank()
    cases={
        "on_demand_serial":replace(base,capacity=1,workers=1,replenish="on_demand",warmup_slots=0),
        "serial_proactive":replace(base,capacity=4,workers=1),
        "nominal_parallel_fifo":base,
        "parallel_freshest":replace(base,policy="freshest"),
        "parallel_4_workers":replace(base,capacity=8,workers=4),
        "capacity_1":replace(base,capacity=1),
        "capacity_8":replace(base,capacity=8),
        "no_warmup":replace(base,warmup_slots=0),
        "high_demand":replace(base,arrival_interval_slots=1),
        "low_demand":replace(base,arrival_interval_slots=10),
        "tight_deadline":replace(base,deadline_slots=1),
        "strict_quality":replace(base,minimum_quality=.985),
        "short_lifetime":replace(base,max_age_slots=2),
        "fast_resource_dephasing":replace(base,protocol=replace(base.protocol,resource_memory=Memory(0,10.))),
        "false_herald_5pct":replace(base,protocol=replace(base.protocol,false_herald_probability=.05)),
        "lossy_link":replace(base,protocol=replace(base.protocol,link=Transfer(Link(transmission=.1),Link(transmission=.1)))),
    }
    summary={"status":"theoretical independent slotted resource bank; not physical parallel hardware validation",
             "runs_per_case":runs,"seed_start":seed,"cases":{},"capacity_worker_sweep":[]}
    rows=[]
    print("EXP-026: Heralded Bell resource bank, parallel replenishment and aging")
    for label,cfg in cases.items():
        r=replicate(cfg,runs,seed);m=r["means"]
        summary["cases"][label]={"config":asdict(cfg),**r}
        rows.append({"case":label,**m})
        f=m["pooled_conditional_delivery_fidelity"]
        print(f"{label:30s} delivery={m['delivery_fraction']:.5f} ready={m['immediate_commit_fraction']:.5f} wait={m['mean_wait_s']*1e3:.2f} ms F_cond={f if f is not None else 'n/a'}")
    for capacity in (1,2,4,8):
        for workers in (1,2,4):
            cfg=replace(base,capacity=capacity,workers=workers)
            r=replicate(cfg,runs,seed)["means"]
            summary["capacity_worker_sweep"].append({"capacity":capacity,"workers":workers,**r})
    trace=simulate(base,seed,trace=True)
    write_csv(dest/"bank_cases.csv",rows)
    write_csv(dest/"capacity_worker_sweep.csv",summary["capacity_worker_sweep"])
    write_csv(dest/"nominal_requests.csv",trace["events"])
    write_csv(dest/"nominal_timeline.csv",trace["timeline"])
    (dest/"bank_summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False),encoding="utf-8")
    print("Saved results in",dest)
    print("WARNING: parallel links, heralds, memory isolation, and control scheduling are sensitivity assumptions.")
    return summary


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir",type=Path,default=Path("results/EXP-026"))
    parser.add_argument("--runs",type=int,default=20)
    parser.add_argument("--seed",type=int,default=2601)
    args=parser.parse_args()
    run(args.output_dir,args.runs,args.seed)
