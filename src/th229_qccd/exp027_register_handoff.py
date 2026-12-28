"""EXP-027: coordinated entangled nuclear-register handoff with finite Bell bank.

Exact GHZ and reference-channel fidelities for tensor-product channels plus
a shared Gaussian phase; stochastic resource preparation and erasure.
"""
from __future__ import annotations
import argparse
import csv
import json
import math
from dataclasses import asdict, dataclass, replace
from pathlib import Path

import numpy as np

from .exp021_sidebands import integer, nonnegative
from .exp024_receiver import Link, Transfer
from .exp025_teleportation import Memory, Protocol, idle_channel, memory_factors, teleport_channel
from .exp026_resource_bank import Bank, Resource, ResourceModel, eligible, select_resource


@dataclass(frozen=True)
class Register:
    bank: Bank=Bank(capacity=8,workers=4,commit_workers=4,requests=1)
    qubits: int=4
    mode: str="atomic"
    common_phase_sigma_rad: float=0.
    def __post_init__(self):
        if not isinstance(self.bank,Bank): raise ValueError("bank must be Bank")
        integer("qubits",self.qubits,2)
        if self.qubits>32: raise ValueError("register size limited to 32")
        if self.mode not in ("atomic","streaming"): raise ValueError("invalid mode")
        nonnegative("common phase sigma",self.common_phase_sigma_rad)
        if self.mode=="atomic" and self.bank.commit_workers<self.qubits:
            raise ValueError("atomic mode requires simultaneous commit workers for all qubits")


def ghz_state(n):
    integer("n",n,2)
    if n>10: raise ValueError("dense GHZ limited to 10 qubits")
    v=np.zeros(2**n,complex);v[[0,-1]]=1/np.sqrt(2)
    return v


def local_coefficients(weights,pre=(1.,1.),post=(1.,1.)):
    """p00,p01,p10,p11,u,v for a real phase-covariant-up-to-Pauli channel.

    p_ij is probability of output i for input j; |0><1| maps to
    u |0><1| + v |1><0|. The channel is idle, Pauli, then idle.
    """
    w=np.asarray(weights,float)
    if w.shape!=(4,) or not np.all(np.isfinite(w)) or np.min(w)<-1e-12 or not np.isclose(w.sum(),1):
        raise ValueError("invalid Pauli weights")
    def apply(x):return idle_channel(teleport_channel(idle_channel(x,*pre),w),*post)
    a=apply(np.diag([1.,0.]))
    b=apply(np.diag([0.,1.]))
    c=apply(np.array([[0.,1.],[0.,0.]],complex))
    return tuple(float(x.real) for x in (a[0,0],b[0,0],a[1,1],b[1,1],c[0,1],c[1,0]))


def phase_factor(sigma,count):
    nonnegative("sigma",sigma);integer("count",count,0)
    x=sigma*count
    return 0. if x>40. else math.exp(-.5*x*x)


def ghz_metrics(coeffs,sigma=0.,phase_count=None):
    """Exact GHZ overlap and normalized |00...><11...| coherence.

    Shared classical Gaussian Z phase is applied after local channels,
    on phase_count receiver qubits; the others remain at the source.
    """
    cs=np.asarray(coeffs,float)
    if cs.ndim!=2 or cs.shape[1]!=6 or len(cs)<2 or not np.all(np.isfinite(cs)):
        raise ValueError("expected at least two local coefficient vectors")
    n=len(cs)
    k=n if phase_count is None else phase_count
    integer("phase_count",k,0)
    if k>n:raise ValueError("phase count exceeds register")
    prods=np.prod(cs,axis=0)
    pops=float(np.sum(prods[:4])/4)
    coherence=float((prods[4]+prods[5])*phase_factor(sigma,k))
    return {"ghz_fidelity":pops+coherence/2,"normalized_ghz_coherence":abs(coherence),
            "ghz_population_contribution":pops}


def register_process_fidelity(coeffs,sigma=0.):
    """Entanglement fidelity of full register against identity, incl shared phase.

    For fixed common angle theta local F_e=A+B*cos(theta); multiply,
    then average Gaussian angle using a finite Fourier convolution.
    """
    c=np.asarray(coeffs,float)
    if c.ndim!=2 or c.shape[1]!=6 or len(c)<2 or not np.all(np.isfinite(c)):
        raise ValueError("expected local coefficients")
    nonnegative("sigma",sigma)
    poly=np.array([1.])
    for p00,p01,p10,p11,u,v in c:
        a=(p00+p11)/4;b=u/2
        poly=np.convolve(poly,[b/2,a,b/2])
    n=len(c);k=np.arange(-n,n+1,dtype=float)
    # Avoid overflow for very large sigma: zero harmonic is exactly one.
    factors=np.array([phase_factor(sigma,abs(int(i))) for i in k])
    fe=float(np.dot(poly,factors))
    d=2**n
    return {"entanglement_fidelity":fe,"average_register_fidelity":(d*fe+1)/(d+1)}


def dense_channel(rho,coeffs):
    """Independent small-system tensor-product reference implementation."""
    n=len(coeffs)
    if n>8: raise ValueError("dense validation limited to 8 qubits")
    r=np.asarray(rho,complex)
    if r.shape!=(2**n,2**n):raise ValueError("rho dimension mismatch")
    tensor=r.reshape([2]*(2*n))
    for i,(p00,p01,p10,p11,u,v) in enumerate(coeffs):
        L=np.zeros((2,2,2,2),complex)
        L[0,0,0,0]=p00;L[0,0,1,1]=p01;L[1,1,0,0]=p10;L[1,1,1,1]=p11
        L[0,1,0,1]=L[1,0,1,0]=u
        L[0,1,1,0]=L[1,0,0,1]=v
        tensor=np.moveaxis(tensor,(i,n+i),(0,1))
        tensor=np.tensordot(L,tensor,axes=([2,3],[0,1]))
        tensor=np.moveaxis(tensor,(0,1),(i,n+i))
    return tensor.reshape(r.shape)


def choose_resources(stock,count,policy):
    integer("count",count,0)
    if count>len(stock):raise ValueError("insufficient resources")
    # No hidden true/false type is used in selection.
    return [stock.pop(select_resource(stock,policy)) for _ in range(count)]


class TrialModel:
    def __init__(self,config,link_result=None):
        self.config=config
        self.resource=ResourceModel(config.bank,link_result)
        self.channel_cache={}
    def coefficients(self,item,wait,age,post_wait):
        """Full data channel, including receiver storage after a streaming commit."""
        key=(None if item is None else item.true,wait,age,post_wait)
        if key not in self.channel_cache:
            p=self.config.bank.protocol;s=self.resource.slot_s
            if item is None: # untouched data left at source
                pre=memory_factors(p.data_memory,wait*s)
                post=(1.,1.);weights=[1.,0.,0.,0.]
            else:
                pre=memory_factors(p.data_memory,wait*s+p.commit_s)
                post=memory_factors(p.data_memory,post_wait*s)
                weights=self.resource.weights(age) if item.true else np.full(4,.25)
            self.channel_cache[key]=local_coefficients(weights,pre,post)
        return self.channel_cache[key]


def trial(config=Register(),seed=2701,model=None,link_result=None,trace=False):
    """One register job. Fresh bank with warmup; no retry after consuming input."""
    integer("seed",seed,0)
    tm=TrialModel(config,link_result) if model is None else model
    if tm.config!=config:raise ValueError("model configuration mismatch")
    m=tm.resource;b=config.bank;p=b.protocol;n=config.qubits
    rng=np.random.default_rng(seed)
    stock=[];records=[];events=[]
    counts={k:0 for k in ("attempts","true_heralds","false_heralds","expired","quality_discarded")}
    first=b.warmup_slots;last=first+b.deadline_slots
    for slot in range(last+1):
        keep=[]
        for item in stock:
            age=slot-item.born
            if age>b.max_age_slots:counts["expired"]+=1
            elif not eligible(m,age):counts["quality_discarded"]+=1
            else:keep.append(item)
        stock=keep
        if slot>=first:
            remaining=n-len(records)
            if config.mode=="atomic":take=n if not records and len(stock)>=n else 0
            else:take=min(remaining,len(stock),b.commit_workers)
            for item in choose_resources(stock,take,b.policy):
                age=slot-item.born
                # One-use consumption, even for a false herald or flagged loss.
                flag=(not item.true and rng.random()>=p.false_resource_output_fraction) or rng.random()<p.postcommit_erasure
                records.append((item,slot,age,flag))
        done=len(records)==n or slot==last
        launched=0
        if not done and (b.replenish=="proactive" or slot>=first):
            launched=min(b.workers,b.capacity-len(stock))
            if b.replenish=="on_demand":launched=min(launched,max(0,n-len(records)-len(stock)))
            for _ in range(launched):
                counts["attempts"]+=1;u=rng.random()
                if u<m.true:stock.append(Resource(slot+1,True));counts["true_heralds"]+=1
                elif u<m.herald:stock.append(Resource(slot+1,False));counts["false_heralds"]+=1
        if trace:events.append({"slot":slot,"ready_next_slot":len(stock),"committed":len(records),
                                "flagged":sum(r[3] for r in records),"launched":launched})
        if len(stock)>b.capacity:raise RuntimeError("resource overflow")
        if done:break
    committed=len(records);flags=sum(r[3] for r in records);delivered=committed-flags
    true_delivered=sum(r[0].true and not r[3] for r in records)
    if committed==0:outcome="precommit_timeout"
    elif committed<n:outcome="partial_commit_timeout"
    elif delivered==n:outcome="full_delivery"
    elif delivered==0:outcome="full_commit_no_delivery"
    else:outcome="full_commit_partial_delivery"
    if counts["true_heralds"]+counts["false_heralds"]!=committed+counts["expired"]+counts["quality_discarded"]+len(stock):
        raise RuntimeError("bank balance failed")
    # Final record resolution is after any last commit. For earlier received
    # qubits include destination memory for elapsed slots, and any extra
    # fractional interval only when the final boundary is a bare timeout.
    final_commit=bool(records and records[-1][1]==slot)
    end_s=slot*m.slot_s+(p.commit_s if final_commit else 0.)
    # Use exact endpoint duration for distributed state even if final boundary
    # is timeout (one earlier commit ends commit_s after its boundary).
    coeffs=[]
    if flags==0:
        for item,k,age,_ in records:
            pre=memory_factors(p.data_memory,(k-first)*m.slot_s+p.commit_s)
            post=memory_factors(p.data_memory,max(0.,end_s-(k*m.slot_s+p.commit_s)))
            if final_commit:
                coeffs.append(tm.coefficients(item,k-first,age,slot-k))
            else:
                w=m.weights(age) if item.true else np.full(4,.25)
                coeffs.append(local_coefficients(w,pre,post))
        for _ in range(n-committed):
            if not final_commit:coeffs.append(tm.coefficients(None,slot-first,0,0))
            else:
                pre=memory_factors(p.data_memory,end_s-first*m.slot_s)
                coeffs.append(local_coefficients([1,0,0,0],pre))
    distributed=ghz_metrics(coeffs,config.common_phase_sigma_rad,delivered) if flags==0 else None
    full=outcome=="full_delivery"
    proc=register_process_fidelity(coeffs,config.common_phase_sigma_rad) if full else None
    full_f=distributed["ghz_fidelity"] if full else None
    return {**counts,"outcome":outcome,"committed_qubits":committed,"delivered_qubits":delivered,
            "true_delivered_qubits":true_delivered,"false_delivered_qubits":delivered-true_delivered,
            "flagged_qubits":flags,"uncommitted_qubits":n-committed,"end_stock":len(stock),
            "slot_s":m.slot_s,"wall_elapsed_s":max(m.slot_s,end_s),"request_elapsed_s":end_s-first*m.slot_s,
            "first_commit_wait_s":(records[0][1]-first)*m.slot_s if records else None,
            "mean_resource_age_s":float(np.mean([r[2]*m.slot_s for r in records])) if committed else None,
            "ghz_fidelity":full_f,"normalized_ghz_coherence":distributed["normalized_ghz_coherence"] if full else None,
            "reference_entanglement_fidelity":proc["entanglement_fidelity"] if full else None,
            "average_register_fidelity":proc["average_register_fidelity"] if full else None,
            "unconditional_destination_ghz_fidelity":full_f if full else 0.,
            "distributed_ghz_fidelity":distributed["ghz_fidelity"] if distributed is not None else None,
            "timeout_retained_source_ghz_fidelity":distributed["ghz_fidelity"] if committed==0 else None,
            "trace":events}


OUTCOMES=("precommit_timeout","partial_commit_timeout","full_delivery","full_commit_no_delivery","full_commit_partial_delivery")


def replicate(config=Register(),runs=200,seed=2701):
    integer("runs",runs,1);integer("seed",seed,0)
    model=TrialModel(config)
    rows=[trial(config,seed+i,model=model) for i in range(runs)]
    counts={k:sum(x["outcome"]==k for x in rows) for k in OUTCOMES}
    means={}
    for key in ("committed_qubits","delivered_qubits","true_delivered_qubits","flagged_qubits","attempts","expired","quality_discarded",
                "end_stock","wall_elapsed_s","request_elapsed_s","first_commit_wait_s","mean_resource_age_s","ghz_fidelity",
                "normalized_ghz_coherence","reference_entanglement_fidelity","average_register_fidelity",
                "unconditional_destination_ghz_fidelity","distributed_ghz_fidelity","timeout_retained_source_ghz_fidelity"):
        values=[x[key] for x in rows if x[key] is not None]
        means["mean_"+key]=float(np.mean(values)) if values else None
    complete=counts["full_delivery"]
    prob=complete/runs
    # Wilson 95% interval for complete delivery; even all successes have uncertainty.
    z=1.959963984540054
    center=(prob+z*z/(2*runs))/(1+z*z/runs)
    half=z*math.sqrt(prob*(1-prob)/runs+z*z/(4*runs*runs))/(1+z*z/runs)
    return {"runs":runs,"qubits":config.qubits,"slot_s":model.resource.slot_s,
            "counts":counts,**{k+"_fraction":v/runs for k,v in counts.items()},
            "all_true_delivery_fraction":sum(x["true_delivered_qubits"]==config.qubits for x in rows)/runs,
            "full_delivery_wilson95_low":0. if complete==0 else max(0.,center-half),
            "full_delivery_wilson95_high":1. if complete==runs else min(1.,center+half),
            **means,"trials":rows}


def write_csv(path,rows):
    with path.open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)


def run(output_dir=Path("results/EXP-027"),runs=200,seed=2701):
    dest=Path(output_dir);dest.mkdir(parents=True,exist_ok=True)
    base=Register()
    cases={"nominal_atomic_4":base,"streaming_4":replace(base,mode="streaming"),
           "atomic_bell_2":replace(base,qubits=2),
           "freshest_4":replace(base,bank=replace(base.bank,policy="freshest")),
           "cold_atomic_4":replace(base,bank=replace(base.bank,warmup_slots=0)),
           "insufficient_bank_4":replace(base,bank=replace(base.bank,capacity=2)),
           "small_bank_streaming_4":replace(base,mode="streaming",bank=replace(base.bank,capacity=2)),
           "tight_deadline_4":replace(base,bank=replace(base.bank,deadline_slots=1)),
           "strict_quality_4":replace(base,bank=replace(base.bank,minimum_quality=.985)),
           "shared_phase_0p1":replace(base,common_phase_sigma_rad=.1),
           "shared_phase_0p3":replace(base,common_phase_sigma_rad=.3),
           "postcommit_erasure_10pct":replace(base,bank=replace(base.bank,protocol=replace(base.bank.protocol,postcommit_erasure=.1))),
           "false_herald_5pct":replace(base,bank=replace(base.bank,protocol=replace(base.bank.protocol,false_herald_probability=.05))),
           "fast_memory":replace(base,bank=replace(base.bank,protocol=replace(base.bank.protocol,data_memory=Memory(0,10.),resource_memory=Memory(0,10.))))}
    summary={"status":"theoretical independent links and parallel commits; not hardware validation",
             "runs_per_case":runs,"seed_start":seed,"cases":{},"size_sweep":[]}
    rows=[]
    print("EXP-027: Multi-qubit coherent register handoff, atomic reservation vs streaming")
    for name,cfg in cases.items():
        r=replicate(cfg,runs,seed);r.pop("trials")
        summary["cases"][name]={"config":asdict(cfg),**r}
        rows.append({"case":name,**{k:v for k,v in r.items() if k!="counts"}})
        print(f"{name:30s} full={r['full_delivery_fraction']:.5f} pretimeout={r['precommit_timeout_fraction']:.5f} partial_timeout={r['partial_commit_timeout_fraction']:.5f} GHZ={r['mean_ghz_fidelity']}")
    for n in (2,4,8,16,32):
        for mode in ("atomic","streaming"):
            cfg=Register(qubits=n,mode=mode,bank=replace(base.bank,capacity=2*n,workers=n,commit_workers=n))
            r=replicate(cfg,runs,seed);r.pop("trials");r.pop("counts")
            summary["size_sweep"].append({"mode":mode,**r})
    write_csv(dest/"register_cases.csv",rows)
    write_csv(dest/"register_size_sweep.csv",summary["size_sweep"])
    write_csv(dest/"nominal_trials.csv",[{k:v for k,v in x.items() if k!="trace"} for x in replicate(base,runs,seed)["trials"]])
    write_csv(dest/"nominal_timeline.csv",trial(base,seed,trace=True)["trace"])
    (dest/"register_summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False),encoding="utf-8")
    print("Saved results in",dest)
    print("WARNING: no physical atomic transaction or rollback; incomplete commits are explicitly retained as failures.")
    return summary


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir",type=Path,default=Path("results/EXP-027"))
    parser.add_argument("--runs",type=int,default=200)
    parser.add_argument("--seed",type=int,default=2701)
    a=parser.parse_args();run(a.output_dir,a.runs,a.seed)
