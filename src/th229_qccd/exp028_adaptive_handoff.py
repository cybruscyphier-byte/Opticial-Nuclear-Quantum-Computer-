"""EXP-028: non-oracular coherence-aware atomic register scheduling.

One-slot predictive lookahead with finite bank, optional refresh eviction,
conditional-fidelity target and latency cost. No physical hardware claims.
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
from .exp024_receiver import probability
from .exp025_teleportation import Memory, memory_factors
from .exp026_resource_bank import Resource, ResourceModel, eligible, average_fidelity
from .exp027_register_handoff import Register, local_coefficients, ghz_metrics, register_process_fidelity


@dataclass(frozen=True)
class Schedule:
    register: Register=Register()
    strategy: str="predictive"
    objective: str="ghz"
    target_fidelity: float=0.
    latency_penalty_per_s: float=.03
    allow_refresh: bool=True
    assumed_memory_rate_scale: float=1.
    forecast_herald_scale: float=1.

    def __post_init__(self):
        if not isinstance(self.register,Register) or self.register.mode!="atomic":
            raise ValueError("requires atomic Register")
        if self.strategy not in ("fifo","freshest","threshold","predictive"):raise ValueError("invalid strategy")
        if self.objective not in ("ghz","process"):raise ValueError("invalid objective")
        probability("target fidelity",self.target_fidelity)
        for name in ("latency_penalty_per_s","assumed_memory_rate_scale","forecast_herald_scale"):
            nonnegative(name,getattr(self,name))
        if not isinstance(self.allow_refresh,bool):raise ValueError("allow_refresh must be boolean")


def binomial_probabilities(n,p):
    integer("n",n,0);probability("p",p)
    if p==0:return [1.]+[0.]*n
    if p==1:return [0.]*n+[1.]
    return [math.comb(n,k)*p**k*(1-p)**(n-k) for k in range(n+1)]


def scaled_memory(memory,scale):
    return Memory(memory.relaxation_s_inv*scale,memory.pure_dephasing_s_inv*scale)


class SchedulerModel:
    def __init__(self,config=Schedule(),link_result=None):
        self.config=config
        self.reg=config.register
        self.actual=ResourceModel(self.reg.bank,link_result)
        p=self.reg.bank.protocol
        # Assumed calibration differs from actual only for memory rates
        # (and optionally forecast generation probability).
        assumed=replace(p,data_memory=scaled_memory(p.data_memory,config.assumed_memory_rate_scale),
                        resource_memory=scaled_memory(p.resource_memory,config.assumed_memory_rate_scale))
        self.prior=ResourceModel(replace(self.reg.bank,protocol=assumed),link_result)
        self.slot_s=self.actual.slot_s
        self.forecast_p=min(1.,self.prior.herald*config.forecast_herald_scale)
        self.cache={};self.best_cache={};self.forecast_cache={}
        self.local_cache={};self.actual_cache={};self.weight_cache={};self.quality_cache={};self.eligible_cache={}
        self.t=self.prior.true_given_herald
        self.f=self.prior.false_given_herald*p.false_resource_output_fraction
        self.valid_prob=(self.t+self.f)*(1-p.postcommit_erasure)

    def estimated_weights(self,age):
        if age not in self.weight_cache:
            self.weight_cache[age]=np.full(4,.25) if self.t+self.f==0 else (self.t*self.prior.weights(age)+self.f*np.full(4,.25))/(self.t+self.f)
        return self.weight_cache[age]

    def estimate(self,ages,wait):
        """Expected full delivery and conditional metric from known ages, not labels."""
        ages=tuple(sorted(ages));key=(ages,wait)
        if key not in self.cache:
            p=self.prior.config.protocol;n=self.reg.qubits
            if len(ages)!=n:raise ValueError("need entire register's ages")
            pre=memory_factors(p.data_memory,wait*self.slot_s+p.commit_s)
            coeff=[]
            for age in ages:
                lk=(age,wait)
                if lk not in self.local_cache:self.local_cache[lk]=local_coefficients(self.estimated_weights(age),pre)
                coeff.append(self.local_cache[lk])
            g=ghz_metrics(coeff,self.reg.common_phase_sigma_rad)
            proc=register_process_fidelity(coeff,self.reg.common_phase_sigma_rad) if self.config.objective=="process" else None
            cond=g["ghz_fidelity"] if proc is None else proc["entanglement_fidelity"]
            delivery=self.valid_prob**n
            self.cache[key]={"conditional_fidelity":cond,"full_probability":delivery,
                             "score":delivery*cond,"ghz_fidelity":g["ghz_fidelity"],
                             "reference_entanglement_fidelity":proc["entanglement_fidelity"] if proc else None}
        return self.cache[key]

    def local_quality(self,age):
        if age not in self.quality_cache:self.quality_cache[age]=average_fidelity(self.estimated_weights(age))
        return self.quality_cache[age]

    def usable_ages(self,ages):
        for age in set(ages):
            if age not in self.eligible_cache:self.eligible_cache[age]=eligible(self.prior,age)
        return tuple(sorted(a for a in ages if self.eligible_cache[a]))

    def candidate(self,ages,wait,strategy=None):
        """Evaluate a bounded set of complete subsets, no combinatorial optimum claim."""
        strategy=self.config.strategy if strategy is None else strategy
        ages=tuple(sorted(ages));key=(ages,wait,strategy)
        if key in self.best_cache:return self.best_cache[key]
        n=self.reg.qubits
        if len(ages)<n:
            self.best_cache[key]=None;return None
        choices=[]
        if strategy in ("fifo","threshold","predictive"): choices.append(tuple(ages[-n:]))
        if strategy in ("freshest","threshold","predictive"): choices.append(tuple(ages[:n]))
        if strategy in ("threshold","predictive"):
            choices.append(tuple(sorted(sorted(ages,key=lambda a:(-self.local_quality(a),a))[:n])))
        best=None
        for subset in dict.fromkeys(choices):
            est=self.estimate(subset,wait)
            if est["full_probability"]<=0 or est["conditional_fidelity"]+1e-12<self.config.target_fidelity:continue
            record={"ages":subset,**est}
            if best is None or record["score"]>best["score"]+1e-14 or (
                abs(record["score"]-best["score"])<=1e-14 and sum(subset)<sum(best["ages"])):
                best=record
        self.best_cache[key]=best
        return best

    def actual_coefficients(self,age,wait,true):
        key=(age,wait,true)
        if key not in self.actual_cache:
            p=self.actual.config.protocol
            pre=memory_factors(p.data_memory,wait*self.slot_s+p.commit_s)
            weights=self.actual.weights(age) if true else np.full(4,.25)
            self.actual_cache[key]=local_coefficients(weights,pre)
        return self.actual_cache[key]


def launch_count(bank,stock_count,n,arrived=True):
    if bank.replenish=="on_demand" and not arrived:return 0
    k=min(bank.workers,bank.capacity-stock_count)
    if bank.replenish=="on_demand":k=min(k,max(0,n-stock_count))
    return k


def forecast(model,ages,wait,evict):
    """One-slot expected best feasible commit score across binomial outcomes.

    Known ages only. Eviction discards oldest pairs before generation.
    Newly heralded resources enter at age zero at next boundary.
    """
    ages=tuple(sorted(ages));integer("evict",evict,0)
    if evict>len(ages):raise ValueError("eviction exceeds inventory")
    key=(ages,wait,evict)
    if key in model.forecast_cache:return model.forecast_cache[key]
    kept=ages[:len(ages)-evict] if evict else ages
    k=launch_count(model.reg.bank,len(kept),model.reg.qubits)
    survivors=model.usable_ages(tuple(a+1 for a in kept))
    value=0.;ready=0.
    for births,prob in enumerate(binomial_probabilities(k,model.forecast_p)):
        if prob==0:continue
        new=model.usable_ages(survivors+(0,)*births)
        cand=model.candidate(new,wait+1,"predictive")
        if cand is not None:
            value+=prob*cand["score"];ready+=prob
    result={"evict":evict,"launches":k,"expected_score":value,"ready_probability":ready}
    model.forecast_cache[key]=result
    return result


def decision(model,ages,wait):
    """Choose commit, wait or timeout using only observed state and calibration."""
    cfg=model.config;b=cfg.register.bank
    ages=tuple(sorted(ages))
    cand=model.candidate(ages,wait)
    final=wait>=b.deadline_slots
    if final:
        return {"action":"commit" if cand else "timeout","candidate":cand,"evict":0,"forecast":None}
    if cfg.strategy!="predictive":
        return {"action":"commit" if cand else "wait","candidate":cand,"evict":0,"forecast":None}
    max_evict=min(len(ages),b.workers) if cfg.allow_refresh else 0
    evictions=range(max_evict+1) if max_evict<=4 else sorted({0,1,max_evict//2,max_evict})
    options=[forecast(model,ages,wait,k) for k in evictions]
    best=max(options,key=lambda x:(round(x["expected_score"],14),-x["evict"]))
    # If there is no immediate feasible commit, continue preparing. If
    # no next-step action can complete, tie rule retains existing resources.
    if cand and cand["score"]>=best["expected_score"]-cfg.latency_penalty_per_s*model.slot_s-1e-14:
        return {"action":"commit","candidate":cand,"evict":0,"forecast":best}
    return {"action":"wait","candidate":cand,"evict":best["evict"],"forecast":best}


def take_ages(stock,slot,ages):
    """Consume by timestamp only. Hidden label used only after selection."""
    result=[]
    for age in ages:
        index=next((i for i,r in enumerate(stock) if slot-r.born==age),None)
        if index is None:raise RuntimeError("selected age not available")
        result.append(stock.pop(index))
    return result


def trial(config=Schedule(),seed=2801,model=None,link_result=None,trace=False):
    integer("seed",seed,0)
    m=SchedulerModel(config,link_result) if model is None else model
    if m.config!=config:raise ValueError("model mismatch")
    reg=config.register;b=reg.bank;p=b.protocol;n=reg.qubits
    # Independent streams for preparation and final flags, common seeds
    # across policies permit reproducible comparisons (not a paired CI).
    gen,flag=(np.random.default_rng(s) for s in np.random.SeedSequence(seed).spawn(2))
    stock=[];selected=[];timeline=[];chosen=None;wait=0;action="timeout"
    counts={k:0 for k in ("attempts","true_heralds","false_heralds","expired","quality_discarded","refresh_discarded","deferred_feasible_slots")}
    first=b.warmup_slots
    for slot in range(first+b.deadline_slots+1):
        keep=[]
        for item in stock:
            age=slot-item.born
            if age>b.max_age_slots:counts["expired"]+=1
            elif not eligible(m.prior,age):counts["quality_discarded"]+=1
            else:keep.append(item)
        stock=keep
        choice=None;launched=0
        if slot>=first:
            wait=slot-first
            choice=decision(m,[slot-r.born for r in stock],wait)
            action=choice["action"]
            if action=="commit":
                chosen=choice["candidate"]
                selected=take_ages(stock,slot,chosen["ages"])
            elif action=="wait":
                if choice["candidate"] is not None:counts["deferred_feasible_slots"]+=1
                for _ in range(choice["evict"]):
                    idx=min(range(len(stock)),key=lambda i:stock[i].born)
                    stock.pop(idx);counts["refresh_discarded"]+=1
        done=choice is not None and action in ("commit","timeout")
        if not done:
            launched=launch_count(b,len(stock),n,slot>=first)
            for _ in range(launched):
                counts["attempts"]+=1;u=gen.random()
                if u<m.actual.true:stock.append(Resource(slot+1,True));counts["true_heralds"]+=1
                elif u<m.actual.herald:stock.append(Resource(slot+1,False));counts["false_heralds"]+=1
        if trace:
            cand=choice["candidate"] if choice else None
            fc=choice["forecast"] if choice else None
            timeline.append({"slot":slot,"action":choice["action"] if choice else "warmup","ready_next_slot":len(stock),
                             "launches":launched,"refresh":choice["evict"] if choice else 0,
                             "immediate_score":cand["score"] if cand else None,
                             "forecast_score":fc["expected_score"] if fc else None})
        if len(stock)>b.capacity:raise RuntimeError("bank overflow")
        if done:break
    committed=len(selected)
    if counts["true_heralds"]+counts["false_heralds"]!=committed+counts["expired"]+counts["quality_discarded"]+counts["refresh_discarded"]+len(stock):
        raise RuntimeError("resource balance failed")
    true_delivered=0;false_delivered=0;failures=0;coeff=[]
    for item in selected:
        lost=(not item.true and flag.random()>=p.false_resource_output_fraction) or flag.random()<p.postcommit_erasure
        if lost:failures+=1
        else:
            true_delivered+=int(item.true);false_delivered+=int(not item.true)
            coeff.append(m.actual_coefficients(slot-item.born,wait,item.true))
    full=committed==n and failures==0
    g=ghz_metrics(coeff,reg.common_phase_sigma_rad) if full else None
    process=register_process_fidelity(coeff,reg.common_phase_sigma_rad) if full else None
    outcome="full_delivery" if full else ("postcommit_failure" if committed else "precommit_timeout")
    retained=None
    if not committed:
        pre=memory_factors(p.data_memory,wait*m.slot_s)
        retained=ghz_metrics([local_coefficients([1,0,0,0],pre)]*n)["ghz_fidelity"]
    actual_objective=(g["ghz_fidelity"] if config.objective=="ghz" else process["entanglement_fidelity"]) if full else None
    return {**counts,"outcome":outcome,"committed_qubits":committed,"true_delivered_qubits":true_delivered,
            "false_delivered_qubits":false_delivered,"flagged_qubits":failures,"end_stock":len(stock),
            "wait_s":wait*m.slot_s,"request_elapsed_s":wait*m.slot_s+(p.commit_s if committed else 0.),
            "wall_elapsed_s":max(m.slot_s,slot*m.slot_s+(p.commit_s if committed else 0.)),
            "mean_resource_age_s":float(np.mean(chosen["ages"])*m.slot_s) if chosen else None,
            "predicted_conditional_fidelity":chosen["conditional_fidelity"] if chosen else None,
            "predicted_full_probability":chosen["full_probability"] if chosen else None,
            "predicted_score":chosen["score"] if chosen else None,
            "actual_objective":actual_objective,"ghz_fidelity":g["ghz_fidelity"] if g else None,
            "normalized_ghz_coherence":g["normalized_ghz_coherence"] if g else None,
            "reference_entanglement_fidelity":process["entanglement_fidelity"] if process else None,
            "average_register_fidelity":process["average_register_fidelity"] if process else None,
            "unconditional_destination_ghz_fidelity":g["ghz_fidelity"] if g else 0.,
            "unconditional_objective":actual_objective if full else 0.,
            "timeout_source_ghz_fidelity":retained,
            "actual_below_target":bool(full and actual_objective+1e-12<config.target_fidelity),
            "trace":timeline}


def replicate(config=Schedule(),runs=150,seed=2801):
    integer("runs",runs,1);integer("seed",seed,0)
    m=SchedulerModel(config)
    rows=[trial(config,seed+i,model=m) for i in range(runs)]
    counts={k:sum(r["outcome"]==k for r in rows) for k in ("full_delivery","postcommit_failure","precommit_timeout")}
    keys=("wait_s","request_elapsed_s","wall_elapsed_s","mean_resource_age_s","attempts","refresh_discarded","quality_discarded",
          "deferred_feasible_slots","predicted_conditional_fidelity","predicted_full_probability","predicted_score","actual_objective",
          "ghz_fidelity","normalized_ghz_coherence","reference_entanglement_fidelity","average_register_fidelity",
          "unconditional_destination_ghz_fidelity","unconditional_objective","timeout_source_ghz_fidelity")
    means={};stats={}
    for k in keys:
        vals=[r[k] for r in rows if r[k] is not None]
        mean=float(np.mean(vals)) if vals else None
        means["mean_"+k]=mean
        stats[k]={"mean":mean,"standard_error":float(np.std(vals,ddof=1)/np.sqrt(len(vals))) if len(vals)>1 else None,"defined":len(vals)}
    full=counts["full_delivery"];prob=full/runs
    z=1.959963984540054;center=(prob+z*z/(2*runs))/(1+z*z/runs)
    half=z*math.sqrt(prob*(1-prob)/runs+z*z/(4*runs*runs))/(1+z*z/runs)
    return {"runs":runs,"qubits":config.register.qubits,**{k+"_fraction":v/runs for k,v in counts.items()},
            "full_delivery_wilson95_low":0. if full==0 else max(0.,center-half),
            "full_delivery_wilson95_high":1. if full==runs else min(1.,center+half),
            "below_target_given_delivery":sum(r["actual_below_target"] for r in rows)/full if full else None,
            **means,"stats":stats,"trials":rows}


def write_csv(path,rows):
    with path.open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)


def flat(r):return {k:v for k,v in r.items() if k not in ("stats","trials")}


def run(output_dir=Path("results/EXP-028"),runs=150,seed=2801):
    dest=Path(output_dir);dest.mkdir(parents=True,exist_ok=True)
    base=Schedule()
    cases={"fifo":replace(base,strategy="fifo"),"freshest":replace(base,strategy="freshest"),
           "predictive":base,"predictive_no_refresh":replace(base,allow_refresh=False),
           "predictive_high_latency_cost":replace(base,latency_penalty_per_s=1.),
           "threshold_0p9":replace(base,strategy="threshold",target_fidelity=.9),
           "predictive_target_0p9":replace(base,target_fidelity=.9),
           "predictive_target_0p95":replace(base,target_fidelity=.95),
           "process_objective":replace(base,objective="process"),
           "optimistic_memory":replace(base,assumed_memory_rate_scale=.2,target_fidelity=.9),
           "pessimistic_memory":replace(base,assumed_memory_rate_scale=2.,target_fidelity=.9),
           "overestimated_supply":replace(base,forecast_herald_scale=2.),
           "shared_phase_0p2":replace(base,register=replace(base.register,common_phase_sigma_rad=.2)),
           "cold_predictive":replace(base,register=replace(base.register,bank=replace(base.register.bank,warmup_slots=0)))}
    summary={"status":"theoretical one-slot predictive scheduler; independent optical resources assumed",
             "runs_per_case":runs,"seed_start":seed,"cases":{},"size_sweep":[],"target_sweep":[]}
    rows=[]
    print("EXP-028: Adaptive coherence-aware atomic register handoff")
    for name,cfg in cases.items():
        r=replicate(cfg,runs,seed)
        summary["cases"][name]={"config":asdict(cfg),**flat(r),"statistics":r["stats"]}
        rows.append({"case":name,**flat(r)})
        print(f"{name:30s} full={r['full_delivery_fraction']:.5f} GHZ={r['mean_ghz_fidelity']} wait={r['mean_wait_s']*1e3:.2f} ms utility={r['mean_unconditional_destination_ghz_fidelity']:.5f}")
    for n in (2,4,8,16,32):
        reg=Register(qubits=n,bank=replace(base.register.bank,capacity=2*n,workers=n,commit_workers=n))
        for strategy in ("fifo","freshest","predictive"):
            r=replicate(replace(base,register=reg,strategy=strategy),runs,seed)
            summary["size_sweep"].append({"strategy":strategy,**flat(r)})
    for target in (.8,.85,.9,.925,.95,.975):
        r=replicate(replace(base,target_fidelity=target),runs,seed)
        summary["target_sweep"].append({"target":target,**flat(r)})
    write_csv(dest/"adaptive_cases.csv",rows)
    write_csv(dest/"adaptive_size_sweep.csv",summary["size_sweep"])
    write_csv(dest/"adaptive_target_sweep.csv",summary["target_sweep"])
    write_csv(dest/"nominal_trials.csv",[{k:v for k,v in x.items() if k!="trace"} for x in replicate(base,runs,seed)["trials"]])
    write_csv(dest/"nominal_timeline.csv",trial(base,seed,trace=True)["trace"])
    (dest/"adaptive_summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False),encoding="utf-8")
    print("Saved results in",dest)
    print("WARNING: predicted fidelity is a prior ensemble estimate, not a measurement or guarantee.")
    return summary


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir",type=Path,default=Path("results/EXP-028"))
    parser.add_argument("--runs",type=int,default=150)
    parser.add_argument("--seed",type=int,default=2801)
    args=parser.parse_args();run(args.output_dir,args.runs,args.seed)
