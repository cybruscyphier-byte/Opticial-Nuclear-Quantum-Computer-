"""EXP-036: lifetime-aware QEC adaptive stopping and action scheduling.
229Th3+ nuclear code; inherited EXP-034/035 circuit kernels and optional
EPC encoded handoff prior. Model-based, no hidden-state policy.
"""
from __future__ import annotations
import argparse
import csv
import json
import math
from dataclasses import asdict,dataclass,replace
from pathlib import Path
import numpy as np
from .exp021_sidebands import integer,positive
from .exp024_receiver import probability
from .exp031_encoded_handoff import inherited_physical,pauli_table
from .exp032_temporal_qec import SPECIES,ENCODING
from .exp034_flag_ancilla import FlagCircuit,NS,exact_distribution,exposure,MS_TIME_S,NUCLEAR_T1_S,ELECTRONIC_7S_LIFETIME_S
from .exp035_circuit_temporal import D,transition_matrices,initial_prior,advance_records,decode

POLICIES=("no_extract","fixed_one","fixed_max","confidence","lifetime_same","lifetime_mixed")
ACTIONS=("bare","flag")


@dataclass(frozen=True)
class Schedule:
    circuit: FlagCircuit=FlagCircuit()
    max_rounds: int=4
    time_budget_s: float=4.
    confidence_target: float=.9
    first_action: str="flag"
    handoff_depth: int|None=None
    def __post_init__(self):
        if not isinstance(self.circuit,FlagCircuit):raise ValueError("invalid circuit")
        integer("max rounds",self.max_rounds,1)
        positive("time budget",self.time_budget_s)
        probability("confidence target",self.confidence_target)
        if self.first_action not in ACTIONS:raise ValueError("invalid first action")
        if self.handoff_depth is not None:integer("handoff depth",self.handoff_depth,0)


def source_prior(handoff=None):
    """Exact inherited independent Pauli prior for five delivered data ions.
    Whole-block abort on any postcommit erasure; readiness is finite bank.
    Prior represents conditional delivered block, not erased unknown data.
    """
    if handoff is None:
        return initial_prior(),{"precommit_ready_probability":1.,"postcommit_survival_probability":1.,
                                "source_success_probability":1.,"handoff_depth":None}
    w=np.asarray(handoff["pauli"],float)
    dist=np.asarray(handoff["distribution"],float)
    e=handoff["erasure_probability"]
    probability("handoff erasure",e)
    if w.shape!=(4,) or not np.all(np.isfinite(w)) or np.any(w<0) or not np.isclose(w.sum(),1):
        raise ValueError("invalid handoff Pauli weights")
    if dist.ndim!=1 or not len(dist) or not np.all(np.isfinite(dist)) or np.any(dist<0) or not np.isclose(dist.sum(),1):
        raise ValueError("invalid pair count distribution")
    errors,s,l=pauli_table("five")
    p=np.bincount(4*s+l,weights=np.prod(w[errors],axis=1),minlength=D)
    p/=p.sum()
    ready=float(dist[5:].sum()/dist.sum());survive=(1-e)**5
    return p,{"precommit_ready_probability":ready,"postcommit_survival_probability":survive,
              "source_success_probability":ready*survive,"handoff_depth":handoff.get("depth")}


def make_actions(config):
    out={}
    for name in ACTIONS:
        circuit=replace(config.circuit,flagged=name=="flag")
        joint=exact_distribution(circuit)
        matrices=transition_matrices(joint)
        flat=matrices.reshape(NS*NS,D,D)
        # Exclude globally impossible records; no approximation of mass.
        live=flat[np.any(flat>0,axis=(1,2))]
        forecast=live.transpose(1,0,2).reshape(D,-1).copy()
        out[name]={"circuit":circuit,"exposure":exposure(circuit),"joint":joint,
                   "matrices":matrices,"forecast":forecast,"records":len(live)}
    return out


def expected_next(posterior,action,batch=128):
    """Exact one-step expected optimal strict success conditional on survival.

    For each record, max of the unnormalized posterior equals record
    probability times optimal strict success; sum over records.
    """
    p=np.atleast_2d(np.asarray(posterior,float))
    result=np.empty(len(p))
    for start in range(0,len(p),batch):
        r=p[start:start+batch]@action["forecast"]
        result[start:start+batch]=r.reshape(len(r),action["records"],D).max(axis=2).sum(axis=1)
    return result


def choose_next(posterior,elapsed,config,actions,policy):
    """Return -1 for stop, else action index. Inputs are observable only."""
    if policy not in POLICIES:raise ValueError("unknown policy")
    p=np.atleast_2d(posterior);elapsed=np.asarray(elapsed,float)
    out=np.full(len(p),-1,dtype=int)
    if policy in ("no_extract","fixed_one"):return out
    first=ACTIONS.index(config.first_action)
    if policy in ("fixed_max","confidence"):
        allowed=elapsed+actions[config.first_action]["exposure"]["elapsed_s"]<=config.time_budget_s+1e-12
        if policy=="confidence":allowed&=p.max(axis=1)<config.confidence_target
        out[allowed]=first
        return out
    best=p.max(axis=1).copy()
    for name in (ACTIONS if policy=="lifetime_mixed" else (config.first_action,)):
        a=actions[name];s=a["exposure"]["assumed_survival_probability"]
        # Upper bound of next-round unconditional strict success is s.
        # Existing survival cancels in the one-step decision.
        feasible=(elapsed+a["exposure"]["elapsed_s"]<=config.time_budget_s+1e-12)&(s>best+1e-12)
        ids=np.flatnonzero(feasible)
        if len(ids):
            val=s*expected_next(p[ids],a)
            take=val>best[ids]+1e-12
            ids=ids[take];best[ids]=val[take];out[ids]=ACTIONS.index(name)
    return out


def simulate(config=Schedule(),policy="lifetime_mixed",runs=3000,seed=3601,actions=None,handoff=None):
    integer("runs",runs,1);integer("seed",seed,0)
    if policy not in POLICIES:raise ValueError("unknown policy")
    if actions is None:actions=make_actions(config)
    if handoff is None and config.handoff_depth is not None:handoff=inherited_physical(depth=config.handoff_depth)
    prior,src=source_prior(handoff)
    rng=np.random.default_rng(seed)
    hidden=rng.choice(D,size=runs,p=prior)
    p=np.broadcast_to(prior,(runs,D)).copy()
    elapsed=np.zeros(runs);rounds=np.zeros(runs,int);counts=np.zeros((runs,2),int)
    # Histories hypothetically survive; exact branch survival weights
    # handle rare and variable survival without selection bias.
    weight=np.full(runs,src["source_success_probability"])
    attempted_time=np.zeros(runs)
    todo=np.full(runs,-1,dtype=int)
    first=ACTIONS.index(config.first_action)
    if policy!="no_extract" and actions[config.first_action]["exposure"]["elapsed_s"]<=config.time_budget_s+1e-12:
        todo[:]=first
    for turn in range(config.max_rounds):
        if not np.any(todo>=0):break
        # Generate draws for every path/action/round, shared by policy seeds.
        for i,name in enumerate(ACTIONS):
            a=actions[name];joint=a["joint"].ravel()
            draw=rng.choice(len(joint),size=runs,p=joint/joint.sum())
            ids=np.flatnonzero(todo==i)
            if not len(ids):continue
            raw=draw[ids];delta=raw//(NS*NS);f=raw%NS
            o=(raw//NS%NS)^(hidden[ids]//4)
            hidden[ids]^=delta
            p[ids]=advance_records(p[ids],a["matrices"],o,f)
            t=a["exposure"]["elapsed_s"]
            attempted_time[ids]+=weight[ids]*t
            elapsed[ids]+=t;rounds[ids]+=1;counts[ids,i]+=1
            weight[ids]*=a["exposure"]["assumed_survival_probability"]
        active=np.flatnonzero(todo>=0)
        todo[:]=-1
        if turn+1<config.max_rounds and len(active):
            todo[active]=choose_next(p[active],elapsed[active],config,actions,policy)
    frame=decode(p);res=hidden^frame;strict=(res==0).astype(float);logical=(res%4==0).astype(float)
    terminal_favg=(1+2*logical)/3
    total=float(weight.mean());strict_uncond=float(np.mean(weight*strict))
    posterior_uncond=float(np.mean(weight*p.max(axis=1)))
    avg=float(np.mean(weight*terminal_favg))
    # Weighted conditional statistics among successful branches.
    return {"policy":policy,"runs":runs,"seed":seed,**src,
            "max_rounds":config.max_rounds,"time_budget_s":config.time_budget_s,
            "first_action":config.first_action,
            "mean_planned_rounds":float(rounds.mean()),
            "mean_planned_qec_seconds":float(elapsed.mean()),
            "mean_attempted_qec_seconds_per_source_attempt":float(attempted_time.mean()),
            "mean_bare_rounds":float(counts[:,0].mean()),"mean_flag_rounds":float(counts[:,1].mean()),
            "max_executed_rounds":int(rounds.max()),"max_planned_seconds":float(elapsed.max()),
            "round_count_histogram":np.bincount(rounds,minlength=config.max_rounds+1).tolist(),
            "success_probability":total,"strict_success_given_survival":strict_uncond/total if total else None,
            "unconditional_strict_success":strict_uncond,
            "posterior_expected_unconditional_strict_success":posterior_uncond,
            "unconditional_average_fidelity":avg,"average_fidelity_given_survival":avg/total if total else None,
            "unconditional_strict_mc_se":float((weight*strict).std(ddof=1)/math.sqrt(runs)) if runs>1 else None}


def run(output_dir=Path("results/EXP-036"),runs=3000,seed=3601):
    dest=Path(output_dir);dest.mkdir(parents=True,exist_ok=True)
    base=FlagCircuit();h=inherited_physical(depth=2)
    configs={
        "nominal":Schedule(base),
        "bare_first":Schedule(base,first_action="bare"),
        "optimistic_storage":Schedule(replace(base,layout="ideal_storage")),
        "fast_gate_sensitivity":Schedule(replace(base,ms_s=base.ms_s/4,local_overhead_s=base.local_overhead_s/4)),
        "epc_depth2":Schedule(base,handoff_depth=2),
        "epc_depth2_storage":Schedule(replace(base,layout="ideal_storage"),handoff_depth=2),
    }
    summary={"species":SPECIES,"encoding":ENCODING,"nuclear_T1_s":NUCLEAR_T1_S,
             "MS_model_time_s":MS_TIME_S,"control_lifetime_s":ELECTRONIC_7S_LIFETIME_S,
             "status":"finite-horizon one-step model-based adaptive stopping; assumed independent electronic loss, ideal virtual recovery; not global optimum or hardware demonstration",
             "cases":{}}
    flat=[]
    print("EXP-036: 229Th3+ lifetime-aware QEC and EPC handoff scheduling")
    for name,cfg in configs.items():
        actions=make_actions(cfg)
        rows=[simulate(cfg,p,runs,seed,actions,h if cfg.handoff_depth is not None else None) for p in POLICIES]
        summary["cases"][name]={"config":asdict(cfg),"actions":{a:b["exposure"] for a,b in actions.items()},"policies":rows}
        for r in rows:
            flat.append({"case":name,**r})
            if r["policy"] in ("fixed_max","lifetime_mixed"):
                print(f"{name:24s} {r['policy']:15s} rounds={r['mean_planned_rounds']:.3f} survival={r['success_probability']:.6g} strict={r['unconditional_strict_success']:.6g} Favg={r['unconditional_average_fidelity']:.6g}")
    with (dest/"scheduler_comparison.csv").open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=list(flat[0]));w.writeheader();w.writerows(flat)
    (dest/"lifetime_scheduler_summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False),encoding="utf-8")
    print("Saved",dest)
    return summary


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir",type=Path,default=Path("results/EXP-036"))
    parser.add_argument("--runs",type=int,default=3000)
    parser.add_argument("--seed",type=int,default=3601)
    a=parser.parse_args();run(a.output_dir,a.runs,a.seed)
