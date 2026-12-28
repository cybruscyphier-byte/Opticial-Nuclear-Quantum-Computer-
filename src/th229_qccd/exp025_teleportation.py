"""EXP-025: precommit heralded entanglement and nuclear-qubit teleportation.

The herald is an assumed instrument, not derived from EXP-024's failure
flag. Unknown data is isolated from resource attempts until commitment.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
from dataclasses import dataclass, asdict, replace
from pathlib import Path

import numpy as np

from .exp021_sidebands import integer, nonnegative
from .exp024_receiver import Link, Transfer, evaluate as evaluate_link, probability

I=np.eye(2,dtype=complex)
X=np.array([[0,1],[1,0]],complex)
Z=np.diag([1.,-1.]).astype(complex)
PAULIS=(I,X,Z,X@Z) # index bit 0=X, bit 1=Z; global phase irrelevant
PHI=np.array([1,0,0,1],complex)/np.sqrt(2)
BELLS=tuple(np.kron(I,p)@PHI for p in PAULIS)
BELL_PROJECTORS=tuple(np.outer(b,b.conj()) for b in BELLS)


@dataclass(frozen=True)
class Memory:
    relaxation_s_inv: float=1/2019.773
    pure_dephasing_s_inv: float=.1
    def __post_init__(self):
        nonnegative("relaxation rate",self.relaxation_s_inv)
        nonnegative("pure dephasing rate",self.pure_dephasing_s_inv)
    @property
    def coherence_rate(self):
        return self.relaxation_s_inv/2+self.pure_dephasing_s_inv


@dataclass(frozen=True)
class Protocol:
    link: Transfer=Transfer()
    max_attempts: int=10
    true_herald_efficiency: float=.95
    false_herald_probability: float=.001
    false_resource_output_fraction: float=.5
    attempt_overhead_s: float=.01
    commit_s: float=.01
    data_memory: Memory=Memory()
    resource_memory: Memory=Memory()
    resource_hold_s: float=.005
    local_depolarizing_probability: float=.002
    x_bit_error: float=.001
    z_bit_error: float=.001
    postcommit_erasure: float=.001

    def __post_init__(self):
        if not isinstance(self.link,Transfer): raise ValueError("link must be Transfer")
        if not isinstance(self.data_memory,Memory) or not isinstance(self.resource_memory,Memory):
            raise ValueError("memory parameters must be Memory")
        integer("max_attempts",self.max_attempts,1)
        for k in ("true_herald_efficiency","false_herald_probability","false_resource_output_fraction",
                  "local_depolarizing_probability","x_bit_error","z_bit_error","postcommit_erasure"):
            probability(k,getattr(self,k))
        for k in ("attempt_overhead_s","commit_s","resource_hold_s"):
            nonnegative(k,getattr(self,k))


def memory_factors(memory,t):
    nonnegative("time",t)
    return math.exp(-memory.relaxation_s_inv*t),math.exp(-memory.coherence_rate*t)


def idle_channel(rho,b,c):
    """Linear amplitude-damping and dephasing map, also for matrix units."""
    probability("population factor",b);probability("coherence factor",c)
    if c*c>b+1e-12: raise ValueError("nonphysical memory factors")
    r=np.asarray(rho,complex)
    if r.shape!=(2,2): raise ValueError("rho must be 2x2")
    return np.array([[r[0,0]+(1-b)*r[1,1],c*r[0,1]],[c*r[1,0],b*r[1,1]]],complex)


def local_idle(rho,b,c,side):
    if side not in (0,1): raise ValueError("side must be 0 or 1")
    r=np.asarray(rho,complex)
    if r.shape!=(4,4): raise ValueError("two-qubit density required")
    if side==0:
        swap=np.eye(4)[[0,2,1,3]]
        return swap@local_idle(swap@r@swap,b,c,1)@swap
    out=np.empty_like(r)
    for i in range(2):
        for j in range(2):
            out[2*i:2*i+2,2*j:2*j+2]=idle_channel(r[2*i:2*i+2,2*j:2*j+2],b,c)
    return out


def resource_from_gram(gram):
    """Unnormalized successful Bell resource from a local Bell pair and link."""
    g=np.asarray(gram,complex)
    if g.shape!=(2,2) or not np.all(np.isfinite(g)) or not np.allclose(g,g.conj().T,atol=1e-10):
        raise ValueError("invalid Gram matrix")
    if np.linalg.eigvalsh(g).min()<-1e-10 or np.max(g.diagonal().real)>1+1e-10:
        raise ValueError("nonphysical Gram matrix")
    r=np.zeros((4,4),complex)
    r[np.ix_([0,3],[0,3])]=g/2
    return r


def bell_weights(resource):
    r=np.asarray(resource,complex)
    if r.shape!=(4,4) or not np.all(np.isfinite(r)) or not np.allclose(r,r.conj().T,atol=1e-10):
        raise ValueError("invalid resource")
    if abs(np.trace(r)-1)>1e-8 or np.linalg.eigvalsh(r).min()<-1e-9:
        raise ValueError("resource must be normalized and positive")
    w=np.array([np.vdot(b,r@b).real for b in BELLS])
    return np.maximum(w,0)/np.maximum(w,0).sum()


def pauli_weights(weights,x_error=0.,z_error=0.,depolarize=0.):
    for name,v in (("x_error",x_error),("z_error",z_error),("depolarize",depolarize)): probability(name,v)
    w=np.asarray(weights,float)
    if w.shape!=(4,) or not np.all(np.isfinite(w)) or np.min(w)<0 or not np.isclose(w.sum(),1):
        raise ValueError("four normalized Pauli weights required")
    flips=np.array([(1-x_error)*(1-z_error),x_error*(1-z_error),(1-x_error)*z_error,x_error*z_error])
    return (1-depolarize)*np.array([sum(w[j]*flips[i^j] for j in range(4)) for i in range(4)])+depolarize/4


def teleport_channel(rho,weights):
    return sum(w*p@rho@p.conj().T for w,p in zip(weights,PAULIS))


def teleport_explicit(rho,resource,x_bit=0,z_bit=0):
    """Independent three-qubit Bell measurement and Pauli-frame correction.

    Actual Bell outcome j is measured; reported label is j XOR bit errors.
    Returns the unconditional corrected receiver state across all outcomes.
    """
    if x_bit not in (0,1) or z_bit not in (0,1): raise ValueError("bits must be binary")
    joint=np.kron(rho,resource).reshape(4,2,4,2)
    out=np.zeros((2,2),complex)
    for j,b in enumerate(BELLS):
        block=np.einsum("i,iajb,j->ab",b.conj(),joint,b)
        p=PAULIS[j^x_bit^(2*z_bit)]
        out+=p.conj().T@block@p
    return out


def choi(channel):
    out=np.zeros((4,4),complex)
    for i in range(2):
        for j in range(2):
            e=np.zeros((2,2),complex);e[i,j]=1
            out[2*i:2*i+2,2*j:2*j+2]=channel(e)/2
    return out


def fidelity(channel):
    """Normalized qubit channel fidelity against identity."""
    j=choi(channel)
    fe=float(np.vdot(PHI,j@PHI).real)
    return {"entanglement_fidelity":fe,"average_fidelity":(2*fe+1)/3}


def herald_rates(p,true_eff,false_prob):
    for name,v in (("p",p),("true_eff",true_eff),("false_prob",false_prob)): probability(name,v)
    t=p*true_eff
    f=(1-p)*false_prob
    return t,f,min(1.,t+f)


def geometric_sum(q,n):
    """Sum 1+q+...+q^(n-1), stable near q=1."""
    if q==1:return float(n)
    if q==0:return 1.
    return -math.expm1(n*math.log(q))/(1-q)


def retry_statistics(h,n):
    probability("herald probability",h);integer("attempts",n,1)
    if h==1: timeout=0.;commit=1.;expected=1.
    elif h==0: timeout=1.;commit=0.;expected=float(n)
    else:
        logq=math.log1p(-h)
        timeout=math.exp(n*logq);commit=-math.expm1(n*logq);expected=commit/h
    return {"commit_probability":commit,"timeout_probability":timeout,"expected_attempts":expected}


def conditional_wait_factor(h,n,rate,attempt_s,extra_s=0.):
    """E[exp(-rate*(K*attempt_s+extra_s)) | first herald within n]."""
    probability("h",h);integer("n",n,1)
    for name,v in (("rate",rate),("attempt_s",attempt_s),("extra_s",extra_s)):nonnegative(name,v)
    if h==0:return None
    if rate==0:return 1.
    d=math.exp(-rate*attempt_s)
    return math.exp(-rate*extra_s)*d*geometric_sum((1-h)*d,n)/geometric_sum(1-h,n)


def evaluate(config=Protocol(),link_result=None):
    r=evaluate_link(config.link) if link_result is None else link_result
    raw=resource_from_gram(r["gram"])
    p=min(1.,max(0.,float(np.trace(raw).real)))
    true,false,h=herald_rates(p,config.true_herald_efficiency,config.false_herald_probability)
    stats=retry_statistics(h,config.max_attempts)
    commit=stats["commit_probability"]
    tfrac=true/h if h else 0.
    ffrac=false/h if h else 0.
    dt=1/r["metrics"]["attempt_rate_upper_bound_hz"]+config.attempt_overhead_s
    valid_true=commit*tfrac*(1-config.postcommit_erasure)
    valid_false=commit*ffrac*config.false_resource_output_fraction*(1-config.postcommit_erasure)
    delivered=valid_true+valid_false
    resource_fidelity=None
    if p>0:
        b,c=memory_factors(config.resource_memory,config.resource_hold_s)
        resource=local_idle(local_idle(raw/p,b,c,0),b,c,1)
        w=bell_weights(resource)
        resource_fidelity=float(w[0])
        w=pauli_weights(w,config.x_bit_error,config.z_bit_error,config.local_depolarizing_probability)
    else:w=np.full(4,.25)
    # False valid outcomes use a maximally mixed receiver as an explicit assumption.
    weights=(valid_true*w+valid_false*np.full(4,.25))/delivered if delivered>0 else None
    fm=None;ef=None;true_f=None;reference_negativity=None
    if weights is not None:
        b=conditional_wait_factor(h,config.max_attempts,config.data_memory.relaxation_s_inv,dt,config.resource_hold_s+config.commit_s)
        c=conditional_wait_factor(h,config.max_attempts,config.data_memory.coherence_rate,dt,config.resource_hold_s+config.commit_s)
        def channel(x):return teleport_channel(idle_channel(x,b,c),weights)
        metrics=fidelity(channel);fm=metrics["average_fidelity"];ef=metrics["entanglement_fidelity"]
        true_f=fidelity(lambda x:teleport_channel(idle_channel(x,b,c),w))["average_fidelity"] if valid_true>0 else None
        pt=choi(channel).reshape(2,2,2,2).transpose(0,3,2,1).reshape(4,4)
        reference_negativity=float(-np.minimum(np.linalg.eigvalsh(pt),0).sum())
    tb,tc=memory_factors(config.data_memory,dt*config.max_attempts)
    timeout_f=fidelity(lambda x:idle_channel(x,tb,tc))["average_fidelity"]
    elapsed=stats["expected_attempts"]*dt+commit*(config.resource_hold_s+config.commit_s)
    return {
        **stats,"link_resource_success":p,"direct_link_average_fidelity":r["metrics"]["unconditional_average_fidelity"],
        "true_herald_per_attempt":true,"false_herald_per_attempt":false,"herald_per_attempt":h,
        "true_fraction_given_herald":tfrac if h else None,
        "true_commit_probability":commit*tfrac,"false_commit_probability":commit*ffrac,
        "true_delivery_probability":valid_true,"false_unflagged_delivery_probability":valid_false,
        "delivery_probability":delivered,"postcommit_flagged_failure_probability":commit-delivered,
        "resource_bell_fidelity_after_hold":resource_fidelity,"conditional_delivery_average_fidelity":fm,
        "conditional_delivery_entanglement_fidelity":ef,"conditional_delivery_reference_negativity":reference_negativity,
        "conditional_true_delivery_average_fidelity":true_f,
        "unconditional_destination_fidelity":delivered*fm if fm is not None else 0.,
        "timeout_retained_source_average_fidelity":timeout_f,
        "attempt_duration_s":dt,"mean_elapsed_s":elapsed,
        "delivery_rate_upper_bound_hz":delivered/elapsed,
        "pauli_weights_I_X_Z_XZ":weights.tolist() if weights is not None else None,
    }


def write_csv(path,rows):
    with path.open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)


def run(output_dir=Path("results/EXP-025")):
    dest=Path(output_dir);dest.mkdir(parents=True,exist_ok=True)
    base=Protocol()
    ideal_mem=Memory(0,0)
    ideal=replace(base,true_herald_efficiency=1.,false_herald_probability=0.,data_memory=ideal_mem,
                  resource_memory=ideal_mem,local_depolarizing_probability=0.,x_bit_error=0.,z_bit_error=0.,postcommit_erasure=0.)
    cases={
        "nominal":base,"ideal_local_operations":ideal,"one_attempt":replace(base,max_attempts=1),
        "false_herald_1pct":replace(base,false_herald_probability=.01),
        "false_herald_5pct":replace(base,false_herald_probability=.05),
        "all_false_flagged_late":replace(base,false_resource_output_fraction=0.),
        "all_false_unflagged":replace(base,false_resource_output_fraction=1.),
        "data_fast_dephasing":replace(base,data_memory=Memory(1/2019.773,10.)),
        "resource_fast_dephasing":replace(base,resource_memory=Memory(1/2019.773,100.)),
        "postcommit_loss_10pct":replace(base,postcommit_erasure=.1),
        "link_loss_90pct":replace(base,link=Transfer(Link(transmission=.1),Link(transmission=.1))),
        "no_link_no_false_heralds":replace(base,link=Transfer(Link(transmission=0),Link(transmission=0)),false_herald_probability=0.),
        "no_link_false_heralds":replace(base,link=Transfer(Link(transmission=0),Link(transmission=0))),
        "optimized_timing":replace(base,link=Transfer(Link(start_offset_s=-.015),Link(start_offset_s=-.015))),
        "residual_source_distinguishability":replace(base,link=Transfer(residual_ion_overlap=0.)),
    }
    summary={"status":"theoretical precommit herald instrument, independent attempts; not a demonstrated Th3+ herald",
             "cases":{},"retry_sweep":[]}
    rows=[]
    print("EXP-025: Heralded entanglement preparation and nuclear-qubit teleportation")
    print("Unknown input is stored until a resource herald; no postcommit retry.")
    for name,cfg in cases.items():
        m=evaluate(cfg)
        summary["cases"][name]={"config":asdict(cfg),**m}
        rows.append({"case":name,**m})
        f=m["conditional_delivery_average_fidelity"]
        print(f"{name:35s} commit={m['commit_probability']:.6f} delivery={m['delivery_probability']:.6f} F_cond={f if f is not None else 'n/a'} timeout={m['timeout_probability']:.6f}")
    r=evaluate_link(base.link)
    for n in (1,2,3,5,10,20,40,80):
        for f in (0.,.001,.01,.05):
            cfg=replace(base,max_attempts=n,false_herald_probability=f)
            summary["retry_sweep"].append({"max_attempts":n,"false_herald_probability":f,**evaluate(cfg,r)})
    (dest/"teleportation_summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False),encoding="utf-8")
    write_csv(dest/"teleportation_cases.csv",rows)
    write_csv(dest/"retry_sweep.csv",summary["retry_sweep"])
    print("Saved results in",dest)
    print("WARNING: Herald efficiencies and commit operations are sensitivity assumptions, not physical detector calibration.")
    return summary


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output-dir",type=Path,default=Path("results/EXP-025"))
    run(p.parse_args().output_dir)
