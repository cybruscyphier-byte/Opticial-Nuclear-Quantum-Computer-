"""EXP-030: Bell-diagonal recurrence purification and finite-bank yield.

Bilateral parity checks consume two resource pairs, before touching
unknown data. Gate, readout, memory and presence assumptions are explicit.
"""
from __future__ import annotations
import argparse
import csv
import json
import math
from dataclasses import asdict, dataclass, replace
from pathlib import Path

import numpy as np
from scipy.stats import binom

from .exp021_sidebands import integer, nonnegative
from .exp024_receiver import probability
from .exp025_teleportation import (
    Protocol, Memory, BELL_PROJECTORS, bell_weights, local_idle,
    memory_factors, pauli_weights,
)
from .exp026_resource_bank import Bank, ResourceModel
from .exp027_register_handoff import local_coefficients, ghz_metrics, register_process_fidelity

SWAP_XZ=np.array([0,2,1,3])


@dataclass(frozen=True)
class Operations:
    cnot_depolarization: float=.005
    basis_depolarization: float=.001
    readout_bit_error: float=.005
    round_s: float=.02
    memory: Memory=Memory()
    def __post_init__(self):
        for k in ("cnot_depolarization","basis_depolarization","readout_bit_error"):
            probability(k,getattr(self,k))
        nonnegative("round duration",self.round_s)
        if not isinstance(self.memory,Memory):raise ValueError("invalid memory")


@dataclass(frozen=True)
class Purification:
    bank: Bank=Bank(capacity=64,workers=8)
    operations: Operations=Operations()
    raw_age_slots: int=1
    extra_bit_error: float=.02
    extra_phase_error: float=.08
    extra_depolarization: float=0.
    strategy: str="adaptive"
    rounds: int=4
    raw_attempts: int=256
    register_size: int=4
    target_fidelity: float=.98
    def __post_init__(self):
        if not isinstance(self.bank,Bank) or not isinstance(self.operations,Operations):raise ValueError("invalid configuration")
        for k in ("extra_bit_error","extra_phase_error","extra_depolarization","target_fidelity"):probability(k,getattr(self,k))
        if self.strategy not in ("bit","phase","alternate","adaptive","werner"):raise ValueError("invalid strategy")
        integer("raw age",self.raw_age_slots,0)
        integer("rounds",self.rounds,0)
        if self.rounds>12:raise ValueError("maximum 12 rounds")
        integer("raw attempts",self.raw_attempts,1)
        integer("register size",self.register_size,2)
        if self.register_size>32:raise ValueError("maximum 32 qubits")


def weights(w):
    a=np.asarray(w,float)
    if a.shape!=(4,) or not np.all(np.isfinite(a)) or np.min(a)<-1e-12 or not np.isclose(a.sum(),1.,atol=1e-10,rtol=0):
        raise ValueError("expected normalized Bell weights")
    a=np.maximum(a,0);return a/a.sum()


def werner(f):
    probability("fidelity",f)
    return np.array([f,(1-f)/3,(1-f)/3,(1-f)/3])


def density(w):
    return sum(p*r for p,r in zip(weights(w),BELL_PROJECTORS))


def aged_weights(w,memory,t):
    """Local memory damping then ideal bilateral Bell dephasing/twirl."""
    b,c=memory_factors(memory,t)
    rho=local_idle(local_idle(density(w),b,c,0),b,c,1)
    return bell_weights(rho)


def depol_pair(w,d):
    probability("single-side depolarization",d)
    return (1-d)**2*weights(w)+(1-(1-d)**2)/4


def parity_round(a,b=None,operations=Operations(),basis="bit",twirl=False):
    """One recurrence round with Bell-label propagation.

    We explicitly account for agreement/misclassification of target Z
    measurements, and keep the source pair only on reported agreement.
    The two inputs may differ. Age both for round_s (lumped pre-gate).
    """
    if basis not in ("bit","phase"):raise ValueError("invalid basis")
    p=operations
    b=a if b is None else b
    a=aged_weights(a,p.memory,p.round_s)
    b=aged_weights(b,p.memory,p.round_s)
    if basis=="phase":
        a=depol_pair(a,p.basis_depolarization)[SWAP_XZ]
        b=depol_pair(b,p.basis_depolarization)[SWAP_XZ]
    # A two-qubit depolarizing channel on either Alice's or Bob's local
    # qubits after both CNOTs randomizes the two Bell labels uniformly.
    joint=np.outer(a,b)
    transformed=np.zeros((4,4),float)
    for i in range(4):
        for j in range(4):
            x1=i&1;z1=(i>>1)&1;x2=j&1;z2=(j>>1)&1
            control=x1+2*(z1^z2)
            target=(x1^x2)+2*z2
            transformed[control,target]+=joint[i,j]
    g=1-(1-p.cnot_depolarization)**2
    transformed=(1-g)*transformed+g/16
    flip=2*p.readout_bit_error*(1-p.readout_bit_error)
    true_equal=transformed[:,[0,2]].sum(axis=1)
    true_unequal=transformed[:,[1,3]].sum(axis=1)
    right=(1-flip)*true_equal;wrong=flip*true_unequal
    kept=right+wrong
    accept=float(kept.sum())
    if accept<=0:
        return {"acceptance":0.,"false_agreement_probability":0.,"false_fraction_given_accept":None,"weights":None,"fidelity":None}
    w=kept/accept
    if basis=="phase":w=depol_pair(w[SWAP_XZ],p.basis_depolarization)
    if twirl:w=werner(float(w[0]))
    return {"acceptance":accept,"false_agreement_probability":float(wrong.sum()),
            "false_fraction_given_accept":float(wrong.sum()/accept),
            "weights":weights(w),"fidelity":float(w[0])}


def dense_round(a,b,operations=Operations(),basis="bit",twirl=False):
    """Independent four-qubit check: A1 B1 A2 B2, explicit bilateral CNOT.

    Local two-qubit depolarization on either party produces I16/16 for
    a Bell-diagonal input after bilateral CNOT; apply this mixture explicitly.
    """
    p=operations
    a=aged_weights(a,p.memory,p.round_s);b=aged_weights(b,p.memory,p.round_s)
    h=np.array([[1,1],[1,-1]],complex)/np.sqrt(2)
    hh=np.kron(h,h)
    if basis=="phase":
        ra=hh@density(depol_pair(a,p.basis_depolarization))@hh
        rb=hh@density(depol_pair(b,p.basis_depolarization))@hh
    elif basis=="bit":ra=density(a);rb=density(b)
    else:raise ValueError("invalid basis")
    u=np.zeros((16,16),complex)
    for col in range(16):
        a1,b1,a2,b2=[(col>>i)&1 for i in (3,2,1,0)]
        row=8*a1+4*b1+2*(a2^a1)+(b2^b1)
        u[row,col]=1
    r=u@np.kron(ra,rb)@u.conj().T
    g=1-(1-p.cnot_depolarization)**2
    r=(1-g)*r+g*np.eye(16)/16
    out=np.zeros((4,4),complex)
    q=2*p.readout_bit_error*(1-p.readout_bit_error)
    for j in range(4):
        a2,b2=(j>>1)&1,j&1
        out+=(1-q if a2==b2 else q)*r[j::4,j::4]
    acc=float(np.trace(out).real)
    if acc<=0:return acc,None
    out/=acc
    if basis=="phase":out=hh@out@hh;out=density(depol_pair(bell_weights(out),p.basis_depolarization))
    w=bell_weights(out)
    if twirl:w=werner(float(w[0]))
    return acc,w


def raw_resources(config=Purification(),model=None):
    """EXP-026 physical-pair prior, BEFORE local teleportation errors.

    An ideal presence screen is assumed: true heralds present, fraction
    of false heralds present as I/4; missing pairs discarded pre-data.
    It is NOT an experimentally available nondestructive herald.
    """
    m=ResourceModel(config.bank) if model is None else model
    if m.config!=config.bank:raise ValueError("bank model mismatch")
    p=config.bank.protocol
    t=m.true;f=m.false*p.false_resource_output_fraction
    usable=t+f
    if usable<=0:return {"weights":None,"usable_probability":0.,"herald_probability":m.herald,"slot_s":m.slot_s}
    if m.raw is not None:
        b,c=memory_factors(p.resource_memory,p.resource_hold_s+config.raw_age_slots*m.slot_s)
        r=local_idle(local_idle(m.raw,b,c,0),b,c,1)
        true_w=bell_weights(r)
    else:true_w=np.full(4,.25)
    mixed=(t*true_w+f*np.full(4,.25))/usable
    w=pauli_weights(mixed,config.extra_bit_error,config.extra_phase_error,config.extra_depolarization)
    return {"weights":w,"usable_probability":usable,"herald_probability":m.herald,"slot_s":m.slot_s}


def choose_round(w,config,index):
    if config.strategy=="adaptive":
        candidates=[(k,parity_round(w,w,config.operations,k)) for k in ("bit","phase")]
        return max(candidates,key=lambda kv:(-1. if kv[1]["fidelity"] is None else kv[1]["fidelity"],kv[1]["acceptance"]))
    basis=("phase" if index%2==0 else "bit") if config.strategy=="alternate" else ("bit" if config.strategy=="werner" else config.strategy)
    return basis,parity_round(w,w,config.operations,basis,twirl=config.strategy=="werner")


def initial_distribution(attempts,p,capacity):
    """Exact probability distribution of min(Binomial(attempts,p),capacity)."""
    integer("attempts",attempts,0);integer("capacity",capacity,1);probability("p",p)
    vals=np.arange(capacity+1)
    out=binom.pmf(vals,attempts,p)
    out[-1]=binom.sf(capacity-1,attempts,p)
    return out/out.sum()


def next_distribution(dist,accept):
    """Pair up inventory; each disjoint pair independently passes or fails."""
    probability("accept",accept)
    d=np.asarray(dist,float)
    if d.ndim!=1 or len(d)<1 or not np.all(np.isfinite(d)) or np.min(d)<0 or not np.isclose(d.sum(),1):
        raise ValueError("invalid inventory distribution")
    out=np.zeros((len(d)-1)//2+1,float)
    for k,prob in enumerate(d):
        if prob==0:continue
        n=k//2
        out[:n+1]+=prob*binom.pmf(np.arange(n+1),n,accept)
    return out/out.sum()


def handoff_metrics(w,config):
    """After final purification, apply local teleportation errors once."""
    p=config.bank.protocol
    w=pauli_weights(w,p.x_bit_error,p.z_bit_error,p.local_depolarizing_probability)
    # Data is prepared/committed only after complete bank availability.
    # Memory during local commit is included; earlier data waiting omitted.
    pre=memory_factors(p.data_memory,p.commit_s)
    coeff=local_coefficients(w,pre)
    n=config.register_size
    g=ghz_metrics([coeff]*n);f=register_process_fidelity([coeff]*n)
    fe=(coeff[0]+coeff[3]+2*coeff[4])/4
    return {"teleportation_average_fidelity":float((2*fe+1)/3),
            "register_ghz_fidelity":g["ghz_fidelity"],
            "register_reference_entanglement_fidelity":f["entanglement_fidelity"]}


def evaluate(config=Purification(),raw=None):
    r=raw_resources(config) if raw is None else raw
    w=r["weights"];p=r["usable_probability"]
    if w is None: return {"raw":{**r,"weights":None},"rows":[],"selected_depth":None}
    w=weights(w)
    raw_w=w.copy()
    if config.strategy=="werner":w=werner(float(w[0]))
    distribution=initial_distribution(config.raw_attempts,p,config.bank.capacity)
    rows=[];yield_per_raw=1.;accept=1.;basis="raw";false=None
    for depth in range(config.rounds+1):
        if depth:
            basis,res=choose_round(w,config,depth-1)
            accept=res["acceptance"];false=res["false_fraction_given_accept"]
            distribution=next_distribution(distribution,accept)
            yield_per_raw*=accept/2
            w=res["weights"]
            if w is None:break
        enough=float(distribution[config.register_size:].sum())
        available=float(np.dot(np.arange(len(distribution)),distribution))
        h=handoff_metrics(w,config)
        # This assumes an independent per-qubit postcommit erasure, after
        # enough ready pairs have been reserved. No rollback after commit.
        full=enough*(1-config.bank.protocol.postcommit_erasure)**config.register_size
        expected_time=math.ceil(config.raw_attempts/min(config.bank.workers,config.bank.capacity))*r["slot_s"]+depth*config.operations.round_s
        rows.append({"depth":depth,"basis":basis,"bell_fidelity":float(w[0]),"weights":w.tolist(),
            "acceptance":accept,"false_agreement_fraction":false,"asymptotic_yield_per_raw":yield_per_raw,
            "expected_raw_pairs_per_output":1/yield_per_raw if yield_per_raw else None,
            "expected_optical_attempts_per_output":1/(yield_per_raw*p) if yield_per_raw*p else None,
            "batch_mean_output_pairs":available,"batch_probability_enough":enough,
            "batch_full_register_probability":full,"batch_unconditional_register_ghz_fidelity":full*h["register_ghz_fidelity"],
            "optimistic_batch_wall_s":expected_time,**h})
    eligible=[x for x in rows if x["bell_fidelity"]+1e-12>=config.target_fidelity and x["batch_probability_enough"]>0]
    selected=max(eligible,key=lambda x:(x["batch_unconditional_register_ghz_fidelity"],-x["depth"]))["depth"] if eligible else None
    return {"raw":{**r,"weights":raw_w.tolist()},"rows":rows,"selected_depth":selected}


def sample_batch(config,result,runs=10000,seed=3001):
    """Independent Monte Carlo check of exact binomial inventory propagation."""
    integer("runs",runs,1);integer("seed",seed,0)
    rng=np.random.default_rng(seed)
    count=np.minimum(config.bank.capacity,rng.binomial(config.raw_attempts,result["raw"]["usable_probability"],runs))
    rows=[]
    for r in result["rows"]:
        if r["depth"]:count=rng.binomial(count//2,r["acceptance"])
        ready=count>=config.register_size
        rows.append({"depth":r["depth"],"mc_mean_output_pairs":float(count.mean()),
                     "mc_probability_enough":float(ready.mean()),
                     "mc_probability_standard_error":float(np.std(ready,ddof=1)/math.sqrt(runs)) if runs>1 else None})
    return rows


def write_csv(path,rows):
    with path.open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)


def run(output_dir=Path("results/EXP-030"),runs=10000,seed=3001):
    integer("runs",runs,1);integer("seed",seed,0)
    dest=Path(output_dir);dest.mkdir(parents=True,exist_ok=True)
    base=Purification()
    ideal=Operations(0.,0.,0.,0.,Memory(0,0))
    cases={"adaptive":base,"bit_only":replace(base,strategy="bit"),"phase_only":replace(base,strategy="phase"),
           "alternating":replace(base,strategy="alternate"),"werner_twirl":replace(base,strategy="werner"),
           "ideal_local":replace(base,operations=ideal),
           "nominal_raw_no_extra_noise":replace(base,extra_bit_error=0.,extra_phase_error=0.),
           "gate_error_2pct":replace(base,operations=replace(base.operations,cnot_depolarization=.02)),
           "gate_error_5pct":replace(base,operations=replace(base.operations,cnot_depolarization=.05)),
           "readout_error_5pct":replace(base,operations=replace(base.operations,readout_bit_error=.05)),
           "fast_memory":replace(base,operations=replace(base.operations,memory=Memory(0,10.))),
           "long_round":replace(base,operations=replace(base.operations,round_s=.2)),
           "old_raw_pairs":replace(base,raw_age_slots=10),
           "false_herald_5pct":replace(base,bank=replace(base.bank,protocol=replace(base.bank.protocol,false_herald_probability=.05))),
           "small_bank":replace(base,bank=replace(base.bank,capacity=16)),
           "larger_bank":replace(base,bank=replace(base.bank,capacity=128),raw_attempts=512)}
    summary={"status":"theoretical Bell-diagonal recurrence; assumes local gates, Bell twirl and presence screen",
             "cases":{},"werner_sweep":[],"gate_sweep":[],"register_sweep":[],"monte_carlo_runs":runs}
    rows=[]
    print("EXP-030: Bell-resource recurrence purification and finite bank yield")
    for name,cfg in cases.items():
        r=evaluate(cfg);mc=sample_batch(cfg,r,runs,seed)
        summary["cases"][name]={"config":asdict(cfg),**r,"monte_carlo":mc}
        for row in r["rows"]:rows.append({"case":name,**row})
        best=max(r["rows"],key=lambda x:x["bell_fidelity"])
        print(f"{name:30s} raw F={r['rows'][0]['bell_fidelity']:.6f} best F={best['bell_fidelity']:.6f} depth={best['depth']} yield={best['asymptotic_yield_per_raw']:.6f} P_enough={best['batch_probability_enough']:.6f} target_depth={r['selected_depth']}")
    raw=raw_resources(base)
    for f in (.4,.5,.6,.7,.8,.9,.95,.98):
        cfg=replace(base,strategy="werner",operations=ideal)
        r=evaluate(cfg,{**raw,"weights":werner(f)})
        summary["werner_sweep"].extend({"initial_fidelity":f,**x} for x in r["rows"])
    for error in (0.,.001,.005,.01,.02,.05,.1):
        cfg=replace(base,operations=replace(base.operations,cnot_depolarization=error))
        r=evaluate(cfg)
        summary["gate_sweep"].extend({"cnot_depolarization":error,**x} for x in r["rows"])
    for n in (2,4,8,16,32):
        cfg=replace(base,register_size=n)
        r=evaluate(cfg)
        summary["register_sweep"].extend({"register_size":n,**x} for x in r["rows"])
    write_csv(dest/"purification_cases.csv",rows)
    write_csv(dest/"werner_sweep.csv",summary["werner_sweep"])
    write_csv(dest/"gate_error_sweep.csv",summary["gate_sweep"])
    write_csv(dest/"register_yield_sweep.csv",summary["register_sweep"])
    write_csv(dest/"nominal_batch_mc.csv",summary["cases"]["adaptive"]["monte_carlo"])
    (dest/"purification_summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False),encoding="utf-8")
    print("Saved results in",dest)
    print("WARNING: fixed-age batch, perfect presence screen, local purification gates and herald assumptions are unverified.")
    return summary


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir",type=Path,default=Path("results/EXP-030"))
    parser.add_argument("--runs",type=int,default=10000)
    parser.add_argument("--seed",type=int,default=3001)
    a=parser.parse_args();run(a.output_dir,a.runs,a.seed)
