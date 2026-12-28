"""EXP-033: explicit ancilla stabilizer circuit and Pauli fault propagation.

229Th3+ nuclear ground/isomer code. Exact discrete fault distribution;
serial timing based on the inherited theoretical MS gate time. No
demonstrated nuclear ancilla readout or shelving assumed as a fact.
"""
from __future__ import annotations

import argparse
import csv
import itertools
import json
import math
from dataclasses import asdict, dataclass, replace
from functools import lru_cache
from pathlib import Path

import numpy as np

from .exp013_three_level import ELECTRONIC_7S_LIFETIME_S, PI_PULSE_DURATION_S
from .exp018_coherence import NUCLEAR_T1_S
from .exp021_sidebands import integer, nonnegative, positive
from .exp022_entanglement import Gate, gate_parameters
from .exp024_receiver import probability
from .exp031_encoded_handoff import CODES, PAULI_CHARS, labels, pauli_table
from .exp032_temporal_qec import SPECIES, ENCODING


MS_TIME_S = gate_parameters(Gate())["gate_time_s"]


@dataclass(frozen=True)
class Circuit:
    code: str = "five"
    layout: str = "active_only"
    h_s: float = PI_PULSE_DURATION_S/2
    ms_s: float = MS_TIME_S
    local_overhead_s: float = 2*PI_PULSE_DURATION_S
    prep_s: float = .001
    measure_s: float = .001
    p_prep: float = .002
    p_single: float = .002
    p_two: float = .005
    p_readout: float = .01
    nuclear_decay_s_inv: float = 1/NUCLEAR_T1_S
    pure_dephasing_s_inv: float = .1
    control_loss_s_inv: float = 1/ELECTRONIC_7S_LIFETIME_S
    storage_loss_s_inv: float = 0.
    gate_loss_probability: float = 0.

    def __post_init__(self):
        if self.code not in ("bit3","phase3","five"):
            raise ValueError("encoded stabilizer code required")
        if self.layout not in ("active_only","all_control","ideal_storage"):
            raise ValueError("unknown exposure layout")
        for key in ("h_s","ms_s","prep_s","measure_s"):
            positive(key,getattr(self,key))
        for key in ("local_overhead_s","nuclear_decay_s_inv","pure_dephasing_s_inv",
                    "control_loss_s_inv","storage_loss_s_inv"):
            nonnegative(key,getattr(self,key))
        for key in ("p_prep","p_single","p_two","p_readout","gate_loss_probability"):
            probability(key,getattr(self,key))


@dataclass(frozen=True)
class Op:
    kind: str
    qubits: tuple[int,...]
    duration: float
    check: int


def schedule(config=Circuit()):
    """Measure each generator with a reset reusable ancilla in |+>.

    Control-P on each nonidentity data factor; H then Z measurement.
    The data remain encoded. Each check uses one ancilla, not a cat
    or flag ancilla; hook errors are intentionally not suppressed.
    """
    c=CODES[config.code]
    a=c.n
    out=[]
    for check,g in enumerate(c.stabilizers):
        out.extend((Op("prep",(a,),config.prep_s,check),Op("H",(a,),config.h_s,check)))
        for q,p in enumerate(g):
            if p=="I": continue
            if p not in "XZ": raise ValueError("unsupported generator")
            out.append(Op("C"+p,(a,q),config.ms_s+config.local_overhead_s,check))
        out.extend((Op("H",(a,),config.h_s,check),Op("measure",(a,),config.measure_s,check)))
    return tuple(out)


def propagate(x,z,op):
    """Clifford symplectic propagation of integer X/Z bit masks."""
    a=op.qubits[0]; bit=1<<a
    if op.kind in ("prep","measure"):
        return x&~bit,z&~bit
    if op.kind=="H":
        if bool(x&bit)!=bool(z&bit): x^=bit; z^=bit
    elif op.kind=="CX":
        b=1<<op.qubits[1]
        if x&bit:x^=b
        if z&b:z^=bit
    elif op.kind=="CZ":
        b=1<<op.qubits[1]
        if x&bit:z^=b
        if x&b:z^=bit
    else:raise ValueError("unknown circuit operation")
    return x,z


def pauli_string(x,z,n):
    return "".join(PAULI_CHARS[int(bool(x&(1<<i)))+2*int(bool(z&(1<<i)))] for i in range(n))


def signature(config, ops, boundary, x=0,z=0,obs=0):
    """Propagate a Pauli inserted before ops[boundary], or after last op.

    Measurement Z bit flips for X/Y on the ancilla immediately before
    measurement; the ancilla is then discarded. Returns data and record.
    """
    c=CODES[config.code]
    for op in ops[boundary:]:
        if op.kind=="measure" and x&(1<<c.n):obs^=1<<op.check
        x,z=propagate(x,z,op)
    string=pauli_string(x,z,c.n)
    s,l=labels(c,string)
    return s,l,obs,string


def pack(config,s,l,obs):
    return ((s*4+l)<<len(CODES[config.code].stabilizers))|obs


def masks(qubits,paulis):
    x=z=0
    for q,p in zip(qubits,paulis):
        if p&1:x|=1<<q
        if p&2:z|=1<<q
    return x,z


def memory_weights(config,duration):
    b=math.exp(-config.nuclear_decay_s_inv*duration)
    c=math.exp(-(config.nuclear_decay_s_inv/2+config.pure_dephasing_s_inv)*duration)
    w=np.maximum(np.array([1+2*c+b,1-b,1-2*c+b,1-b])/4,0)
    return w/w.sum()


def fault_locations(config=Circuit(), include_memory=True):
    """Each independent location has a distribution over Pauli signatures.

    Gate error p means total probability of a nonidentity Pauli; two-ion
    faults are uniformly distributed over 15 nonidentity products.
    Memory acts after each primitive, except before readout. Reset error
    is an X following preparation of |0>. Ancilla is reset each check.
    """
    ops=schedule(config); c=CODES[config.code]
    events=[]
    def event(kind,index,qubits,choices,probs,boundary,obs_only=False):
        sigs=[]
        for p in choices:
            if obs_only:
                s,l,o,string=0,0,(1<<ops[index].check) if p[0] else 0,"I"*c.n
            else:
                x,z=masks(qubits,p)
                s,l,o,string=signature(config,ops,boundary,x,z)
            sigs.append((pack(config,s,l,o),string,s,l,o))
        events.append({"kind":kind,"index":index,"qubits":qubits,"choices":choices,
                       "p":np.array(probs,float),"signatures":sigs})
    for i,op in enumerate(ops):
        q=op.qubits
        if op.kind=="prep":
            event("prep",i,q,[(0,),(1,)],[1-config.p_prep,config.p_prep],i+1)
        elif op.kind=="H":
            event("single",i,q,[(j,) for j in range(4)],
                  [1-config.p_single]+[config.p_single/3]*3,i+1)
        elif op.kind in ("CX","CZ"):
            event("two",i,q,list(itertools.product(range(4),repeat=2)),
                  [1-config.p_two]+[config.p_two/15]*15,i+1)
        elif op.kind=="measure":
            event("readout",i,q,[(0,),(1,)],[1-config.p_readout,config.p_readout],i+1,True)
        if include_memory:
            for qubit in range(c.n+1):
                # Ancilla exists for the complete check; readout interval
                # noise is before measurement, all others after the op.
                event("memory",i,(qubit,),[(j,) for j in range(4)],
                      memory_weights(config,op.duration),i if op.kind=="measure" else i+1)
    return events


def exact_distribution(config=Circuit(), include_memory=True):
    """Exact joint P(final true syndrome, logical class, recorded syndrome)."""
    r=len(CODES[config.code].stabilizers);size=4*(1<<r)**2
    d=np.zeros(size);d[0]=1
    idx=np.arange(size)
    for ev in fault_locations(config,include_memory):
        k=np.zeros(size)
        for p,sig in zip(ev["p"],ev["signatures"]):k[sig[0]]+=p
        d=sum(k[j]*d[idx^j] for j in np.flatnonzero(k))
    if abs(d.sum()-1)>1e-9:raise RuntimeError("fault distribution not normalized")
    return d.reshape(1<<r,4,1<<r)


def minimal_frame(config):
    """Minimum-weight Pauli per true syndrome (ties in fixed Pauli order)."""
    e,s,l=pauli_table(config.code)
    wt=np.count_nonzero(e,axis=1)
    r=len(CODES[config.code].stabilizers)
    return np.array([int(l[np.flatnonzero(s==i)[np.argmin(wt[s==i])]]) for i in range(1<<r)])


def decoders(config,joint):
    """Compare observed-syndrome minimum weight to circuit-aware joint MAP.

    MAP maximizes strict success (both syndrome and logical identity).
    The perfect-final-syndrome comparator is an oracle diagnostic, not a
    physically free measurement.
    """
    ns=joint.shape[0]
    minimum=minimal_frame(config)
    naive=np.arange(ns)*4+minimum
    aware=joint.reshape(ns*4,ns).argmax(axis=0)
    return naive,aware


def exposure(config):
    """Independent state-insensitive electronic loss survival, postselected.

    active_only assumes instantaneous perfect storage/control switching:
    participating ions in control, others in candidate storage. All
    ancilla intervals counted (prep through measurement). ideal_storage
    is an optimistic bound with every ion at storage loss rate.
    """
    ops=schedule(config);n=CODES[config.code].n+1
    elapsed=sum(o.duration for o in ops)
    total=n*elapsed
    active=sum(len(o.qubits)*o.duration for o in ops)
    control=total if config.layout=="all_control" else active if config.layout=="active_only" else 0.
    storage=max(0.,total-control)
    two=sum(o.kind in ("CX","CZ") for o in ops)
    survive=math.exp(-control*config.control_loss_s_inv-storage*config.storage_loss_s_inv)*(1-config.gate_loss_probability)**two
    return {"elapsed_s":elapsed,"control_ion_seconds":control,"storage_ion_seconds":storage,
            "syndrome_checks":len(CODES[config.code].stabilizers),"two_ion_gates":two,
            "single_h_gates":sum(o.kind=="H" for o in ops),"peak_ions":n,
            "assumed_survival_probability":survive,"assumed_abort_probability":1-survive}


def metrics(config,joint,frame):
    """Accepted decoded logical error, residual syndrome, and strict success."""
    n=joint.shape[0]
    residual=np.zeros((n,4))
    for obs,k in enumerate(frame):
        s,l=divmod(int(k),4)
        residual+=joint[np.arange(n)^s][:,np.arange(4)^l,obs]
    fe=float(residual[:,0].sum())
    survive=exposure(config)["assumed_survival_probability"]
    return {"logical_error_given_survival":max(0.,1-fe),
            "strict_success_given_survival":float(residual[0,0]),
            "residual_syndrome_given_survival":float(residual[1:].sum()),
            "average_fidelity_given_survival":(1+2*fe)/3,
            "unconditional_average_fidelity":survive*(1+2*fe)/3,
            "unconditional_strict_success":survive*float(residual[0,0])}


def oracle(config,joint):
    """Actual final syndrome given perfectly to a minimum-weight decoder."""
    f=minimal_frame(config);ns=len(f)
    return float(sum(joint[s,f[s],:].sum() for s in range(ns)))


def audit(config=Circuit()):
    """Enumerate every nonidentity primitive fault, regardless of rate."""
    f=minimal_frame(config)
    rows=[]
    for event in fault_locations(config,False):
        for p,sig in zip(event["choices"][1:],event["signatures"][1:]):
            _,string,s,l,obs=sig
            rows.append({"operation_index":event["index"],"kind":event["kind"],
                         "qubits":str(event["qubits"]),"fault":"".join(PAULI_CHARS[i] for i in p),
                         "data_error":string,"data_weight":sum(x!="I" for x in string),
                         "true_syndrome":s,"reported_syndrome":obs,"logical_class":l,
                         "uncorrectable_by_perfect_syndrome_min_weight":bool(l!=f[s])})
    return rows


def monte_carlo(config,joint,runs=20000,seed=3301):
    """Independently sample each circuit fault, not the final distribution."""
    integer("runs",runs,1);integer("seed",seed,0)
    rng=np.random.default_rng(seed)
    packed=np.zeros(runs,dtype=np.int64)
    for e in fault_locations(config):
        choices=rng.choice(len(e["p"]),size=runs,p=e["p"])
        packed^=np.array([s[0] for s in e["signatures"]])[choices]
    ns=joint.shape[0];state=packed//ns;obs=packed%ns
    out={}
    for name,frame in zip(("minimum","circuit_aware"),decoders(config,joint)):
        residual=state^frame[obs]
        p=float(np.mean(residual%4!=0))
        strict=float(np.mean(residual==0))
        out[name]={"logical_error":p,"logical_error_mc_se":math.sqrt(p*(1-p)/runs),
                   "strict_success":strict,"strict_mc_se":math.sqrt(strict*(1-strict)/runs)}
    return out


def evaluate(config=Circuit(),runs=20000,seed=3301):
    j=exact_distribution(config)
    a,b=decoders(config,j)
    faults=audit(config)
    return {"config":asdict(config),**exposure(config),
            "minimum":metrics(config,j,a),"circuit_aware":metrics(config,j,b),
            "perfect_final_syndrome_min_weight_success":oracle(config,j),
            "single_fault_locations_and_types":len(faults),
            "single_fault_multi_data_count":sum(x["data_weight"]>=2 for x in faults),
            "single_fault_uncorrectable_count":sum(x["uncorrectable_by_perfect_syndrome_min_weight"] for x in faults),
            "monte_carlo":monte_carlo(config,j,runs,seed)}


def write_csv(path,rows):
    with path.open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)


def run(output_dir=Path("results/EXP-033"),runs=20000,seed=3301):
    dest=Path(output_dir);dest.mkdir(parents=True,exist_ok=True)
    base=Circuit()
    configs={"five_active":base,"five_all_control":replace(base,layout="all_control"),
             "five_ideal_storage":replace(base,layout="ideal_storage"),
             "bit3":replace(base,code="bit3"),"phase3":replace(base,code="phase3"),
             "low_gate_error":replace(base,p_two=.001),
             "high_gate_error":replace(base,p_two=.02),
             "high_readout_error":replace(base,p_readout=.05),
             "slow_ms":replace(base,ms_s=2*base.ms_s),
             "storage_loss":replace(base,storage_loss_s_inv=.1),
             "extra_gate_loss":replace(base,gate_loss_probability=.01)}
    summary={"species":SPECIES,"encoding":ENCODING,"nuclear_T1_s":NUCLEAR_T1_S,
             "electron_bridge_pi_benchmark_s":PI_PULSE_DURATION_S,
             "MS_model_time_s":MS_TIME_S,"control_lifetime_s":ELECTRONIC_7S_LIFETIME_S,
             "status":"ideal Clifford primitives with stochastic Pauli faults and assumed flagged aborts; no demonstrated nuclear syndrome extraction or circuit fault tolerance",
             "cases":{}}
    rows=[]
    print("EXP-033: 229Th3+ ancilla stabilizer extraction and fault propagation")
    print(f"MS duration anchor from EXP-022: {MS_TIME_S*1000:.3f} ms")
    for name,cfg in configs.items():
        x=evaluate(cfg,runs,seed)
        summary["cases"][name]=x
        print(f"{name:22s} duration={x['elapsed_s']:.4f}s survival={x['assumed_survival_probability']:.6f} strict(min/MAP)={x['minimum']['strict_success_given_survival']:.6f}/{x['circuit_aware']['strict_success_given_survival']:.6f} hook failures={x['single_fault_uncorrectable_count']}")
        for decoder in ("minimum","circuit_aware"):
            rows.append({"case":name,"decoder":decoder,**exposure(cfg),**x[decoder]})
    write_csv(dest/"circuit_comparison.csv",rows)
    write_csv(dest/"single_fault_audit.csv",audit(base))
    write_csv(dest/"schedule.csv",[{"index":i,**asdict(o)} for i,o in enumerate(schedule(base))])
    (dest/"syndrome_circuit_summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False),encoding="utf-8")
    print("Saved",dest)
    return summary


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir",type=Path,default=Path("results/EXP-033"))
    parser.add_argument("--runs",type=int,default=20000)
    parser.add_argument("--seed",type=int,default=3301)
    a=parser.parse_args();run(a.output_dir,a.runs,a.seed)
