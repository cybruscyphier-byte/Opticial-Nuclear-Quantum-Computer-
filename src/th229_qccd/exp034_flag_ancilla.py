"""EXP-034: flag-ancilla extraction and correlated hook-fault audit.
229Th3+ nuclear-qubit circuit sensitivity, not hardware validation.
"""
from __future__ import annotations
import argparse
import csv
import itertools
import json
import math
from dataclasses import asdict,dataclass,replace
from pathlib import Path
import numpy as np
from .exp013_three_level import ELECTRONIC_7S_LIFETIME_S, PI_PULSE_DURATION_S
from .exp018_coherence import NUCLEAR_T1_S
from .exp021_sidebands import integer
from .exp024_receiver import probability
from .exp031_encoded_handoff import CODES,PAULI_CHARS,labels
from .exp032_temporal_qec import SPECIES,ENCODING
from .exp033_syndrome_circuit import (Circuit,Op,MS_TIME_S,schedule as bare_schedule,
    propagate,pauli_string,masks,memory_weights,minimal_frame,exact_distribution as bare_distribution)

CODE=CODES["five"]
N=CODE.n
R=len(CODE.stabilizers)
NS=1<<R
A=N
F=N+1


@dataclass(frozen=True)
class FlagCircuit(Circuit):
    flagged: bool=True
    flag_readout_error: float=.01
    placement: str="interior"
    def __post_init__(self):
        super().__post_init__()
        if self.code!="five":raise ValueError("EXP-034 uses five-qubit code")
        if not isinstance(self.flagged,bool):raise ValueError("flagged must be boolean")
        if self.placement not in ("interior","outer"):raise ValueError("unknown flag placement")
        probability("flag readout error",self.flag_readout_error)


def schedule(config=FlagCircuit()):
    """Syndrome |+>, flag |0>; two syndrome->flag CX cancel without faults.

    Interior placement: after first and before last controlled-P. Outer
    placement is a sensitivity comparator (before first and after last).
    Both schedules implement the same ideal stabilizer projector.
    """
    if not config.flagged:return bare_schedule(config)
    ops=[]
    for k,g in enumerate(CODE.stabilizers):
        ops.extend((Op("prep",(A,),config.prep_s,k),Op("prep",(F,),config.prep_s,k),
                    Op("H",(A,),config.h_s,k)))
        targets=[(q,p) for q,p in enumerate(g) if p!="I"]
        left,right=(1,len(targets)-1) if config.placement=="interior" else (0,len(targets))
        t=config.ms_s+config.local_overhead_s
        for i in range(len(targets)+1):
            if i in (left,right):ops.append(Op("CX",(A,F),t,k))
            if i<len(targets):
                q,p=targets[i];ops.append(Op("C"+p,(A,q),t,k))
        ops.extend((Op("H",(A,),config.h_s,k),Op("measure",(A,),config.measure_s,k),
                    Op("measure",(F,),config.measure_s,k)))
    return tuple(ops)


def signature(ops,boundary,x=0,z=0,obs=0,flags=0):
    """A Pauli signature on final data and both classical records."""
    for op in ops[boundary:]:
        if op.kind=="measure" and x&(1<<op.qubits[0]):
            if op.qubits[0]==A:obs^=1<<op.check
            else:flags^=1<<op.check
        x,z=propagate(x,z,op)
    string=pauli_string(x,z,N)
    s,l=labels(CODE,string)
    return s,l,obs,flags,string


def pack(s,l,obs,flags):
    return ((s*4+l)*NS+obs)*NS+flags


def fault_locations(config=FlagCircuit(),include_memory=True):
    ops=schedule(config);events=[]
    def event(kind,i,qubits,choices,probs,boundary,readout=False):
        sigs=[]
        for p in choices:
            if readout:
                bit=(1<<ops[i].check) if p[0] else 0
                s,l,o,f,string=0,0,bit if qubits[0]==A else 0,bit if qubits[0]==F else 0,"I"*N
            else:
                x,z=masks(qubits,p)
                s,l,o,f,string=signature(ops,boundary,x,z)
            sigs.append((pack(s,l,o,f),s,l,o,f,string))
        events.append({"kind":kind,"index":i,"qubits":qubits,"choices":choices,
                       "p":np.array(probs,float),"signatures":sigs})
    for i,op in enumerate(ops):
        q=op.qubits
        if op.kind=="prep":
            event("prep",i,q,[(0,),(1,)],[1-config.p_prep,config.p_prep],i+1)
        elif op.kind=="H":
            event("single",i,q,[(j,) for j in range(4)],[1-config.p_single]+[config.p_single/3]*3,i+1)
        elif op.kind in ("CX","CZ"):
            event("flag_gate" if q[1]==F else "data_gate",i,q,list(itertools.product(range(4),repeat=2)),
                  [1-config.p_two]+[config.p_two/15]*15,i+1)
        elif op.kind=="measure":
            p=config.p_readout if q[0]==A else config.flag_readout_error
            event("syndrome_readout" if q[0]==A else "flag_readout",i,q,[(0,),(1,)],[1-p,p],i+1,True)
        if include_memory:
            for qubit in range(N+1+int(config.flagged)):
                event("memory",i,(qubit,),[(j,) for j in range(4)],memory_weights(config,op.duration),
                      i if op.kind=="measure" else i+1)
    return events


def exact_distribution(config=FlagCircuit(),include_memory=True):
    """Joint P(true syndrome,logical class,reported syndrome,flag mask)."""
    size=4*NS**3;idx=np.arange(size)
    d=np.zeros(size);d[0]=1
    for ev in fault_locations(config,include_memory):
        k={}
        for p,sig in zip(ev["p"],ev["signatures"]):
            if p:k[sig[0]]=k.get(sig[0],0.)+p
        d=sum(p*d[idx^j] for j,p in k.items())
    if not np.isclose(d.sum(),1,rtol=0,atol=1e-9):raise RuntimeError("probability not normalized")
    return (d/d.sum()).reshape(NS,4,NS,NS)


def exposure(config):
    ops=schedule(config);n=N+1+int(config.flagged)
    elapsed=sum(o.duration for o in ops)
    total=n*elapsed;active=sum(len(o.qubits)*o.duration for o in ops)
    control=total if config.layout=="all_control" else active if config.layout=="active_only" else 0.
    storage=max(0.,total-control)
    two=sum(o.kind in ("CX","CZ") for o in ops)
    survive=math.exp(-control*config.control_loss_s_inv-storage*config.storage_loss_s_inv)*(1-config.gate_loss_probability)**two
    return {"elapsed_s":elapsed,"peak_ions":n,"two_ion_gates":two,
            "flag_gates":sum(o.kind=="CX" and o.qubits[1]==F for o in ops),
            "control_ion_seconds":control,"storage_ion_seconds":storage,
            "assumed_survival_probability":survive,"assumed_abort_probability":1-survive}


def decoders(config,joint):
    """MAP using recorded syndrome and flag or ignoring flags; strict metric."""
    flat=joint.reshape(NS*4,NS,NS)
    aware=flat.argmax(axis=0)
    ignored=np.repeat(flat.sum(axis=2).argmax(axis=0)[:,None],NS,axis=1)
    minimum=np.repeat((np.arange(NS)*4+minimal_frame(config))[:,None],NS,axis=1)
    return {"minimum":minimum,"ignore_flags":ignored,"flag_aware":aware}


def metrics(config,joint,frame,postselect=False):
    """Strict success and logical fidelity count every aborted trial as zero."""
    residual=np.zeros((NS,4))
    for o,f in itertools.product(range(NS),repeat=2):
        if postselect and f:continue
        s,l=divmod(int(frame[o,f]),4)
        residual+=joint[np.arange(NS)^s][:,np.arange(4)^l,o,f]
    accept=float(residual.sum());identity=float(residual[:,0].sum())
    strict=float(residual[0,0]);survive=exposure(config)["assumed_survival_probability"]
    return {"accept_given_electronic_survival":accept,
            "strict_success_given_accept":strict/accept if accept else None,
            "logical_error_given_accept":max(0.,1-identity/accept) if accept else None,
            "average_fidelity_given_accept":(1+2*identity/accept)/3 if accept else None,
            "residual_syndrome_given_accept":float(residual[1:].sum()/accept) if accept else None,
            "overall_acceptance":survive*accept,
            "unconditional_strict_success":survive*strict,
            "unconditional_average_fidelity":survive*(accept+2*identity)/3}


def oracle_success(joint,aware=True):
    """Upper bound with true final syndrome known perfectly; not a circuit."""
    p=joint.sum(axis=2)
    if not aware:p=p.sum(axis=2,keepdims=True)
    return float(np.max(p,axis=1).sum())


def audit(config=FlagCircuit(),include_memory=False):
    """Single-fault distinguishability, including the no-fault possibility.

    A record is ambiguous if it can correspond to different logical
    classes for the same true syndrome and flag mask. This is evaluated
    both using an oracle final syndrome and using the actually measured
    syndrome (latter also requires matching final syndrome).
    """
    minimum=minimal_frame(config);rows=[]
    for e in fault_locations(config,include_memory):
        for p,sig in zip(e["choices"][1:],e["signatures"][1:]):
            _,s,l,o,f,string=sig
            rows.append({"location":e["index"],"kind":e["kind"],"qubits":str(e["qubits"]),
                "fault":"".join(PAULI_CHARS[j] for j in p),"data_error":string,
                "data_weight":sum(x!="I" for x in string),"true_syndrome":s,
                "logical_class":l,"reported_syndrome":o,"flag_mask":f,
                "minimum_weight_failure":bool(l!=minimum[s])})
    oracle_groups={(0,0):{0}};observed_groups={(0,0):{0}}
    for r in rows:
        oracle_groups.setdefault((r["true_syndrome"],r["flag_mask"]),set()).add(r["logical_class"])
        observed_groups.setdefault((r["reported_syndrome"],r["flag_mask"]),set()).add(4*r["true_syndrome"]+r["logical_class"])
    for r in rows:
        r["oracle_ambiguous"]=len(oracle_groups[(r["true_syndrome"],r["flag_mask"])])>1
        r["observed_ambiguous"]=len(observed_groups[(r["reported_syndrome"],r["flag_mask"])])>1
    return rows


def audit_summary(rows):
    bad=[r for r in rows if r["minimum_weight_failure"]]
    return {"fault_types":len(rows),"multi_data_fault_types":sum(r["data_weight"]>=2 for r in rows),
            "minimum_weight_failure_types":len(bad),
            "flagged_minimum_weight_failure_types":sum(bool(r["flag_mask"]) for r in bad),
            "unflagged_minimum_weight_failure_types":sum(not r["flag_mask"] for r in bad),
            "oracle_ambiguous_fault_types":sum(r["oracle_ambiguous"] for r in rows),
            "actual_record_ambiguous_fault_types":sum(r["observed_ambiguous"] for r in rows)}


def monte_carlo(config,joint,runs=20000,seed=3401):
    integer("runs",runs,1);integer("seed",seed,0)
    rng=np.random.default_rng(seed);packed=np.zeros(runs,dtype=np.int64)
    for e in fault_locations(config):
        i=rng.choice(len(e["p"]),size=runs,p=e["p"])
        packed^=np.array([s[0] for s in e["signatures"]])[i]
    state=packed//(NS*NS);o=packed//NS%NS;f=packed%NS
    out={}
    for name,frame in decoders(config,joint).items():
        p=float(np.mean((state^frame[o,f])==0))
        out[name]={"strict_success":p,"mc_se":math.sqrt(p*(1-p)/runs)}
    out["flag_probability"]=float(np.mean(f!=0))
    return out


def evaluate(config=FlagCircuit(),runs=20000,seed=3401):
    j=exact_distribution(config)
    frames=decoders(config,j)
    result={k:metrics(config,j,v) for k,v in frames.items()}
    result["flag_postselection"]=metrics(config,j,frames["flag_aware"],True)
    return {"config":asdict(config),**exposure(config),
            "flag_probability_given_survival":float(j[:,:,:,1:].sum()),
            "decoders":result,"oracle_with_flags":oracle_success(j),
            "oracle_without_flags":oracle_success(j,False),
            "primitive_fault_audit":audit_summary(audit(config)),
            "including_memory_fault_audit":audit_summary(audit(config,True)),
            "monte_carlo":monte_carlo(config,j,runs,seed)}


def write_csv(path,rows):
    with path.open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)


def run(output_dir=Path("results/EXP-034"),runs=20000,seed=3401):
    dest=Path(output_dir);dest.mkdir(parents=True,exist_ok=True)
    base=FlagCircuit()
    configs={"bare":replace(base,flagged=False),"interior_flag":base,
             "outer_flag":replace(base,placement="outer"),
             "flag_ideal_storage":replace(base,layout="ideal_storage"),
             "flag_all_control":replace(base,layout="all_control"),
             "low_gate_error":replace(base,p_two=.001),
             "high_gate_error":replace(base,p_two=.02),
             "noisy_flag_readout":replace(base,flag_readout_error=.1),
             "fast_gate_sensitivity":replace(base,ms_s=base.ms_s/4,local_overhead_s=base.local_overhead_s/4),
             "no_memory_dephasing":replace(base,pure_dephasing_s_inv=0.)}
    summary={"species":SPECIES,"encoding":ENCODING,"nuclear_T1_s":NUCLEAR_T1_S,
             "EB_pi_benchmark_s":PI_PULSE_DURATION_S,"MS_model_time_s":MS_TIME_S,
             "control_lifetime_s":ELECTRONIC_7S_LIFETIME_S,
             "status":"explicit ideal Clifford flag circuits with independent Pauli faults; assumed perfect electronic-loss abort; no fault-tolerant device claim",
             "cases":{}}
    print("EXP-034: 229Th3+ flag-ancilla correlated-error protection")
    print(f"MS time anchor: {1000*MS_TIME_S:.3f} ms; 7S lifetime: {ELECTRONIC_7S_LIFETIME_S:.3f} s")
    flat=[]
    for name,cfg in configs.items():
        x=evaluate(cfg,runs,seed);summary["cases"][name]=x
        a=x["primitive_fault_audit"];b=x["decoders"]["flag_aware"]
        print(f"{name:22s} t={x['elapsed_s']:.4f}s survival={x['assumed_survival_probability']:.6f} strict={b['strict_success_given_accept']:.6f} unflagged hook-failure types={a['unflagged_minimum_weight_failure_types']} oracle ambiguities={a['oracle_ambiguous_fault_types']}")
        for decoder,r in x["decoders"].items():
            flat.append({"case":name,"decoder":decoder,**exposure(cfg),**r})
    write_csv(dest/"flag_comparison.csv",flat)
    for name,cfg in (("bare",replace(base,flagged=False)),("interior",base),("outer",replace(base,placement="outer"))):
        write_csv(dest/(name+"_single_fault_audit.csv"),audit(cfg,True))
    write_csv(dest/"flag_schedule.csv",[{"index":i,**asdict(o)} for i,o in enumerate(schedule(base))])
    (dest/"flag_ancilla_summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False),encoding="utf-8")
    print("Saved",dest)
    return summary


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir",type=Path,default=Path("results/EXP-034"))
    parser.add_argument("--runs",type=int,default=20000)
    parser.add_argument("--seed",type=int,default=3401)
    a=parser.parse_args();run(a.output_dir,a.runs,a.seed)
