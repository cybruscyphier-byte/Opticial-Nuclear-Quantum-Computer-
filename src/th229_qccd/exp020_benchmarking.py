"""EXP-020: leakage-aware single-qubit Clifford benchmarking, 229Th3+."""
from __future__ import annotations

import argparse
import csv
import json
import math
from collections import deque
from dataclasses import replace
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

from .exp014_branching import G,E,M,LOSS,N,CODE,Parameters,ket,projector,vec,unvec
from .exp017_single_qubit import (I,X,Y,Z,rx,ry,rz,ideal_rotation,sequence_channel,
                                 Control,gate_metrics,unitary_channel,pulse_duration)
from .exp016_spam import assignment_matrix
from .exp018_coherence import idle_channel
from . import exp019_storage as storage

PAULIS=(X,Y,Z)
PRIMITIVES=(rx(math.pi/2),rx(-math.pi/2),ry(math.pi/2),ry(-math.pi/2),
            rz(math.pi/2),rz(-math.pi/2))


def clifford_key(u):
    """Canonical signed Pauli permutation, insensitive to global phase."""
    a=np.array([[np.trace(p@u@q@u.conj().T).real/2 for q in PAULIS] for p in PAULIS])
    b=np.rint(a).astype(int)
    if not np.allclose(a,b,atol=1e-8) or not np.array_equal(b.T@b,np.eye(3,dtype=int)) or round(np.linalg.det(b))!=1:
        raise ValueError("not a single-qubit Clifford")
    return tuple(b.ravel())


def cliffords():
    """Breadth-first shortest primitive-count decomposition of 24 Cliffords."""
    group=[(I.copy(),())]
    seen={clifford_key(I)}
    pending=deque([0])
    while pending:
        i=pending.popleft()
        u,seq=group[i]
        for r in PRIMITIVES:
            v=ideal_rotation(r)@u
            k=clifford_key(v)
            if k not in seen:
                seen.add(k); pending.append(len(group)); group.append((v,seq+(r,)))
    if len(group)!=24: raise RuntimeError("Clifford generation failed")
    return group


def group_tables(group):
    lookup={clifford_key(u):i for i,(u,_) in enumerate(group)}
    mult=np.array([[lookup[clifford_key(a@b)] for b,_ in group] for a,_ in group],int)
    inv=np.array([lookup[clifford_key(u.conj().T)] for u,_ in group],int)
    return mult,inv


def lift(u):
    full=np.eye(N,dtype=complex)
    full[np.ix_(CODE,CODE)]=u
    return unitary_channel(full)


def channels(group,p=Parameters(),control=Control(),ideal=False):
    if ideal: return [lift(u) for u,_ in group]
    return [sequence_channel(seq,p,control) for _,seq in group]


def simple_noise(p=1.,survival=1.):
    """Synthetic gate-independent test channel: depolarization + absorbing leakage.

    Residual intermediate and outside states are left unchanged; coherence
    between code and outside is discarded. Not a physical Th-229 noise model.
    """
    if not 0<=p<=1 or not 0<=survival<=1:
        raise ValueError("p and survival must be in [0,1]")
    c=np.zeros((N*N,N*N),complex)
    for j in range(N):
        for i in range(N):
            a=np.zeros((N,N),complex)
            if i in CODE and j in CODE:
                a[i,j]=survival*p
                if i==j:
                    a[G,G]+=survival*(1-p)/2
                    a[M,M]+=survival*(1-p)/2
                    a[LOSS,LOSS]+=1-survival
            elif i==j: a[i,i]=1
            c[:,i+j*N]=vec(a)
    return c


def storage_bridge(t,forward=storage.Transfer(),backward=None,
                   memory=storage.Storage(),rates=storage.Rates(),correction_rad=0.):
    """Apply EXP-019 return map to logical code; unresolved states -> LOSS.

    On insertion, discard residual E and LOSS coherences with the code.
    On return, unreturned S or L population becomes LOSS. This is a
    conservative interface convention, not a physical heralding protocol.
    """
    ch=storage.roundtrip_channel(t,forward,backward,memory,rates,correction_rad)
    result=np.zeros((N*N,N*N),complex)
    for j in range(N):
        for i in range(N):
            out=np.zeros((N,N),complex)
            if i in CODE and j in CODE:
                a=np.zeros((storage.N,storage.N),complex)
                a[storage.CONTROL[CODE.index(i)],storage.CONTROL[CODE.index(j)]]=1
                q=storage.unvec(ch@storage.vec(a))
                out[np.ix_(CODE,CODE)]=q[np.ix_(storage.CONTROL,storage.CONTROL)]
                out[LOSS,LOSS]=sum(q[k,k] for k in (storage.SG,storage.SM,storage.LOSS))
            elif i==j:
                out[LOSS,LOSS]=1
            result[:,i+j*N]=vec(out)
    return result


def recovery_index(indices,mult,inv,interleave=None):
    total=0
    for k in indices:
        total=mult[k,total]
        if interleave is not None: total=mult[interleave,total]
    return int(inv[total])


def random_sequences(lengths,samples=64,seed=229):
    if isinstance(samples,bool) or not isinstance(samples,(int,np.integer)) or samples<2:
        raise ValueError("samples must be integer >=2")
    if not lengths or any(isinstance(x,bool) or not isinstance(x,(int,np.integer)) or x<0 for x in lengths):
        raise ValueError("lengths must be nonnegative integers")
    if len(set(lengths))!=len(lengths): raise ValueError("lengths must be unique")
    rng=np.random.default_rng(seed)
    return {int(m):rng.integers(0,24,size=(samples,m)) for m in lengths}


def sequence_result(indices,ch,mult,inv,interleave=None,insert=None,initial=None):
    """Noise acts on random Cliffords AND the compiled inverse; m excludes inverse."""
    v=vec(projector(ket(G))) if initial is None else vec(initial)
    mid=len(indices)//2
    for i,k in enumerate(indices):
        if insert is not None and i==mid: v=insert@v
        v=ch[k]@v
        if interleave is not None: v=ch[interleave]@v
    if insert is not None and mid==len(indices): v=insert@v
    v=ch[recovery_index(indices,mult,inv,interleave)]@v
    return unvec(v)


def direct_metrics(group,ch):
    metrics=[gate_metrics(c,u) for (u,_),c in zip(group,ch)]
    f=float(np.mean([m["average_fidelity"] for m in metrics]))
    s=float(np.mean([m["average_logical_survival"] for m in metrics]))
    outside=[]
    for state in (E,LOSS):
        outside.append(float(np.mean([sum(unvec(c@vec(projector(ket(state))))[i,i].real
                                         for i in CODE) for c in ch])))
    return {"mean_clifford_fidelity":f,"mean_clifford_infidelity":1-f,
            "mean_logical_survival":s,"mean_leakage":1-s,
            "survival_weighted_conditional_fidelity":f/s if s>1e-12 else None,
            "seepage_from_intermediate":outside[0],"seepage_from_loss":outside[1],
            "uniform_outside_seepage":float(np.mean(outside))}


def benchmark(sequences,ch,mult,inv,interleave=None,insert=None,shots=0,seed=230):
    if isinstance(shots,bool) or not isinstance(shots,(int,np.integer)) or shots<0:
        raise ValueError("shots must be a nonnegative integer")
    rng=np.random.default_rng(seed)
    assignment=assignment_matrix()
    rows=[]
    for length,seqs in sorted(sequences.items()):
        values=[]; empirical=[]
        for seq in seqs:
            rho=sequence_result(seq,ch,mult,inv,interleave,insert)
            pop=np.diag(rho).real
            p0,p1=float(pop[G]),float(pop[M])
            report=np.clip(pop@assignment,0.,1.)
            report=report/report.sum()
            values.append([p0,p1,p0+p1,p0-p1,float(pop[LOSS]),float(pop[E]),report[0]])
            if shots: empirical.append(rng.multinomial(shots,report)[0]/shots)
        a=np.asarray(values)
        means=a.mean(axis=0); se=a.std(axis=0,ddof=1)/math.sqrt(len(a))
        row=dict(zip(("true_zero","true_one","logical_survival","contrast","outside","intermediate","reported_zero"),map(float,means)))
        row.update({"m":length,"sequences":len(a),"shots_per_sequence":shots,
                    "true_zero_sequence_se":float(se[0]),"survival_sequence_se":float(se[2]),
                    "contrast_sequence_se":float(se[3]),"reported_zero_sequence_se":float(se[6]),
                    "conditional_zero":float(means[0]/means[2]) if means[2]>1e-12 else None,
                    "empirical_reported_zero":float(np.mean(empirical)) if shots else None,
                    "empirical_sequence_se":float(np.std(empirical,ddof=1)/math.sqrt(len(a))) if shots else None})
        rows.append(row)
    return rows


def fit_decay(rows,key,offset=True):
    """Descriptive least-squares fit A p^m + B; flat series is nonidentifiable."""
    x=np.array([r["m"] for r in rows],float); y=np.array([r[key] for r in rows],float)
    if len(x)<4 or len(set(x))<4 or not np.all(np.isfinite(y)):
        raise ValueError("fit needs >=4 distinct finite points")
    if np.ptp(y)<1e-9:
        return {"p":None,"A":None,"B":None,"rmse":float(np.std(y)),"status":"flat_nonidentifiable"}
    def pred(v):
        return v[0]*np.power(v[1],x)+(v[2] if offset else 0.)
    best=None
    for rate in (.3,.8,.95,.99,.999):
        v=[max(0.,min(1.,y[0]-(y[-1] if offset else 0.))),rate]
        if offset:v.append(float(np.clip(y[-1],-1.,1.)))
        fit=least_squares(lambda z:pred(z)-y,v,bounds=([0.,0.,-1.] if offset else [0.,0.],
                      [2.,1.,1.] if offset else [2.,1.]),max_nfev=3000)
        if best is None or np.sum(fit.fun**2)<np.sum(best.fun**2):best=fit
    a,p=map(float,best.x[:2]); b=float(best.x[2]) if offset else 0.
    rmse=float(np.sqrt(np.mean(best.fun**2)))
    return {"p":p,"A":a,"B":b,"rmse":rmse,
            "status":"descriptive_fit" if best.success else "optimizer_limit"}


def summarize(rows):
    fits={key:fit_decay(rows,key,offset=offset) for key,offset in (
        ("true_zero",True),("reported_zero",True),("contrast",False),("logical_survival",True))}
    if rows[0]["empirical_reported_zero"] is not None:
        fits["empirical_reported_zero"]=fit_decay(rows,"empirical_reported_zero")
    p=fits["true_zero"]["p"]
    return {"fits":fits,"conventional_rb_r_proxy":None if p is None else (1-p)/2,
            "interpretation":"descriptive only; leakage and gate-dependent errors invalidate a universal EPC interpretation"}


def interleaved_proxy(ref,inter):
    a=ref["fits"]["true_zero"]["p"]; b=inter["fits"]["true_zero"]["p"]
    if a is None or b is None or a<=1e-12:
        return {"r_proxy":None,"status":"unidentifiable"}
    ratio=b/a
    return {"p_ratio":ratio,"r_proxy":(1-ratio)/2 if 0<=ratio<=1 else None,
            "status":"heuristic_only" if 0<=ratio<=1 else "outside_physical_ratio"}


def run(output_dir=Path("results/EXP-020"),samples=64,shots=200,seed=229):
    dest=Path(output_dir); dest.mkdir(parents=True,exist_ok=True)
    group=cliffords(); mult,inv=group_tables(group)
    x_index=next(i for i,(u,_) in enumerate(group) if clifford_key(u)==clifford_key(X))
    seq=random_sequences([0,1,2,4,8,16,32,64,128],samples,seed)
    p=Parameters()
    physical=channels(group,p)
    coherent=channels(group,p,Control(duration_error=.05))
    ideal=channels(group,ideal=True)
    synthetic=[simple_noise(.98)@c for c in ideal]
    leaky=[simple_noise(.98,.99)@c for c in ideal]
    hold=.01
    bridge=storage_bridge(hold)
    bridge_dist=storage_bridge(hold,storage.Transfer(which_path_visibility=.99))
    direct=idle_channel(hold+.002)
    scenarios={
        "ideal":(ideal,None,None),
        "synthetic_depolarizing":(synthetic,None,None),
        "synthetic_leakage":(leaky,None,None),
        "reference_physical":(physical,None,None),
        "interleaved_X":(physical,x_index,None),
        "duration_error_5pct":(coherent,None,None),
        "storage_midpoint":(physical,None,bridge),
        "storage_visibility_0p99":(physical,None,bridge_dist),
        "direct_idle_midpoint":(physical,None,direct),
    }
    summary={"status":"simulated benchmarking, not measured device RB; no fault-tolerance claim",
             "seed":seed,"samples":samples,"shots":shots,"hold_s":hold,
             "direct_idle_s":hold+.002,"clifford_count":len(group),"interleaved_X_index":x_index,
             "parameters":vars(p),"cases":{},"compiler":[{"index":i,"primitive_count":len(seq),
             "nominal_drive_s":sum(pulse_duration(r,p) for r in seq)} for i,(_,seq) in enumerate(group)]}
    # Nested dataclass field in p needs conversion.
    from dataclasses import asdict
    summary["parameters"]=asdict(p)
    print("EXP-020: Single-qubit Clifford randomized benchmarking, 229Th3+")
    print(f"24 Cliffords; {samples} sequences per length; max m=128; seed={seed}.")
    print("Finite noisy inversion included; probabilities separate leakage and readout.")
    print("Case                         Direct mean F     True P0(m=32)    Survival(m=32)   Conditional P0")
    allrows=[]
    for label,(ch,inter,insert) in scenarios.items():
        rows=benchmark(seq,ch,mult,inv,inter,insert,shots,seed+1)
        fit=summarize(rows)
        dm=direct_metrics(group,ch)
        entry={"direct_clifford_metrics":dm,**fit,"trace":rows}
        summary["cases"][label]=entry
        r=next(x for x in rows if x["m"]==32)
        print(f"{label:28s} {dm['mean_clifford_fidelity']:14.6f} {r['true_zero']:16.6f} "
              f"{r['logical_survival']:17.6f} {r['conditional_zero']:16.6f}")
        for row in rows: allrows.append({"case":label,**row})
    summary["interleaved_X_ratio"]=interleaved_proxy(summary["cases"]["reference_physical"],summary["cases"]["interleaved_X"])
    summary["direct_X_fidelity"]=gate_metrics(physical[x_index],group[x_index][0])["average_fidelity"]
    print("Direct X fidelity:",f"{summary['direct_X_fidelity']:.6f}")
    print("Reference conventional RB proxy:",summary["cases"]["reference_physical"]["conventional_rb_r_proxy"])
    print("Interleaved ratio (not rigorous with leakage):",summary["interleaved_X_ratio"])
    print("NOTE: storage insertion is same-ion electronic storage, not EPC inter-ion handoff.")
    (dest/"rb_summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False),encoding="utf-8")
    with (dest/"rb_traces.csv").open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=list(allrows[0]));w.writeheader();w.writerows(allrows)
    print("Saved outputs in",dest)
    return summary


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir",type=Path,default=Path("results/EXP-020"))
    parser.add_argument("--samples",type=int,default=64)
    parser.add_argument("--shots",type=int,default=200)
    parser.add_argument("--seed",type=int,default=229)
    args=parser.parse_args()
    run(args.output_dir,args.samples,args.shots,args.seed)
