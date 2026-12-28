"""EXP-039: leakage-aware two-qubit and simultaneous RB for 229Th3+."""
from __future__ import annotations
import argparse,csv,json,math
from dataclasses import dataclass,asdict,replace
from collections import deque
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares
from .exp021_sidebands import integer,nonnegative,NOMINAL_PI_S
from .exp022_entanglement import (I,X,Z,HAD,TARGET,Gate,Noise,gate_parameters,
                                   reduced_spin,NUCLEAR_T1_S)
from .exp025_teleportation import local_idle
from .exp038_chain_junction import Chain,simulate,internal_channel,SPECIES,ENCODING
from . import exp019_storage as storage

S=np.diag([1,1j]); I4=np.eye(4,dtype=complex)
GATES=(np.kron(HAD,I),np.kron(I,HAD),np.kron(S,I),np.kron(I,S),TARGET)
ZZ=np.kron(Z,Z)
GS=np.zeros((4,4),complex);GS[0,0]=1
LENGTHS=(0,1,2,4,8,16,32)

@dataclass(frozen=True)
class Settings:
    h_time_s:float=NOMINAL_PI_S/2
    h_loss_s_inv:float=1/.6-math.log(.98)/NOMINAL_PI_S
    h_phase_rad:float=.01
    dephasing_s_inv:float=.1
    nuclear_decay_s_inv:float=1/NUCLEAR_T1_S
    ms_detuning_hz:float=1.
    ms_heating_quanta_s:float=10.
    crosstalk_rad:float=.05
    spectator_readout_contrast:float=.99
    storage_hold_s:float=.01
    readout_flip:float=.01
    def __post_init__(self):
        for k in ("h_time_s","h_loss_s_inv","dephasing_s_inv","nuclear_decay_s_inv",
                  "ms_heating_quanta_s","storage_hold_s"):
            nonnegative(k,getattr(self,k))
        for k in ("h_phase_rad","ms_detuning_hz","crosstalk_rad"):
            if not math.isfinite(getattr(self,k)):raise ValueError(k+" must be finite")
        for k in ("spectator_readout_contrast","readout_flip"):
            if not 0<=getattr(self,k)<=1:raise ValueError(k+" outside [0,1]")

def key(u):
    """Global-phase-independent key, stable under roundoff for Clifford products."""
    flat=np.asarray(u).ravel()
    nz=np.flatnonzero(abs(flat)>1e-7)
    if not len(nz):raise ValueError("zero matrix")
    v=flat*np.exp(-1j*np.angle(flat[nz[0]]))
    return tuple(np.rint(np.r_[v.real,v.imag]*1e8).astype(np.int64))

def group(generators=GATES):
    dim=generators[0].shape[0]
    us=[np.eye(dim,dtype=complex)]; parents=[(-1,-1)]
    lookup={key(us[0]):0}
    for i,u in enumerate(us):
        for j,g in enumerate(generators):
            v=g@u;k=key(v)
            if k not in lookup:
                lookup[k]=len(us);us.append(v);parents.append((i,j))
    expected={2:24,4:11520}[dim]
    if len(us)!=expected:raise RuntimeError("incomplete Clifford group")
    return np.array(us),parents,lookup

def superop(fn,d=4):
    out=np.empty((d*d,d*d),complex)
    for k in range(d*d):
        a=np.zeros((d,d),complex);a.flat[k]=1
        out[:,k]=fn(a).ravel()
    return out

def unitary(u):
    return np.kron(u,u.conj())

def damping(rho,t,p,side=None):
    b=math.exp(-p.nuclear_decay_s_inv*t)
    c=math.exp(-(p.nuclear_decay_s_inv/2+p.dephasing_s_inv)*t)
    for k in ((0,1) if side is None else (side,)):
        rho=local_idle(rho,b,c,k)
    return rho

def ms_channel(p=Settings(),nbar=.05):
    gate=Gate(detuning_error_hz=p.ms_detuning_hz)
    noise=Noise(nbar=nbar,heating_quanta_s=p.ms_heating_quanta_s)
    t=gate_parameters(gate)["gate_time_s"]
    return superop(lambda r:damping(reduced_spin(r,gate,noise,unconditional=True),t,p)),t

def primitive_channels(p=Settings(),nbar=.05):
    ch=[];times=[]
    for side in (0,1):
        phase=np.diag([np.exp(-.5j*p.h_phase_rad),np.exp(.5j*p.h_phase_rad)])
        u=np.kron(phase,I) if side==0 else np.kron(I,phase)
        v=u@GATES[side];t=p.h_time_s
        # H drives one ion; both idle/dephase during pulse; loss on addressed ion.
        ch.append(superop(lambda r,v=v,t=t:math.exp(-p.h_loss_s_inv*t)*damping(v@r@v.conj().T,t,p)))
        times.append(t)
    ch.extend([unitary(GATES[2]),unitary(GATES[3])]);times.extend([0.,0.])
    c,t=ms_channel(p,nbar);ch.append(c);times.append(t)
    return ch,times

def compile_channels(parents,primitive,times):
    d=primitive[0].shape[0];out=np.empty((len(parents),d,d),complex)
    duration=np.zeros(len(parents));counts=np.zeros((len(parents),len(primitive)),int)
    out[0]=np.eye(d)
    for i,(parent,g) in enumerate(parents[1:],1):
        out[i]=primitive[g]@out[parent]
        duration[i]=duration[parent]+times[g]
        counts[i]=counts[parent];counts[i,g]+=1
    return out,duration,counts

def depolarizing(p,survival=1.,d=4):
    if not 0<=p<=1 or not 0<=survival<=1:raise ValueError("invalid probability")
    v=np.eye(d).ravel()
    return survival*(p*np.eye(d*d)+(1-p)*np.outer(v,v)/d)

def direct_metrics(us,ch):
    d=us.shape[1];v=np.eye(d).ravel()
    ideal=us[:,:,None,:,None]*us[:,None,:,None,:].conj()
    ideal=ideal.reshape(len(us),d*d,d*d)
    fe=np.einsum("nij,nij->n",ideal.conj(),ch).real/(d*d)
    surv=np.einsum("i,nij,j->n",v,ch,v).real/d
    avg=(d*fe+surv)/(d+1)
    return {"mean_unconditional_fidelity":float(avg.mean()),
            "mean_survival":float(surv.mean()),
            "survival_weighted_conditional_fidelity":float(avg.sum()/surv.sum()) if surv.sum()>1e-15 else None}

def sequences(lengths,samples,seed,group_size):
    integer("samples",samples,2);integer("seed",seed)
    if len(set(lengths))!=len(lengths) or not len(lengths):raise ValueError("unique lengths required")
    rng=np.random.default_rng(seed)
    for m in lengths:integer("length",m)
    return {m:rng.integers(group_size,size=(samples,m)) for m in lengths}

def transport_channel(c=Chain(),result=None):
    result=simulate(c) if result is None else result
    f=result["final"]
    t=f["elapsed_s"];ph=f.get("phase_rad",[0,0]);rows=result["rows"]
    intervals=np.diff([0]+[r["elapsed_s"] for r in rows]);sq=float(intervals@intervals)
    coolings=len(rows) if c.cooling_s>0 else 0
    return superop(lambda r:f["logical_survival"]*internal_channel(r,c,t,np.asarray(ph),sq,coolings,True)),t

def local_pair_channel(a,b):
    # Reshape row-major density into (bra A,ket A,bra B,ket B).
    def apply(r):
        v=r.reshape(2,2,2,2).transpose(0,2,1,3).reshape(4,4)
        return (a@v@b.T).reshape(2,2,2,2).transpose(0,2,1,3).reshape(4,4)
    return superop(apply)

def storage_channel(p=Settings()):
    ch=storage.roundtrip_channel(p.storage_hold_s)
    def logical(r):
        a=np.zeros((storage.N,storage.N),complex);a[np.ix_(storage.CONTROL,storage.CONTROL)]=r
        out=storage.unvec(ch@storage.vec(a))
        return out[np.ix_(storage.CONTROL,storage.CONTROL)]
    single=superop(logical,2)
    return local_pair_channel(single,single),p.storage_hold_s+2*storage.Transfer().pi_time_s

def readout_zero(r,flip):
    # independent assignment flips on retained logical states; loss rejected.
    w=np.array([(1-flip)**2,flip*(1-flip),flip*(1-flip),flip**2])
    return float(w@r.diagonal().real)

def sequence_result(indices,us,lookup,ch,durations,interleave=None,insert=None,insert_time=0.,every=False):
    total=I4.copy();r=GS.ravel();elapsed=0.;mid=len(indices)//2
    for i,k in enumerate(indices):
        if insert is not None and not every and i==mid:r=insert@r;elapsed+=insert_time
        r=ch[k]@r;total=us[k]@total;elapsed+=durations[k]
        if interleave is not None:
            op,c,t=interleave;r=c@r;total=op@total;elapsed+=t
        if insert is not None and every:r=insert@r;elapsed+=insert_time
    if insert is not None and not every and mid==len(indices):r=insert@r;elapsed+=insert_time
    inverse=lookup[key(total.conj().T)]
    return (ch[inverse]@r).reshape(4,4),elapsed+durations[inverse]

def fit_decay(m,y,offset=True):
    m=np.array(m,float);y=np.array(y,float)
    # Flat traces cannot identify a decay constant.
    if len(m)<4 or np.ptp(y)<1e-9:return {"p":None,"A":None,"B":None,"rmse":None}
    def pred(x):return x[0]*x[1]**m+(x[2] if offset else 0)
    x=least_squares(lambda x:pred(x)-y,[max(.01,y[0]-y[-1]),.95,max(0.,y[-1])] if offset else [max(.01,y[0]),.95],
                    bounds=(0,1),max_nfev=3000)
    return {"p":float(x.x[1]),"A":float(x.x[0]),"B":float(x.x[2]) if offset else 0.,
            "rmse":float(np.sqrt(np.mean(x.fun**2)))}

def stats(values):
    a=np.array(values,float)
    return float(a.mean()),float(a.std(ddof=1)/math.sqrt(len(a)))

def rb(seq,us,lookup,ch,durations,p=Settings(),shots=200,seed=229,**kwargs):
    integer("shots",shots);rng=np.random.default_rng(seed);rows=[]
    for m,indices in seq.items():
        vals=[]
        for ids in indices:
            r,t=sequence_result(ids,us,lookup,ch,durations,**kwargs)
            survival=float(np.clip(np.trace(r).real,0,1));z=float(np.clip(r[0,0].real,0,survival))
            reported=float(np.clip(readout_zero(r,p.readout_flip),0,1))
            vals.append((z,survival,reported,t,rng.binomial(shots,reported)/shots if shots else 0.))
        vals=np.array(vals);row={"m":m}
        for i,n in enumerate(("true_00","survival","reported_00","elapsed_s","sampled_00")):
            row[n],row[n+"_sem"]=stats(vals[:,i])
        if not shots:row["sampled_00"]=row["sampled_00_sem"]=None
        row["conditional_00"]=row["true_00"]/row["survival"] if row["survival"]>0 else None
        valid=vals[:,1]>0
        conditional=vals[valid,0]/vals[valid,1]
        row["uniform_sequence_conditional_00"]=float(conditional.mean()) if len(conditional) else None
        row["uniform_sequence_conditional_sem"]=stats(conditional)[1] if len(conditional)>1 else None
        row["expected_surviving_shots"]=row["survival"]*shots*len(vals) if shots else None
        rows.append(row)
    fits={k:fit_decay([r["m"] for r in rows],[r[k] for r in rows],k!="survival") if all(r[k] is not None for r in rows) else None
          for k in ("true_00","survival","conditional_00","reported_00")}
    f=fits["conditional_00"];decay=f["p"] if f else None
    return {"rows":rows,"fits":fits,"conditional_rb_error_proxy":.75*(1-decay) if decay is not None else None}

def simultaneous(seq_a,seq_b,p=Settings(),angle=0.,disturbance=1.):
    """Two independently sampled 1q Cliffords per matched layer, shared ZZ proxy.
    Conditional logical map only; this test isolates crosstalk, not gate loss.
    """
    us,_,lookup=group((HAD,S))
    cross=math.cos(angle/2)*I4-1j*math.sin(angle/2)*ZZ
    rows=[]
    for m,aa in seq_a.items():
        vals=[]
        for a,b in zip(aa,seq_b[m]):
            total_a=I.copy();total_b=I.copy();r=GS.copy()
            for i,j in zip(a,b):
                total_a=us[i]@total_a;total_b=us[j]@total_b
                u=cross@np.kron(us[i],us[j]);r=u@r@u.conj().T
                r=local_idle(r,1.,disturbance,1)
            u=cross@np.kron(total_a.conj().T,total_b.conj().T)
            r=u@r@u.conj().T
            r=local_idle(r,1.,disturbance,1)
            vals.append((r[0,0].real+r[1,1].real,r[0,0].real+r[2,2].real,r[0,0].real))
        row={"m":m}
        for i,n in enumerate(("ion_a_zero","ion_b_zero","joint_00")):
            row[n],row[n+"_sem"]=stats(np.asarray(vals)[:,i])
        rows.append(row)
    return rows

def run(output_dir=Path("results/EXP-039"),samples=48,shots=200,seed=229):
    dest=Path(output_dir);dest.mkdir(parents=True,exist_ok=True)
    p=Settings();us,parents,lookup=group();seq=sequences(LENGTHS,samples,seed,len(us))
    prim,times=primitive_channels(p);ch,duration,counts=compile_channels(parents,prim,times)
    ideal=np.array([unitary(u) for u in us]);syn=depolarizing(.98)@ideal
    chain=Chain();motion=simulate(chain);transport,t=transport_channel(chain,motion);store,ts=storage_channel(p)
    # At merged endpoint the lowest frequency is axial COM for default Chain.
    # Thermal-equivalent occupation proxy; not an exact multimode channel.
    com_n=motion["final"]["mode_nbar_after_cooling"][0]
    post_prim,post_times=primitive_channels(p,com_n)
    post_ch,post_duration,_=compile_channels(parents,post_prim,post_times)
    ms,tm=ms_channel(p)
    configs={"ideal":(ideal,duration,{}),"depolarizing_calibration":(syn,duration,{}),
             "physical_reference":(ch,duration,{}),"interleaved_ms":(ch,duration,{"interleave":(TARGET,ms,tm)}),
             "post_transport":(ch,duration,{"insert":transport,"insert_time":t}),
             "transport_every_clifford":(ch,duration,{"insert":transport,"insert_time":t,"every":True}),
             "post_transport_com_thermal_proxy":(post_ch,post_duration,{"insert":transport,"insert_time":t}),
             "storage_retrieval":(ch,duration,{"insert":store,"insert_time":ts})}
    result={"species":SPECIES,"encoding":ENCODING,"status":"simulated, assumption-based RB; no hardware benchmarking",
            "settings":asdict(p),"seed":seed,"samples":samples,"shots":shots,"two_qubit_cliffords":len(us),
            "mean_primitive_counts":counts.mean(axis=0).tolist(),"mean_clifford_duration_s":float(duration.mean()),
            "direct_physical_metrics":direct_metrics(us,ch),"ms_gate_duration_s":tm,"transport_duration_s":t,"storage_roundtrip_s":ts,"post_transport_com_thermal_proxy_nbar":com_n,"cases":{}}
    print("EXP-039: 229Th3+ two-qubit, interleaved, simultaneous and transport RB")
    print("Uniform full two-qubit Clifford group:",len(us))
    print("Direct physical mean unconditional Clifford fidelity:",result["direct_physical_metrics"]["mean_unconditional_fidelity"])
    rows=[]
    for name,(channels,durs,kw) in configs.items():
        r=rb(seq,us,lookup,channels,durs,p,shots,seed+2,**kw);result["cases"][name]=r
        last=r["rows"][-1];conditional=last["conditional_00"]
        print(f"{name:28s} m={last['m']} P00={last['true_00']:.6g} survival={last['survival']:.6g} conditional={conditional if conditional is not None else 'N/A'}")
        rows.extend({"case":name,**x} for x in r["rows"])
    ref=result["cases"]["physical_reference"]["fits"]["conditional_00"]["p"]
    inter=result["cases"]["interleaved_ms"]["fits"]["conditional_00"]["p"]
    ratio=inter/ref if ref is not None and ref>0 and inter is not None else None
    result["interleaved_conditional_ratio_heuristic"]={"p_ratio":ratio,"r_proxy":.75*(1-ratio) if ratio is not None and 0<=ratio<=1 else None,"status":"heuristic, not a rigorous fidelity estimate under gate-dependent leakage or very low expected survivors"}
    a=sequences(LENGTHS,samples,seed+3,24);b=sequences(LENGTHS,samples,seed+4,24)
    result["simultaneous"]={}
    simrows=[]
    for name,angle,dist in (("no_crosstalk",0.,1.),("zz_crosstalk",p.crosstalk_rad,1.),
                            ("zz_plus_spectator_readout_proxy",p.crosstalk_rad,p.spectator_readout_contrast)):
        r=simultaneous(a,b,p,angle,dist);result["simultaneous"][name]=r
        simrows.extend({"case":name,**x} for x in r);print(name,"joint P00(m=32):",r[-1]["joint_00"])
    (dest/"advanced_rb_summary.json").write_text(json.dumps(result,indent=2,allow_nan=False),encoding="utf-8")
    for name,data in (("two_qubit_rb.csv",rows),("simultaneous_rb.csv",simrows)):
        with (dest/name).open("w",newline="",encoding="utf-8") as f:
            w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
    print("Saved",dest)
    return result

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir",type=Path,default=Path("results/EXP-039"))
    parser.add_argument("--samples",type=int,default=48)
    parser.add_argument("--shots",type=int,default=200)
    parser.add_argument("--seed",type=int,default=229)
    args=parser.parse_args()
    run(args.output_dir,args.samples,args.shots,args.seed)
