"""EXP-047 — Steane logical gates, circuit QEC and persistent leakage for 229Th3+."""
from __future__ import annotations
import argparse,csv,json,math
from dataclasses import asdict,dataclass,replace
from functools import lru_cache
from pathlib import Path
import numpy as np
from .exp031_encoded_handoff import pauli_table
from .exp045_reference_comparison import TH,valid,probability
from .exp046_environmental_noise import Settings,evaluate

SPECIES="229Th3+"
ENCODING="nuclear ground/isomer; active control loss sensitivity"
COL=np.arange(1,8,dtype=np.int64)
CHECKS=tuple(tuple(int(i) for i in np.flatnonzero(COL&(1<<r))) for r in range(3))
MASKS=np.arange(128,dtype=np.int64)
BITS=((MASKS[:,None]>>np.arange(7))&1).astype(bool)
WEIGHT=BITS.sum(axis=1)
SYND=np.bitwise_xor.reduce(BITS*COL,axis=1)
PARITY=WEIGHT%2
POW=1<<np.arange(7)

@dataclass(frozen=True)
class Noise:
    p1:float=.001
    p2:float=.003
    leak1:float=.0002
    leak2_per_ion:float=.0005
    idle_loss_rate:float=.001
    idle_t1_s:float=TH.t1_s
    idle_dephase_rate:float=.001
    common_z_rate:float=.0
    prep_flip:float=.001
    measure_flip:float=.001
    flag_detection:float=.98
    false_flag:float=.0001
    replacement_success:float=.99
    leak_spread:float=.25
    h_s:float=.004
    cx_s:float=.036439018491236284
    reset_s:float=.001
    measure_s:float=.001
    flag_s:float=.001
    def __post_init__(self):
        for k in ("p1","p2","leak1","leak2_per_ion","prep_flip","measure_flip","flag_detection",
                  "false_flag","replacement_success","leak_spread"):
            probability(k,getattr(self,k))
        for k in ("idle_loss_rate","idle_dephase_rate","common_z_rate"):
            valid(k,getattr(self,k))
        for k in ("idle_t1_s","h_s","cx_s","reset_s","measure_s","flag_s"):
            valid(k,getattr(self,k),strict=True)

def physical_noise():
    """Use EXP-046 nominal performance as a Pauli/erasure proxy, not calibration."""
    m=evaluate(Settings())
    p1=min(1,1.5*(1-m["X_conditional"]))
    pms=min(1,1.25*(1-m["MS_conditional"]))
    # Compose MS plus two assumed local rotations, one on each participant.
    p2=1-(1-pms)*(1-p1)**2
    l1=1-m["X_survival"]
    l2=1-math.sqrt(m["MS_survival"])*(1-l1)
    p=Noise(p1=p1,p2=p2,leak1=l1,leak2_per_ion=l2,idle_loss_rate=TH.idle_loss_s,
            idle_t1_s=m["effective_T1_s"],idle_dephase_rate=.1,common_z_rate=.1,
            prep_flip=.005,measure_flip=.01,flag_detection=.95,false_flag=.001,replacement_success=.95,
            h_s=TH.pi_s,cx_s=m["MS_duration_s"]+2*TH.pi_s)
    return p,m

def ideal_noise():
    # Very long T1 models vanishing relaxation at numerical precision.
    return Noise(p1=0,p2=0,leak1=0,leak2_per_ion=0,idle_loss_rate=0,idle_t1_s=1e30,
                 idle_dephase_rate=0,common_z_rate=0,prep_flip=0,measure_flip=0,
                 flag_detection=1,false_flag=0,replacement_success=1,leak_spread=0)

@lru_cache(None)
def decoder_table():
    """CSS minimum-outside-erasure-weight correction; deterministic ties."""
    out=np.empty((128,8),dtype=np.int64)
    for er in MASKS:
        outside=WEIGHT[MASKS&(~er&127)]
        cost=outside*8+WEIGHT
        for s in range(8):
            ids=MASKS[SYND==s]
            out[er,s]=ids[np.argmin(cost[ids])]
    return out

def encode_bits(a):
    return np.asarray(a,dtype=np.int64)@POW

def decode_css(x,z,erasures,sx=None,sz=None):
    """Masks x,z,known erasure mask; sx,sz are syndrome of X/Z errors."""
    x,z,erasures=np.broadcast_arrays(np.asarray(x,dtype=np.int64),np.asarray(z,dtype=np.int64),np.asarray(erasures,dtype=np.int64))
    if np.any((x<0)|(x>127)|(z<0)|(z>127)|(erasures<0)|(erasures>127)):raise ValueError("invalid mask")
    sx=SYND[x] if sx is None else np.asarray(sx,dtype=np.int64)
    sz=SYND[z] if sz is None else np.asarray(sz,dtype=np.int64)
    if np.any((sx<0)|(sx>7)|(sz<0)|(sz>7)):raise ValueError("invalid syndrome")
    table=decoder_table()
    return x^table[erasures,sx],z^table[erasures,sz]

def logical_state(x,z):
    """After zero syndrome, logical X/Z determined by parity of masks."""
    return PARITY[x]+2*PARITY[z]

def steane_basis():
    """Exact ideal codewords from the row space of the Hamming parity matrix."""
    rows=[sum(1<<i for i in q) for q in CHECKS]
    indices=[0]
    for x in rows:indices += [i^x for i in indices]
    v=np.zeros((2,128),complex)
    v[0,indices]=1/math.sqrt(8)
    v[1,[i^127 for i in indices]]=1/math.sqrt(8)
    return v

def repetition_failure(n,p):
    if isinstance(n,bool) or not isinstance(n,int) or n<1 or n%2==0:raise ValueError("odd positive n required")
    probability("p",p)
    return sum(math.comb(n,k)*p**k*(1-p)**(n-k) for k in range(n//2+1,n+1))

@lru_cache(None)
def exact_weights(code):
    """Precompute weight counts of successful errors for ideal recovery."""
    if code=="steane7":
        x,z=np.meshgrid(MASKS,MASKS,indexing="ij")
        xr,zr=decode_css(x,z,0)
        good=logical_state(xr,zr)==0
        w=WEIGHT[x|z];n=7
    elif code=="five5":
        err,s,l=pauli_table("five");w=(err!=0).sum(axis=1);n=5
        correction=np.array([l[np.flatnonzero(s==i)[np.argmin(w[s==i])]] for i in range(16)])
        good=l==correction[s]
    else:raise ValueError("unknown code")
    return n,np.bincount(w[good],minlength=n+1)

def exact_logical_error(code,p):
    probability("p",p)
    n,counts=exact_weights(code)
    success=sum(int(counts[w])*(p/3)**w*(1-p)**(n-w) for w in range(n+1))
    return min(1.,max(0.,1-success))

class Batch:
    """Batched binary symplectic Pauli frame plus persistent leakage flags."""
    def __init__(self,runs,n,p,seed):
        self.rng=np.random.default_rng(seed);self.p=p;self.runs=runs
        self.state=np.zeros((runs,n),dtype=np.uint8) # x+2z
        self.leak=np.zeros((runs,n),bool)
        self.bad_anc=np.zeros_like(self.leak)
        self.ever_leak=np.zeros(runs,bool)
        self.replacements=np.zeros(runs,int)
        self.missed=np.zeros(runs,int)
        self.spread=np.zeros(runs,int)
        self.anc_invalid=np.zeros(runs,int)
        self.aborted=np.zeros(runs,bool)
        self.elapsed=0.;self.counts={"H":0,"S":0,"CX":0,"reset":0,"measure":0,"flag":0}
    def rand(self,n):return self.rng.random((self.runs,n))
    def uniform_pauli(self,qs,mask):
        if len(qs):
            a=self.state[:,qs];a^=self.rng.integers(0,4,a.shape,dtype=np.uint8)*mask.astype(np.uint8);self.state[:,qs]=a
    def leak_event(self,qs,prob):
        if not len(qs):return
        before=self.leak[:,qs];new=(self.rand(len(qs))<prob)&~before
        self.leak[:,qs]=before|new
        self.ever_leak|=new.any(axis=1)
        # Replacement randomization is applied only at successful repair.
    def wait(self,t,data,driven=()):
        self.elapsed+=t
        qs=[q for q in data if q not in driven]
        if not qs or not t:return
        p=self.p;b=math.exp(-t/p.idle_t1_s);c=math.sqrt(b)*math.exp(-p.idle_dephase_rate*t)
        # Pauli twirl of amplitude damping/dephasing: px=py=(1-b)/4.
        px=(1-b)/4; pz=max(0.,(1+b-2*c)/4)
        u=self.rand(len(qs));active=~self.leak[:,qs]
        e=np.where(u<px,1,np.where(u<2*px,3,np.where(u<2*px+pz,2,0))).astype(np.uint8)
        self.state[:,qs]^=e*active
        self.leak_event(qs,-math.expm1(-p.idle_loss_rate*t))
        if p.common_z_rate:
            # Poisson parity of events, global Z across waiting live ions.
            common=self.rng.random((self.runs,1))<(-math.expm1(-2*p.common_z_rate*t)/2)
            self.state[:,qs]^=2*(common&~self.leak[:,qs]).astype(np.uint8)
    def single(self,qs,kind,data):
        qs=list(qs);self.counts[kind]+=len(qs)
        self.wait(self.p.h_s if kind=="H" else 0.,data,qs)
        a=self.state[:,qs];live=~self.leak[:,qs]
        trans=((a&1)<<1)|(a>>1) if kind=="H" else a^((a&1)<<1)
        a=np.where(live,trans,a).astype(np.uint8)
        if kind=="H":
            faults=(self.rand(len(qs))<self.p.p1)&live
            a^=self.rng.integers(1,4,a.shape,dtype=np.uint8)*faults
        self.state[:,qs]=a
        if kind=="H":self.leak_event(qs,self.p.leak1)
    def cx(self,controls,targets,data):
        a,b=list(controls),list(targets)
        self.counts["CX"]+=len(a);self.wait(self.p.cx_s,data,a+b)
        la,lb=self.leak[:,a],self.leak[:,b];live=~(la|lb)
        x=self.state[:,a].copy();y=self.state[:,b].copy()
        # Clifford CX propagation for live pair only.
        self.state[:,a]=x^(((y&2)*live).astype(np.uint8))
        self.state[:,b]=y^(((x&1)*live).astype(np.uint8))
        # Independent uniform nonidentity two-qubit Pauli conditional on fault.
        v=self.rng.integers(1,16,x.shape,dtype=np.uint8)*((self.rand(len(a))<self.p.p2)&live)
        self.state[:,a]^=v&3;self.state[:,b]^=v>>2
        # Lost partner can poison live ion, and makes contacting syndrome
        # ancilla record random (checked at measurement).
        ma=(~la&lb)&(self.rand(len(a))<self.p.leak_spread)
        mb=(la&~lb)&(self.rand(len(b))<self.p.leak_spread)
        self.uniform_pauli(a,ma);self.uniform_pauli(b,mb)
        self.spread+=ma.sum(axis=1)+mb.sum(axis=1)
        self.bad_anc[:,a]|=lb;self.bad_anc[:,b]|=la
        self.leak_event(a,self.p.leak2_per_ion);self.leak_event(b,self.p.leak2_per_ion)
    def reset_ancilla(self,qs,data):
        qs=list(qs);self.counts["reset"]+=len(qs);self.wait(self.p.reset_s,data)
        # Ancilla replacement at every check assumed available; reset bit noise.
        self.leak[:,qs]=False;self.bad_anc[:,qs]=False
        self.state[:,qs]=(self.rand(len(qs))<self.p.prep_flip).astype(np.uint8)
    def read_ancilla(self,qs,data):
        qs=list(qs);self.counts["measure"]+=len(qs);self.wait(self.p.measure_s,data)
        self.leak_event(qs,-math.expm1(-self.p.idle_loss_rate*self.p.measure_s))
        bad=self.leak[:,qs]|self.bad_anc[:,qs]
        detected=self.leak[:,qs]&(self.rand(len(qs))<self.p.flag_detection)
        bit=(self.state[:,qs]&1).astype(bool)
        bit=np.where(bad,self.rand(len(qs))<.5,bit)
        bit^=self.rand(len(qs))<self.p.measure_flip
        self.anc_invalid+=detected.sum(axis=1)
        self.state[:,qs]=0;self.leak[:,qs]=False;self.bad_anc[:,qs]=False
        return bit,detected
    def repair(self,data):
        data=list(data);self.counts["flag"]+=len(data);self.wait(self.p.flag_s,data)
        leaks=self.leak[:,data]
        flag=(leaks&(self.rand(len(data))<self.p.flag_detection))|(~leaks&(self.rand(len(data))<self.p.false_flag))
        self.missed+=(leaks&~flag).sum(axis=1)
        self.wait(self.p.reset_s,data)
        # Successful replacement of true/false flagged site with I/2 (Pauli
        # channel). Failed physical replacement persists as leakage.
        repaired=flag&(self.rand(len(data))<self.p.replacement_success)
        self.uniform_pauli(data,repaired)
        current=self.leak[:,data]
        self.leak[:,data]=(current|flag)&~repaired
        self.replacements+=repaired.sum(axis=1)
        return flag
    def apply_mask(self,qs,x,z,allowed):
        delta=(BITS[x].astype(np.uint8)+2*BITS[z].astype(np.uint8))*allowed[:,None]
        self.state[:,qs]^=delta

def extract(batch):
    data=list(range(14));anc=[14,15];flag=batch.repair(data)
    sx=np.zeros((batch.runs,2),np.int64);sz=sx.copy();invalid=np.zeros_like(sx,dtype=bool)
    for j,qset in enumerate(CHECKS):
        # Z gauge check: ancilla |0>, data control -> ancilla target.
        batch.reset_ancilla(anc,data)
        for i in qset:
            batch.cx([i,7+i],anc,data)
        bit,det=batch.read_ancilla(anc,data)
        sx|=bit.astype(np.int64)<<j;invalid|=det
        # X gauge check: ancilla |+>, ancilla control -> data target.
        batch.reset_ancilla(anc,data);batch.single(anc,"H",data)
        for i in qset:
            batch.cx(anc,[i,7+i],data)
        batch.single(anc,"H",data)
        bit,det=batch.read_ancilla(anc,data)
        sz|=bit.astype(np.int64)<<j;invalid|=det
    for b in range(2):
        qs=list(range(7*b,7*b+7));er=encode_bits(flag[:,qs])
        too_many=WEIGHT[er]>2
        batch.aborted|=too_many
        allowed=~(invalid[:,b]|too_many)
        table=decoder_table()
        batch.apply_mask(qs,table[er,sx[:,b]],table[er,sz[:,b]],allowed)

def assessment(batch,encoded):
    n=14 if encoded else 2
    no_leak=~batch.leak[:,:n].any(axis=1);eligible=no_leak&~batch.aborted
    if encoded:
        logical=np.zeros((batch.runs,2),np.int64);zero_synd=np.ones(batch.runs,bool)
        raw_success=np.ones(batch.runs,bool)
        for b in range(2):
            state=batch.state[:,7*b:7*b+7]
            x=encode_bits(state&1);z=encode_bits(state>>1)
            zero_synd&=(SYND[x]==0)&(SYND[z]==0)
            raw_success&=(logical_state(x,z)==0)
            # Separate ideal-terminal-recovery diagnostic, not a physical
            # operation. Gives optimistic residual logical Pauli class.
            xr,zr=decode_css(x,z,0);logical[:,b]=logical_state(xr,zr)
        strict=eligible&zero_synd&raw_success
    else:
        logical=batch.state[:,:2].copy()
        strict=eligible&np.all(logical==0,axis=1)
    ok=eligible&np.all(logical==0,axis=1)
    success=float(ok.mean());ret=float(eligible.mean())
    # Logical identity is entanglement fidelity for Pauli mixture + failure.
    return {"joint_identity_success":success,"joint_failure":1-success,
      "strict_codespace_identity":float(strict.mean()),"retention":ret,
      "conditional_joint_identity":success/ret if ret else None,
      "unconditional_joint_Favg":(4*success+ret)/5,
      "block_A_failure":1-float((eligible&(logical[:,0]==0)).mean()),
      "block_B_failure":1-float((eligible&(logical[:,1]==0)).mean()),
      "ever_leaked_fraction":float(batch.ever_leak.mean()),"final_data_leak_fraction":float((~no_leak).mean()),
      "flag_abort_fraction":float(batch.aborted.mean()),"mean_replacements":float(batch.replacements.mean()),
      "mean_missed_leak_checks":float(batch.missed.mean()),"mean_spread_events":float(batch.spread.mean()),
      "mean_unavailable_ancilla_checks":float(batch.anc_invalid.mean()),
      "success_standard_error":math.sqrt(success*(1-success)/batch.runs)}

def logical_layer(batch,encoded):
    data=list(range(14 if encoded else 2));half=len(data)//2
    # Transversal H on both blocks, S^dagger physical on A = logical S
    # for this code, then logical CX A->B. S frame ideal, zero duration.
    batch.single(data,"H",data)
    batch.single(data[:half],"S",data)
    batch.cx(data[:half],data[half:],data)

def simulate(p=Noise(),runs=3000,rounds=3,seed=229,mode="encoded",matched_hold_s=None):
    for name,v,minimum in (("runs",runs,2),("rounds",rounds,1),("seed",seed,0)):
        if isinstance(v,bool) or not isinstance(v,int) or v<minimum:raise ValueError(name+" invalid")
    if mode not in ("encoded","uncoded_matched","uncoded_native"):raise ValueError("unknown mode")
    if matched_hold_s is not None:valid("matched hold",matched_hold_s)
    encoded=mode=="encoded";batch=Batch(runs,16 if encoded else 2,p,seed)
    rows=[];hold=syndrome_duration(p) if matched_hold_s is None else matched_hold_s
    for j in range(rounds):
        logical_layer(batch,encoded)
        if encoded:extract(batch)
        elif mode=="uncoded_matched":batch.wait(hold,[0,1])
        rows.append({"round":j+1,"elapsed_s":batch.elapsed,**assessment(batch,encoded)})
    return {"mode":mode,"runs":runs,"rounds":rounds,"seed":seed,"data_ions":14 if encoded else 2,
            "ancilla_ions":2 if encoded else 0,"gate_counts":batch.counts,
            "rows":rows,"final":rows[-1]}

def syndrome_duration(p):
    # parallel checks across blocks: six checks each, 4 CX per check;
    # three X checks each add two H; both blocks flag/repair in parallel.
    return p.flag_s+p.reset_s+6*(p.reset_s+p.measure_s+4*p.cx_s)+6*p.h_s

def write_csv(path,rows):
    with path.open("w",encoding="utf-8",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

def run(output_dir=Path("results/EXP-047"),runs=3000,rounds=3,seed=229):
    dest=Path(output_dir);dest.mkdir(parents=True,exist_ok=True)
    phys,anchor=physical_noise()
    low=Noise()
    improved=replace(phys,p1=phys.p1*.01,p2=phys.p2*.01,leak1=phys.leak1*.01,
        leak2_per_ion=phys.leak2_per_ion*.01,idle_loss_rate=phys.idle_loss_rate*.01,
        idle_dephase_rate=.001,common_z_rate=.001,prep_flip=.001,measure_flip=.001,
        flag_detection=.99,false_flag=.0001,replacement_success=.999,leak_spread=.1)
    cases={"ideal":ideal_noise(),"synthetic_low":low,
           "synthetic_low_no_leak_repair":replace(low,flag_detection=0,false_flag=0,replacement_success=0),
           "hypothetical_improved_control":improved,"th046_nominal_proxy":phys}
    results={};rows=[];comparison=[]
    for i,(name,p) in enumerate(cases.items()):
        detail={}
        for mode in ("encoded","uncoded_matched","uncoded_native"):
            r=simulate(p,runs,rounds,seed+i,mode)
            detail[mode]=r;rows.extend(dict(case=name,mode=mode,**row) for row in r["rows"])
        results[name]={"noise":asdict(p),"results":detail}
        a=detail["encoded"]["final"];b=detail["uncoded_matched"]["final"];c=detail["uncoded_native"]["final"]
        comparison.append({"case":name,"encoded_joint_failure":a["joint_failure"],"matched_uncoded_joint_failure":b["joint_failure"],
                "native_uncoded_joint_failure":c["joint_failure"],"encoded_retention":a["retention"],
                "encoded_strict_success":a["strict_codespace_identity"],"encoded_elapsed_s":a["elapsed_s"],
                "matched_elapsed_s":b["elapsed_s"],"encoded_better_point_estimate":a["joint_failure"]<b["joint_failure"]})
    sweep=[]
    for p in (0.,.0001,.001,.003,.01,.03,.05,.1,.15,.2,.3,.5):
        sweep.append({"physical_total_pauli_probability":p,"five_ideal_logical_error":exact_logical_error("five5",p),
          "steane_ideal_logical_error":exact_logical_error("steane7",p),
          "repetition3_pure_bit_or_phase_error":repetition_failure(3,p),
          "repetition5_pure_bit_or_phase_error":repetition_failure(5,p),
          "repetition7_pure_bit_or_phase_error":repetition_failure(7,p)})
    summary={"species":SPECIES,"encoding":ENCODING,"status":"Pauli/erasure circuit sensitivity, not fault-tolerance or threshold proof",
        "inherited_exp046_nominal":anchor,"code":"Steane [[7,1,3]], paired blocks","runs":runs,"rounds":rounds,"seed":seed,
        "cases":results,"comparison":comparison,"ideal_code_sweep":sweep}
    (dest/"logical_qec_summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False),encoding="utf-8")
    write_csv(dest/"cycle_metrics.csv",rows);write_csv(dest/"logical_physical_comparison.csv",comparison);write_csv(dest/"ideal_code_scaling.csv",sweep)
    print("EXP-047: 229Th3+ Steane logical H/S/CNOT, QEC cycles and persistent leakage")
    print("Unconditional joint identity failure after matched two-logical-qubit workloads:")
    for r in comparison:
        print(f"{r['case']:34s} encoded={r['encoded_joint_failure']:.6f} matched physical={r['matched_uncoded_joint_failure']:.6f} native physical={r['native_uncoded_joint_failure']:.6f} retention={r['encoded_retention']:.6f}")
    print(f"One extraction round: {syndrome_duration(phys):.6f} s; 14 data + 2 reusable ancillas.")
    print("Ideal-code sweeps and physical circuits are separate; no threshold or fault-tolerance established.")
    return summary

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir",type=Path,default=Path("results/EXP-047"))
    parser.add_argument("--runs",type=int,default=3000)
    parser.add_argument("--rounds",type=int,default=3)
    parser.add_argument("--seed",type=int,default=229)
    a=parser.parse_args();run(a.output_dir,a.runs,a.rounds,a.seed)
