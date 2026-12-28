"""EXP-031: exact stabilizer logical channels with flags and syndrome errors.

One idealized encode/syndrome/recovery/decode cycle. Erasure replacement,
flag detection and local error rates are sensitivity assumptions.
"""
from __future__ import annotations
import argparse
import csv
import itertools
import json
import math
from dataclasses import asdict,dataclass,replace
from functools import lru_cache
from pathlib import Path

import numpy as np

from .exp021_sidebands import integer
from .exp024_receiver import probability
from .exp025_teleportation import Memory,memory_factors,idle_channel,teleport_channel,choi,bell_weights,pauli_weights
from .exp030_purification import Purification,evaluate as purification_evaluate,initial_distribution,next_distribution,weights

PAULI_CHARS="IXZY"  # label i=x+2z; Y phase irrelevant


@dataclass(frozen=True)
class Code:
    name: str
    stabilizers: tuple[str,...]
    logical_x: str
    logical_z: str
    distance: int
    @property
    def n(self):return len(self.logical_x)


CODES={
    "uncoded":Code("uncoded",(),"X","Z",1),
    "bit3":Code("bit3",("ZZI","IZZ"),"XXX","ZII",1),
    "phase3":Code("phase3",("XXI","IXX"),"XII","ZZZ",1),
    "five":Code("five",("XZZXI","IXZZX","XIXZZ","ZXIXZ"),"XXXXX","ZZZZZ",3),
}


@dataclass(frozen=True)
class Noise:
    pauli: tuple[float,float,float,float]=(.97,.01,.01,.01)
    erasure_probability: float=.02
    flag_efficiency: float=.98
    false_flag_probability: float=.001
    syndrome_bit_error: float=.002
    syndrome_data_depolarization: float=.002
    logical_output_depolarization: float=.001
    def __post_init__(self):
        weights(self.pauli)
        for name in ("erasure_probability","flag_efficiency","false_flag_probability",
                     "syndrome_bit_error","syndrome_data_depolarization","logical_output_depolarization"):
            probability(name,getattr(self,name))


@dataclass(frozen=True)
class Experiment:
    code: str="five"
    noise: Noise=Noise()
    strategy: str="correct"
    flag_limit: int|None=None
    def __post_init__(self):
        if self.code not in CODES:raise ValueError("unknown code")
        if not isinstance(self.noise,Noise):raise ValueError("invalid noise")
        if self.strategy not in ("correct","detect"):raise ValueError("invalid strategy")
        if self.flag_limit is not None:
            integer("flag limit",self.flag_limit,0)
            if self.flag_limit>CODES[self.code].n:raise ValueError("flag limit exceeds code size")
    @property
    def max_flags(self):
        return CODES[self.code].distance-1 if self.flag_limit is None else self.flag_limit


def commutes(a,b):
    """Symplectic product of Pauli strings, ignoring global phase."""
    if len(a)!=len(b) or any(x not in PAULI_CHARS for x in a+b):raise ValueError("invalid Pauli strings")
    return sum(x!="I" and y!="I" and x!=y for x,y in zip(a,b))%2==0


def labels(code,error):
    """Return stabilizer syndrome and logical Pauli class relative to logical axes."""
    s=sum((not commutes(error,g))*(1<<i) for i,g in enumerate(code.stabilizers))
    l=int(not commutes(error,code.logical_z))+2*int(not commutes(error,code.logical_x))
    return s,l


@lru_cache(None)
def pauli_table(code_name):
    c=CODES[code_name]
    errors=np.array(list(itertools.product(range(4),repeat=c.n)),dtype=np.int8)
    s=[];l=[]
    for row in errors:
        a,b=labels(c,"".join(PAULI_CHARS[i] for i in row));s.append(a);l.append(b)
    return errors,np.array(s),np.array(l)


def physical_observation(noise,encoded=True):
    """Joint model of observed erasure flag and effective Pauli error.

    A lost qubit is represented by an assumed replacement with I/2
    (uniform Pauli channel). A falsely flagged surviving qubit is also
    discarded/replaced. Missed loss is unflagged uniform Pauli noise.
    """
    e=noise.erasure_probability;d=noise.flag_efficiency;f=noise.false_flag_probability
    flag=e*d+(1-e)*f
    unflag=(1-e)*(1-f)*weights(noise.pauli)+e*(1-d)*np.full(4,.25)
    # Subnormalized unflagged and flagged distributions; no division by
    # zero at deterministic flag probabilities.
    out=np.stack([unflag,np.full(4,flag/4)])
    if encoded:
        dep=noise.syndrome_data_depolarization
        out=(1-dep)*out+dep*out.sum(axis=1,keepdims=True)/4
    if abs(out.sum()-1)>1e-10:raise RuntimeError("physical model not normalized")
    return out


def syndrome_kernel(r,error):
    """P(observed | true) for independent syndrome bit misreadings."""
    probability("syndrome bit error",error)
    n=1<<r
    return np.array([[error**((i^j).bit_count())*(1-error)**(r-(i^j).bit_count())
                       for j in range(n)] for i in range(n)])


def mask_distribution(code_name,observed,mask):
    c=CODES[code_name];errors,synd,logical=pauli_table(code_name)
    bits=np.array([(mask>>i)&1 for i in range(c.n)])
    p=np.prod(observed[bits[None,:],errors],axis=1)
    return np.bincount(synd*4+logical,weights=p,minlength=4*(1<<len(c.stabilizers))).reshape(-1,4)


def decode_table(config=Experiment()):
    """Exact posterior over syndrome/logical class; correction has observed syndrome.

    The chosen logical class maximizes posterior marginal probability of
    logical identity after an ideal final decoding Clifford. A wrong
    syndrome can leave residual syndrome even when the decoded logical
    state is correct; those residuals are reported separately.
    """
    c=CODES[config.code];n=c.n;r=len(c.stabilizers)
    observed=physical_observation(config.noise,n>1)
    kernel=syndrome_kernel(r,config.noise.syndrome_bit_error)
    table={};mass=np.zeros((1<<r,4),float);abort=0.;flag_abort=0.;syndrome_abort=0.
    for mask in range(1<<n):
        prior=mask_distribution(config.code,observed,mask)
        if config.strategy=="detect" and mask or config.strategy=="correct" and mask.bit_count()>config.max_flags:
            abort+=prior.sum();flag_abort+=prior.sum();continue
        for obs in range(1<<r):
            joint=prior*kernel[:,obs,None]
            if config.strategy=="detect" and obs:
                abort+=joint.sum();syndrome_abort+=joint.sum();continue
            correction=int(np.argmax(joint.sum(axis=0))) if config.strategy=="correct" else 0
            table[(mask,obs)]=correction
            for s in range(1<<r):
                for l in range(4):
                    mass[s^obs,l^correction]+=joint[s,l]
    # A logical-output depolarizing channel models imperfect decoding/
    # recovery/encode overhead in an aggregate way; not syndrome change.
    dep=config.noise.logical_output_depolarization if n>1 else 0.
    mass=(1-dep)*mass+dep*mass.sum(axis=1,keepdims=True)/4
    if abs(mass.sum()+abort-1)>1e-9:raise RuntimeError("logical probability balance failed")
    return {"mass":mass,"abort":float(abort),"flag_abort":float(flag_abort),"syndrome_abort":float(syndrome_abort),
            "table":table,"physical":observed,"kernel":kernel}


def evaluate(config=Experiment()):
    result=decode_table(config);mass=result["mass"];c=CODES[config.code]
    accept=float(mass.sum());logical=mass.sum(axis=0);ident=float(logical[0])
    physical=physical_observation(config.noise,False)
    phys_bad=1-float(physical[:,0].sum())
    return {"code":config.code,"qubits":c.n,"distance":c.distance,"strategy":config.strategy,
            "observed_flag_limit":0 if config.strategy=="detect" else config.max_flags,
            "physical_pauli_error_given_no_actual_erasure":1-float(config.noise.pauli[0]),
            "physical_effective_pauli_error":phys_bad,"physical_erasure_probability":config.noise.erasure_probability,
            "observed_flag_probability":float(physical[1].sum()),"accepted_probability":accept,
            "postcommit_abort_probability":result["abort"],"flag_abort_probability":result["flag_abort"],
            "syndrome_abort_probability":result["syndrome_abort"],
            "logical_error_given_accept":1-ident/accept if accept>0 else None,
            "logical_entanglement_fidelity_given_accept":ident/accept if accept>0 else None,
            "logical_average_fidelity_given_accept":(1+2*ident/accept)/3 if accept>0 else None,
            "unconditional_logical_entanglement_fidelity":ident,
            "unconditional_logical_average_fidelity":(accept+2*ident)/3,
            "strict_success_probability":float(mass[0,0]),
            "residual_syndrome_probability_given_accept":float(mass[1:].sum()/accept) if accept>0 else None,
            "logical_weights_given_accept":(logical/accept).tolist() if accept>0 else None}


def sample(config=Experiment(),runs=20000,seed=3101):
    """Independent sampling of physical labels and noisy syndromes, same decoder table."""
    integer("runs",runs,1);integer("seed",seed,0)
    result=decode_table(config);c=CODES[config.code];rng=np.random.default_rng(seed)
    draws=rng.choice(8,size=(runs,c.n),p=result["physical"].ravel())
    masks=(draws//4)@(1<<np.arange(c.n))
    codes=(draws%4)@(4**np.arange(c.n-1,-1,-1))
    _,ss,ll=pauli_table(config.code)
    true=ss[codes];logical=ll[codes]
    mistakes=(rng.random((runs,len(c.stabilizers)))<config.noise.syndrome_bit_error)@(1<<np.arange(len(c.stabilizers)))
    obs=true^mistakes
    accepted=0;wrong=0;residual=0
    for i in range(runs):
        correction=result["table"].get((int(masks[i]),int(obs[i])))
        if correction is None:continue
        accepted+=1
        l=int(logical[i])^correction
        if c.n>1 and rng.random()<config.noise.logical_output_depolarization:l=int(rng.integers(4))
        wrong+=int(l!=0);residual+=int(obs[i]!=true[i])
    return {"runs":runs,"accepted_fraction":accepted/runs,"logical_error_given_accept":wrong/accepted if accepted else None,
            "residual_syndrome_given_accept":residual/accepted if accepted else None}


def inherited_physical(purification=Purification(),depth=0):
    """Pauli-twirled handoff channel after EXP-030 selected purification depth.

    Includes teleportation errors and commit memory, excludes previous
    resource aging already included in EXP-030. No use of conditional
    fidelity alone to infer a total error model.
    """
    integer("depth",depth,0)
    r=purification_evaluate(purification)
    if depth>=len(r["rows"]):raise ValueError("purification depth unavailable")
    row=r["rows"][depth];p=purification.bank.protocol
    w=pauli_weights(row["weights"],p.x_bit_error,p.z_bit_error,p.local_depolarizing_probability)
    b,c=memory_factors(p.data_memory,p.commit_s)
    w=bell_weights(choi(lambda x:teleport_channel(idle_channel(x,b,c),w)))
    # Finite-bank probability distribution at this depth, not conditional
    # register fidelity. Code length must be reserved prior to commit.
    d=initial_distribution(purification.raw_attempts,r["raw"]["usable_probability"],purification.bank.capacity)
    for level in r["rows"][1:depth+1]:d=next_distribution(d,level["acceptance"])
    return {"pauli":tuple(float(x) for x in w),"erasure_probability":p.postcommit_erasure,
            "distribution":d,"bell_fidelity":row["bell_fidelity"],"depth":depth,
            "expected_raw_pairs_per_output":row["expected_raw_pairs_per_output"]}


def integrated(config=Experiment(),purification=Purification(),depth=0,physical=None):
    x=inherited_physical(purification,depth) if physical is None else physical
    n=CODES[config.code].n
    r=evaluate(replace(config,noise=replace(config.noise,pauli=x["pauli"],erasure_probability=x["erasure_probability"])))
    ready=float(x["distribution"][n:].sum())
    return {**r,"purification_depth":x["depth"],"bell_fidelity":x["bell_fidelity"],
            "expected_raw_pairs_per_output":x["expected_raw_pairs_per_output"],
            "precommit_ready_probability":ready,"precommit_timeout_probability":1-ready,
            "destination_accepted_probability":ready*r["accepted_probability"],
            "overall_postcommit_abort_probability":ready*r["postcommit_abort_probability"],
            "overall_logical_entanglement_fidelity":ready*r["unconditional_logical_entanglement_fidelity"],
            "overall_logical_average_fidelity":ready*r["unconditional_logical_average_fidelity"]}


def write_csv(path,rows):
    with path.open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)


def run(output_dir=Path("results/EXP-031"),runs=20000,seed=3101):
    integer("runs",runs,1);integer("seed",seed,0)
    dest=Path(output_dir);dest.mkdir(parents=True,exist_ok=True)
    base=Noise()
    ideal=Noise((.97,.01,.01,.01),0,1,0,0,0,0)
    scenarios={"nominal":base,"ideal_syndrome":replace(base,syndrome_bit_error=0,syndrome_data_depolarization=0,logical_output_depolarization=0),
               "pure_bit":replace(ideal,pauli=(.97,.03,0,0)),
               "pure_phase":replace(ideal,pauli=(.97,0,.03,0)),
               "depolarizing":ideal,"perfect_erasure_flags":replace(base,flag_efficiency=1,false_flag_probability=0),
               "missed_flags":replace(base,flag_efficiency=.5),"false_flags":replace(base,false_flag_probability=.05),
               "high_erasure":replace(base,erasure_probability=.15),"high_syndrome_error":replace(base,syndrome_bit_error=.05),
               "local_overhead":replace(base,syndrome_data_depolarization=.02,logical_output_depolarization=.01)}
    summary={"status":"theoretical one-cycle stabilizer logical channel, not a fault-tolerant QCCD circuit",
             "cases":{},"physical_error_sweep":[],"erasure_sweep":[],"purification_handoff":[]}
    rows=[]
    print("EXP-031: Leakage-aware encoded handoff and logical error detection")
    for label,noise in scenarios.items():
        for code in CODES:
            for strategy in ("correct","detect"):
                cfg=Experiment(code,noise,strategy)
                r=evaluate(cfg)
                name=label+"_"+code+"_"+strategy
                summary["cases"][name]={"config":asdict(cfg),**r}
                rows.append({"case":label,**r})
                if label=="nominal" and strategy=="correct":
                    print(f"{code:8s} P_accept={r['accepted_probability']:.6f} logical_error={r['logical_error_given_accept']:.6f} unconditional_Favg={r['unconditional_logical_average_fidelity']:.6f}")
    for p in (0.,.001,.005,.01,.02,.03,.05,.1,.15):
        for code in CODES:
            n=replace(ideal,pauli=(1-p,p/3,p/3,p/3))
            r=evaluate(Experiment(code,n))
            summary["physical_error_sweep"].append({"physical_error":p,**r})
    for e in (0.,.01,.02,.05,.1,.2,.4):
        for code in ("uncoded","five"):
            for d in (1.,.8,.5):
                n=replace(ideal,pauli=(1.,0,0,0),erasure_probability=e,flag_efficiency=d)
                summary["erasure_sweep"].append({"erasure":e,"flag_efficiency":d,**evaluate(Experiment(code,n))})
    p=Purification()
    for depth in range(5):
        x=inherited_physical(p,depth)
        for code in CODES:
            summary["purification_handoff"].append(integrated(Experiment(code,base),p,depth,x))
    summary["monte_carlo"]={c:sample(Experiment(c,base),runs,seed) for c in CODES}
    write_csv(dest/"logical_cases.csv",rows)
    write_csv(dest/"physical_error_sweep.csv",summary["physical_error_sweep"])
    write_csv(dest/"erasure_sweep.csv",summary["erasure_sweep"])
    write_csv(dest/"purified_encoded_handoff.csv",summary["purification_handoff"])
    (dest/"encoded_summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False),encoding="utf-8")
    print("Saved results in",dest)
    print("WARNING: assumed leakage replacement and flag instrument, ideal stabilizer extraction with modeled errors; not physical QEC demonstration.")
    return summary


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir",type=Path,default=Path("results/EXP-031"))
    parser.add_argument("--runs",type=int,default=20000)
    parser.add_argument("--seed",type=int,default=3101)
    a=parser.parse_args();run(a.output_dir,a.runs,a.seed)
