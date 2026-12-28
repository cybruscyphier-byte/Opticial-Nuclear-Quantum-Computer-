"""EXP-035: repeated circuit-derived syndrome/flag decoding for 229Th3+.
Exact Bayesian filtering on the five-qubit stabilizer error classes;
Monte Carlo records conditional on assumed state-independent survival.
"""
from __future__ import annotations
import argparse
import csv
import json
import math
from dataclasses import asdict,dataclass,replace
from functools import lru_cache
from pathlib import Path
import numpy as np

from .exp021_sidebands import integer
from .exp032_temporal_qec import SPECIES,ENCODING
from .exp034_flag_ancilla import (
    FlagCircuit,NS,MS_TIME_S,NUCLEAR_T1_S,ELECTRONIC_7S_LIFETIME_S,
    PI_PULSE_DURATION_S,exact_distribution,exposure,
)

D=4*NS
STATES=np.arange(D)
XOR=STATES[:,None]^STATES[None,:]
DECODERS=("full_history","syndrome_history","latest_record")


@dataclass(frozen=True)
class Experiment:
    circuit: FlagCircuit=FlagCircuit()
    rounds: int=5
    def __post_init__(self):
        if not isinstance(self.circuit,FlagCircuit):
            raise ValueError("circuit must be FlagCircuit")
        integer("rounds",self.rounds,1)


def validate_kernel(joint):
    k=np.asarray(joint,float)
    if k.shape!=(NS,4,NS,NS) or not np.all(np.isfinite(k)) or np.any(k<0):
        raise ValueError("invalid circuit joint kernel")
    if not np.isclose(k.sum(),1,atol=1e-10,rtol=0):
        raise ValueError("joint kernel must be normalized")
    return k


def transition_matrices(joint):
    """M[reported syndrome,flag,previous error,next error].

    With previous class x=(s,l), fresh fault class d, and circuit
    record (o,f) on clean input, output class is x XOR d and
    actual recorded syndrome is o XOR s. Prior data errors never
    change the flag bit in this ideal Clifford circuit.
    """
    k=validate_kernel(joint).reshape(D,NS,NS)
    # For each observed record, use impulse distribution indexed
    # by previous XOR next and report XOR previous syndrome.
    out=np.empty((NS,NS,D,D))
    for observed in range(NS):
        o=observed^(STATES//4)
        for f in range(NS):
            out[observed,f]=k[XOR,o[:,None],f]
    return out


def initial_prior():
    p=np.zeros(D);p[0]=1
    return p


def normalize(p):
    a=np.asarray(p,float)
    total=a.sum(axis=-1,keepdims=True)
    if np.any(total<=0) or not np.all(np.isfinite(total)):
        raise ValueError("impossible observation")
    return a/total


def update(prior,transition):
    return normalize(np.asarray(prior)@transition)


def predict_prior(prior,marginal):
    return normalize(np.asarray(prior)@marginal)


def decode(posterior):
    """Joint MAP recovery maximizing strict syndrome+logical success."""
    return np.asarray(posterior).argmax(axis=-1)


def filter_record(joint,records,decoder="full_history"):
    """Exact normalized posterior for a particular actual record history.

    syndrome_history marginalizes every flag. latest_record discards
    previous measured bits but propagates the unconditional hidden
    distribution through the preceding rounds.
    """
    if decoder not in DECODERS:raise ValueError("unknown decoder")
    matrices=transition_matrices(joint)
    no_flag=matrices.sum(axis=1)
    marginal=no_flag.sum(axis=0)
    post=prior=initial_prior()
    for obs,flag in records:
        integer("syndrome",obs,0);integer("flag",flag,0)
        if obs>=NS or flag>=NS:raise ValueError("record exceeds bit width")
        if decoder=="full_history":post=update(post,matrices[obs,flag])
        elif decoder=="syndrome_history":post=update(post,no_flag[obs])
        else:post=update(prior,matrices[obs,flag])
        prior=predict_prior(prior,marginal)
    return post


def advance_records(posterior,matrix,obs,flags=None):
    """Batch conditional updates grouped by observed record."""
    out=np.empty_like(posterior)
    index=obs if flags is None else obs*NS+flags
    for label in np.unique(index):
        pos=np.flatnonzero(index==label)
        m=matrix[label] if flags is None else matrix[label//NS,label%NS]
        out[pos]=update(posterior[pos],m)
    return out


def simulate(config=Experiment(),runs=8000,seed=3501,joint=None):
    """Same sampled physical records for all three decoders.

    No intermediate physical Pauli correction or ideal syndrome reset.
    Each round resets the ancillas as in EXP-034, keeps the data error
    frame, and uses the complete correlated circuit kernel. Electronic
    loss is an independent whole-block abort; its exact probability is
    accounted for separately instead of throwing away rare surviving
    samples. All conditional metrics are on the hypothetical no-loss
    Pauli branch. A final ideal decoding/recovery is a diagnostic.
    """
    integer("runs",runs,1);integer("seed",seed,0)
    k=validate_kernel(exact_distribution(config.circuit) if joint is None else joint)
    m=transition_matrices(k)
    no_flag=m.sum(axis=1);marginal=no_flag.sum(axis=0)
    if not np.allclose(marginal.sum(axis=1),1,rtol=0,atol=1e-10):
        raise RuntimeError("transition kernel not stochastic")
    rng=np.random.default_rng(seed)
    p=np.broadcast_to(initial_prior(),(runs,D)).copy()
    h=p.copy();prior=initial_prior()
    hidden=np.zeros(runs,dtype=np.int64)
    e=exposure(config.circuit);s=e["assumed_survival_probability"]
    rows=[];ever_flag=np.zeros(runs,dtype=bool)
    flat=k.ravel()/k.sum()
    for turn in range(1,config.rounds+1):
        draw=rng.choice(len(flat),size=runs,p=flat)
        d=draw//(NS*NS);f=draw%NS
        o=(draw//NS%NS)^(hidden//4)
        hidden^=d
        ever_flag|=f!=0
        p=advance_records(p,m,o,f)
        h=advance_records(h,no_flag,o)
        snap=advance_records(np.broadcast_to(prior,(runs,D)),m,o,f)
        prior=predict_prior(prior,marginal)
        survive=s**turn
        result={};success={}
        for name,posterior in zip(DECODERS,(p,h,snap)):
            frame=decode(posterior)
            res=hidden^frame
            good=res==0;identity=res%4==0
            strict=float(good.mean())
            logical_error=float(1-identity.mean())
            avg=float((1+2*identity.mean())/3)
            result[name]={"strict_success_given_survival":strict,
                          "strict_success_mc_se":math.sqrt(strict*(1-strict)/runs),
                          "posterior_expected_strict_success":float(posterior.max(axis=1).mean()),
                          "logical_error_given_survival":logical_error,
                          "residual_syndrome_given_survival":float(np.mean(res//4!=0)),
                          "average_fidelity_given_survival":avg,
                          "unconditional_strict_success":survive*strict,
                          "unconditional_average_fidelity":survive*avg}
            success[name]=good.astype(float)
        paired={}
        for name in DECODERS[1:]:
            d=success["full_history"]-success[name]
            paired[name]={"strict_success_improvement":float(d.mean()),
                          "paired_mc_se":float(d.std(ddof=1)/math.sqrt(runs)) if runs>1 else None}
        rows.append({"round":turn,"elapsed_s":turn*e["elapsed_s"],
                     "cumulative_two_ion_gates":turn*e["two_ion_gates"],
                     "survival_probability":survive,"abort_probability":1-survive,
                     "ever_flag_probability_given_survival":float(ever_flag.mean()),
                     "decoders":result,"paired_comparison":paired})
    return {"config":asdict(config),"runs":runs,"seed":seed,
            "round_exposure":e,"rows":rows}


def exact_one_round(joint):
    """Independent analytic MAP benchmark for the two available records."""
    k=validate_kernel(joint).reshape(D,NS,NS)
    return {"full_history":float(k.max(axis=0).sum()),
            "syndrome_history":float(k.sum(axis=2).max(axis=0).sum()),
            "latest_record":float(k.max(axis=0).sum())}


def run(output_dir=Path("results/EXP-035"),runs=8000,seed=3501):
    dest=Path(output_dir);dest.mkdir(parents=True,exist_ok=True)
    base=FlagCircuit()
    configs={
        "bare":replace(base,flagged=False),
        "interior_flag":base,
        "outer_flag":replace(base,placement="outer"),
        "flag_ideal_storage":replace(base,layout="ideal_storage"),
        "flag_all_control":replace(base,layout="all_control"),
        "fast_flag":replace(base,ms_s=base.ms_s/4,local_overhead_s=base.local_overhead_s/4),
        "fast_bare":replace(base,flagged=False,ms_s=base.ms_s/4,local_overhead_s=base.local_overhead_s/4),
        "low_gate_error":replace(base,p_two=.001),
        "noisy_flag_readout":replace(base,flag_readout_error=.1),
        "low_dephasing":replace(base,pure_dephasing_s_inv=.01),
    }
    summary={"species":SPECIES,"encoding":ENCODING,"nuclear_T1_s":NUCLEAR_T1_S,
             "EB_pi_benchmark_s":PI_PULSE_DURATION_S,"MS_model_time_s":MS_TIME_S,
             "control_lifetime_s":ELECTRONIC_7S_LIFETIME_S,
             "status":"circuit-derived correlated Pauli records, independent rounds, ideal final recovery and assumed electronic-loss abort; no measured fault tolerance",
             "cases":{}}
    flat=[]
    print("EXP-035: 229Th3+ circuit-level temporal syndrome and flag decoding")
    print(f"MS timing anchor {1000*MS_TIME_S:.3f} ms; 7S lifetime {ELECTRONIC_7S_LIFETIME_S:.3f} s")
    for name,cfg in configs.items():
        joint=exact_distribution(cfg)
        result=simulate(Experiment(cfg),runs,seed,joint)
        result["exact_one_round"]=exact_one_round(joint)
        summary["cases"][name]=result
        last=result["rows"][-1]
        full=last["decoders"]["full_history"];snap=last["decoders"]["latest_record"]
        print(f"{name:22s} t={last['elapsed_s']:.4f}s survive={last['survival_probability']:.6g} strict(history/latest)={full['strict_success_given_survival']:.6f}/{snap['strict_success_given_survival']:.6f} overall_Favg={full['unconditional_average_fidelity']:.6g}")
        for row in result["rows"]:
            common={k:v for k,v in row.items() if k not in ("decoders","paired_comparison")}
            for decoder,metrics in row["decoders"].items():
                flat.append({"case":name,"decoder":decoder,**common,**metrics})
    with (dest/"temporal_circuit_comparison.csv").open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=list(flat[0]));w.writeheader();w.writerows(flat)
    (dest/"circuit_temporal_summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False),encoding="utf-8")
    print("Saved",dest)
    return summary


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir",type=Path,default=Path("results/EXP-035"))
    parser.add_argument("--runs",type=int,default=8000)
    parser.add_argument("--seed",type=int,default=3501)
    args=parser.parse_args();run(args.output_dir,args.runs,args.seed)
