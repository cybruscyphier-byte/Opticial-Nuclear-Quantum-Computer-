"""EXP-016: 229Th3+ initialization and photon-count readout sensitivity.

Phenomenological reset and fluorescence assignment, not a demonstrated
nuclear-to-electronic mapping or experimental detector calibration.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
from dataclasses import asdict, dataclass, replace
from pathlib import Path

import numpy as np
from scipy.stats import poisson

from .exp014_branching import G,E,M,LOSS,N,Parameters,ket,projector,vec,unvec
from .exp015_laser_noise import Noise, ensemble


def nonnegative(name, x):
    if not math.isfinite(x) or x < 0:
        raise ValueError(f"{name} must be finite and nonnegative.")


def probability(name, x):
    if not math.isfinite(x) or not 0<=x<=1:
        raise ValueError(f"{name} must be a probability.")


@dataclass(frozen=True)
class Reset:
    """Effective reset to a mixture; rate is not an optical pumping rate."""
    rate_s: float = 1000.
    duration_s: float = .005
    residual_isomer: float = .002
    residual_outside: float = .003

    def __post_init__(self):
        nonnegative("reset rate",self.rate_s)
        nonnegative("reset duration",self.duration_s)
        probability("residual isomer",self.residual_isomer)
        probability("residual outside",self.residual_outside)
        if self.residual_isomer+self.residual_outside>1:
            raise ValueError("Reset residual fractions must sum to <=1.")


@dataclass(frozen=True)
class Readout:
    """Hypothetical detected-count rates (not emitted-photon rates)."""
    duration_s: float = .002
    bright_rate_s: float = 10000.
    dark_rate_s: float = 100.
    intermediate_rate_s: float = 1000.
    outside_rate_s: float = 100.
    map_g_to_dark: float = .005
    map_m_to_bright: float = .005

    def __post_init__(self):
        for key,val in asdict(self).items():
            if key.startswith("map_"):
                probability(key,val)
                if val>.5:
                    raise ValueError("Mapping error must be <=0.5 for this label convention.")
            else:
                nonnegative(key,val)
        if self.bright_rate_s<=self.dark_rate_s:
            raise ValueError("Bright rate must exceed dark rate.")


def validate_density(rho):
    rho=np.asarray(rho,complex)
    if rho.shape!=(N,N) or not np.all(np.isfinite(rho)):
        raise ValueError("Expected finite four-state density matrix.")
    if not np.allclose(rho,rho.conj().T,rtol=0,atol=1e-7):
        raise ValueError("Density matrix must be Hermitian.")
    if abs(np.trace(rho)-1)>1e-7 or np.min(np.linalg.eigvalsh(rho)) < -1e-7:
        raise ValueError("Density matrix must be trace-one and positive.")
    return rho


def reset_target(p=Reset()):
    """Target mixture: g, e, m, outside in EXP-014 order."""
    return np.diag([1-p.residual_isomer-p.residual_outside,0.,
                    p.residual_isomer,p.residual_outside]).astype(complex)


def reset_channel(p=Reset()):
    """CPTP partial reset, with the outside reservoir kept absorbing.

    At reset event, population in g,e,m is replaced by rho_target;
    outside population stays outside. This assumes an effective reset of
    the unknown nuclear state, not demonstrated microscopic optical pumping.
    """
    s=math.exp(-p.rate_s*p.duration_s)
    outside=projector(ket(LOSS))
    active=np.eye(N)-outside
    event=(np.outer(vec(reset_target(p)),vec(active.T))+
           np.outer(vec(outside),vec(outside.T)))
    return s*np.eye(N*N)+(1-s)*event


def initialize(p=Reset(),rho=None):
    """Worst logical initial state m by default; no readout postselection."""
    if rho is None: rho=projector(ket(M))
    return unvec(reset_channel(p)@vec(validate_density(rho)))


def means(p=Readout()):
    return np.array([p.bright_rate_s,p.intermediate_rate_s,
                     p.dark_rate_s,p.outside_rate_s])*p.duration_s


def optimal_threshold(p=Readout()):
    """Equal-prior bright/dark Poisson threshold, n>=k means bright.

    With symmetric decision costs and mapping errors <=0.5, maximizing
    balanced assignment success gives the same threshold. At zero duration
    no counts distinguish the states; k=1 is a valid tie convention.
    """
    bright,_,dark,_=means(p)
    if bright==0 or dark==0: return 1
    return max(1,math.ceil((bright-dark)/math.log(bright/dark)))


def _int(name,x):
    if isinstance(x,bool) or not isinstance(x,(int,np.integer)) or x<0:
        raise ValueError(f"{name} must be a nonnegative integer.")
    return int(x)


def count_assignment(mu,dark_max,bright_min):
    """Outcomes [bright=0, dark=1, reject] with optional ambiguous interval."""
    nonnegative("mean counts",mu)
    dark_max=_int("dark_max",dark_max)
    bright_min=_int("bright_min",bright_min)
    if bright_min<=dark_max:
        raise ValueError("Bright minimum must exceed dark maximum.")
    bright=float(poisson.sf(bright_min-1,mu))
    dark=float(poisson.cdf(dark_max,mu))
    # Difference of CDFs / SFs, choose numerically stable side.
    if bright_min==dark_max+1:
        reject=0.
    elif dark>.5:
        reject=float(poisson.sf(dark_max,mu)-poisson.sf(bright_min-1,mu))
    else:
        reject=float(poisson.cdf(bright_min-1,mu)-poisson.cdf(dark_max,mu))
    return np.array([bright,dark,reject])


def assignment_matrix(p=Readout(),threshold=None,reject_gap=0):
    """Rows true states g,e,m,L; columns reported 0,1,reject.

    Model: imperfect state-dependent mapping flips g/m fluorescence class.
    Leakage is not automatically detected; its count distributions are
    separate assumptions. Reject means ambiguous count only, not heralded
    physical erasure. This is a diagonal POVM, with no state update model.
    """
    k=optimal_threshold(p) if threshold is None else _int("threshold",threshold)
    gap=_int("reject_gap",reject_gap)
    if k<1: raise ValueError("threshold must be >=1.")
    raw=np.stack([count_assignment(mu,k-1,k+gap) for mu in means(p)])
    result=raw.copy()
    result[G]=(1-p.map_g_to_dark)*raw[G]+p.map_g_to_dark*raw[M]
    result[M]=(1-p.map_m_to_bright)*raw[M]+p.map_m_to_bright*raw[G]
    return result


def readout_probabilities(rho,p=Readout(),threshold=None,reject_gap=0):
    return np.diag(validate_density(rho)).real@assignment_matrix(p,threshold,reject_gap)


def detector_metrics(p=Readout(),threshold=None,reject_gap=0):
    a=assignment_matrix(p,threshold,reject_gap)
    correct=float((a[G,0]+a[M,1])/2)
    wrong=float((a[G,1]+a[M,0])/2)
    reject=float((a[G,2]+a[M,2])/2)
    return {"balanced_correct_unconditional":correct,"balanced_wrong":wrong,
            "balanced_reject":reject,
            "balanced_correct_given_accepted":correct/(correct+wrong) if correct+wrong>0 else None,
            "intermediate_false_accept":float(a[E,0]+a[E,1]),
            "outside_false_accept":float(a[LOSS,0]+a[LOSS,1]),
            "threshold":optimal_threshold(p) if threshold is None else int(threshold),
            "reject_gap":int(reject_gap),"assignment_matrix":a.tolist()}


def experiment(reset=Reset(),readout=Readout(),gate=None,threshold=None,reject_gap=0):
    """Prepare 0 by reset, prepare 1 with reset + EXP-015 noisy X, then read.

    End-to-end labels are compared to the intended preparation, not
    secretly corrected using the true state. Correct reports due to
    leakage misclassification are separately exposed.
    """
    if gate is None:
        gate=ensemble(samples=2)["channel"]
    gate=np.asarray(gate,complex)
    if gate.shape!=(N*N,N*N) or not np.all(np.isfinite(gate)):
        raise ValueError("Gate channel must be a finite 16x16 matrix.")
    rho0=initialize(reset)
    rho1=validate_density(unvec(gate@vec(rho0)))
    a=assignment_matrix(readout,threshold,reject_gap)
    entries={}
    for label,rho,target in [(0,rho0,G),(1,rho1,M)]:
        pop=np.diag(rho).real
        reports=pop@a
        # Joint probability: true target state AND reported target.
        true_correct=float(pop[target]*a[target,label])
        false_leaked=float(pop[E]*a[E,label]+pop[LOSS]*a[LOSS,label])
        entries[str(label)]={
            "preparation_fidelity":float(pop[target]),
            "logical_survival":float(pop[G]+pop[M]),
            "reported_correct":float(reports[label]),
            "reported_wrong":float(reports[1-label]),
            "reported_reject":float(reports[2]),
            "true_and_reported_correct":true_correct,
            "leakage_mislabeled_as_correct":false_leaked,
            "populations":pop.tolist(),"reports":reports.tolist(),
        }
    return {"states":entries,
            "balanced_reported_correct":(entries["0"]["reported_correct"]+entries["1"]["reported_correct"])/2,
            "balanced_true_and_reported_correct":(entries["0"]["true_and_reported_correct"]+entries["1"]["true_and_reported_correct"])/2,
            "detector":detector_metrics(readout,threshold,reject_gap)}


def run(output_dir=Path("results/EXP-016")):
    dest=Path(output_dir); dest.mkdir(parents=True,exist_ok=True)
    r=Reset(); d=Readout()
    base=ensemble(samples=2)["channel"]
    noisy=ensemble(noise=Noise(intensity_cv_269=.05,intensity_cv_330=.05,
                   phase_rms_269_rad=.1,phase_rms_330_rad=.1,
                   two_photon_detuning_rms_hz=10),samples=256,seed=229)["channel"]
    cases={
        "baseline":(r,d,base,0),
        "reset_1ms":(replace(r,duration_s=.001),d,base,0),
        "reset_10ms":(replace(r,duration_s=.010),d,base,0),
        "readout_0p5ms":(r,replace(d,duration_s=.0005),base,0),
        "readout_5ms":(r,replace(d,duration_s=.005),base,0),
        "mapping_error_2pct":(r,replace(d,map_g_to_dark=.02,map_m_to_bright=.02),base,0),
        "reject_ambiguous":(r,d,base,3),
        "combined_gate_noise":(r,d,noisy,0),
    }
    report={"status":"hypothetical reset and detection model, not device measurements",
            "scenarios":{}}
    print("EXP-016: Nuclear-qubit initialization, preparation and readout")
    print("Assumed logical reset + state-dependent electronic fluorescence mapping.")
    print("Scenario                 Prep |0>    Prep |1>   Readout only   End-to-end    True & reported")
    for name,(rp,dp,gate,gap) in cases.items():
        m=experiment(rp,dp,gate,reject_gap=gap)
        report["scenarios"][name]={"reset":asdict(rp),"readout":asdict(dp),**m}
        print(f"{name:24s} {m['states']['0']['preparation_fidelity']:10.6f} "
              f"{m['states']['1']['preparation_fidelity']:10.6f} "
              f"{m['detector']['balanced_correct_unconditional']:14.6f} "
              f"{m['balanced_reported_correct']:12.6f} {m['balanced_true_and_reported_correct']:18.6f}")
    b=report["scenarios"]["baseline"]
    print("Baseline count threshold:",b["detector"]["threshold"])
    print("Baseline assignment matrix (rows g,e,m,loss; columns 0,1,reject):")
    print(np.array(b["detector"]["assignment_matrix"]))
    for label,s in b["states"].items():
        print(f"Target |{label}>: correct report={s['reported_correct']:.6f}; "
              f"leakage mislabeled correct={s['leakage_mislabeled_as_correct']:.6f}")
    (dest/"spam_summary.json").write_text(json.dumps(report,indent=2,allow_nan=False),encoding="utf-8")
    with (dest/"spam_sweep.csv").open("w",newline="",encoding="utf-8") as f:
        w=csv.writer(f)
        w.writerow(["scenario","prep_0","prep_1","readout_correct","reported_correct",
                    "true_and_reported_correct","readout_reject","outside_false_accept"])
        for name,m in report["scenarios"].items():
            w.writerow([name,m["states"]["0"]["preparation_fidelity"],m["states"]["1"]["preparation_fidelity"],
                        m["detector"]["balanced_correct_unconditional"],m["balanced_reported_correct"],
                        m["balanced_true_and_reported_correct"],m["detector"]["balanced_reject"],
                        m["detector"]["outside_false_accept"]])
    print("Saved",dest/"spam_summary.json")
    print("Saved",dest/"spam_sweep.csv")
    print("WARNING: all SPAM parameters assumed; physical reset and mapping not demonstrated.")
    return report


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir",type=Path,default=Path("results/EXP-016"))
    run(parser.parse_args().output_dir)
