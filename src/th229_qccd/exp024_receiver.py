"""EXP-024: single-excitation cascaded photon-to-nuclear-qubit transfer.

Hypothetical dual-rail interfaces building on EXP-023. No physical
thorium-specific receiver, herald, or state-preserving retry is established.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
from dataclasses import asdict, dataclass, replace
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from .exp021_sidebands import nonnegative, positive, integer
from .exp023_photonic import (
    Branch, S, E, C, amplitude_generator, branch_integrals,
    channel_metrics, reference_state,
)


def finite(name, x):
    if not math.isfinite(x):
        raise ValueError(f"{name} must be finite")


def probability(name, x):
    if not 0 <= x <= 1:
        raise ValueError(f"{name} must be in [0,1]")


@dataclass(frozen=True)
class Link:
    source: Branch = Branch()
    receiver: Branch = Branch()
    emission_s: float = .04
    capture_s: float = .04
    start_offset_s: float = 0.
    flight_s: float = 0.
    transmission: float = 1.
    phase_rad: float = 0.

    def __post_init__(self):
        if not isinstance(self.source, Branch) or not isinstance(self.receiver, Branch):
            raise ValueError("source and receiver must be Branch instances")
        positive("emission_s", self.emission_s)
        positive("capture_s", self.capture_s)
        nonnegative("flight_s", self.flight_s)
        finite("start_offset_s", self.start_offset_s)
        finite("phase_rad", self.phase_rad)
        probability("transmission", self.transmission)


@dataclass(frozen=True)
class Transfer:
    rail0: Link = Link()
    rail1: Link = Link()
    residual_ion_overlap: float = 1.
    phase_correction_rad: float = 0.

    def __post_init__(self):
        if not isinstance(self.rail0, Link) or not isinstance(self.rail1, Link):
            raise ValueError("rails must be Link instances")
        probability("residual_ion_overlap", self.residual_ion_overlap)
        finite("phase_correction_rad", self.phase_correction_rad)


def overlap_window(link):
    """Time measured relative to first photon arrival; synchronized flight cancels."""
    start = max(0., link.start_offset_s)
    stop = min(link.emission_s, link.start_offset_s + link.capture_s)
    return start, max(start, stop)


def cascaded_generator(link):
    """One-way Markov connection: source C drives receiver C; no reverse drive.

    In receiver's rotating frame the source has a relative carrier offset.
    The two collection factors and transmission are power efficiencies.
    The minus sign follows the chosen input-output convention.
    """
    s, r = link.source, link.receiver
    m = np.zeros((6, 6), complex)
    m[:3, :3] = amplitude_generator(s) - 2j*np.pi*(s.output_offset_hz-r.output_offset_hz)*np.eye(3)
    m[3:, 3:] = amplitude_generator(r)
    m[3+C, C] = -np.sqrt(s.kappa_external_s*r.kappa_external_s*
                         s.collection_efficiency*r.collection_efficiency*
                         link.transmission)*np.exp(1j*link.phase_rad)
    return m


def capture_amplitudes(link=Link()):
    """Exact segment propagator, truncates the optical input to the emission window.

    Returns receiver [S,E,C] amplitudes at the end of its capture window.
    Only stored S counts as successful nuclear mapping. No post-capture decay.
    """
    m = cascaded_generator(link)
    start, stop = overlap_window(link)
    if stop <= start:
        return np.zeros(3, complex)
    initial = np.zeros(6, complex)
    initial[:3] = expm(m[:3, :3]*start)[:, S]
    result = (expm(m*(stop-start)) @ initial)[3:]
    tail = max(0., link.start_offset_s + link.capture_s - stop)
    return expm(m[3:, 3:]*tail) @ result


def emitted_probability(branch, duration):
    return branch_integrals(branch, duration, 2)[-1]["collected_photon"]


def optimal_capture_probability(receiver, duration):
    """Cauchy-Schwarz maximum for one normalized, optimally shaped incident photon.

    The kernel K(t)=-sqrt(k_ext*mode coupling)*[exp(M_r*(T-t))]_{S,C}.
    Its norm is the emission probability of the transposed generator M_r.T.
    For this Hermitian chain M_r.T corresponds to reversing drive phase.
    An optimal incoming photon is K*(t)/||K|| (up to global phase).
    This is NOT a source pulse synthesis or physical quantum memory protocol.
    """
    return emitted_probability(replace(receiver, drive_phase_rad=-receiver.drive_phase_rad), duration)


def branch_result(link=Link()):
    a = capture_amplitudes(link)
    pe = emitted_probability(link.source, link.emission_s)
    incident = pe*link.transmission
    pc = optimal_capture_probability(link.receiver, link.capture_s)
    bound = incident*pc
    p = float(abs(a[S])**2)
    if not -1e-8 <= p <= bound+1e-7 or bound > 1+1e-7:
        raise RuntimeError("capture exceeds physical mode bound")
    end = link.start_offset_s+link.capture_s
    return {
        "amplitude": complex(a[S]),
        "emitted_probability": pe,
        "incident_probability": incident,
        "optimal_single_photon_capture": pc,
        "matched_shape_upper_bound": bound,
        "actual_capture_probability": p,
        "capture_given_incident": p/incident if incident>1e-14 else None,
        "temporal_mode_match": p/bound if bound>1e-14 else None,
        "receiver_auxiliary_population": float(abs(a[E])**2),
        "receiver_cavity_population": float(abs(a[C])**2),
        "failure_probability": 1-p,
        "attempt_duration_s": max(link.flight_s+link.emission_s, link.flight_s+end)
                              - min(0.,link.flight_s+link.start_offset_s),
    }


def evaluate(config=Transfer()):
    b0,b1 = branch_result(config.rail0),branch_result(config.rail1)
    a0,a1 = b0["amplitude"],b1["amplitude"]
    c = a0*a1.conjugate()*config.residual_ion_overlap*np.exp(-1j*config.phase_correction_rad)
    gram = np.array([[abs(a0)**2,c],[c.conjugate(),abs(a1)**2]],complex)
    metrics = channel_metrics(gram)
    metrics["attempt_rate_upper_bound_hz"] = 1/max(b0["attempt_duration_s"],b1["attempt_duration_s"])
    metrics["transfer_rate_upper_bound_hz"] = metrics["mean_success"]*metrics["attempt_rate_upper_bound_hz"]
    return {"gram":gram,"metrics":metrics,"rail0":b0,"rail1":b1,
            "reference_state":reference_state(gram)}


def wavepacket(link=Link(), points=401):
    """Sample incident wave and conjugate receiver acceptance mode on arrival clock.

    Sampling is for diagnostics only; probabilities use exact matrix exponentials.
    """
    integer("points",points,2)
    start = min(0.,link.start_offset_s)
    end = max(link.emission_s,link.start_offset_s+link.capture_s)
    m = cascaded_generator(link)
    norm = optimal_capture_probability(link.receiver,link.capture_s)**.5
    rows=[]
    for t in np.linspace(start,end,points):
        f=0j;k=0j
        if 0 <= t <= link.emission_s:
            f = np.sqrt(link.source.kappa_external_s*link.source.collection_efficiency*link.transmission)*np.exp(1j*link.phase_rad)*(expm(m[:3,:3]*t)[C,S])
        if link.start_offset_s <= t <= link.start_offset_s+link.capture_s:
            k = -np.sqrt(link.receiver.kappa_external_s*link.receiver.collection_efficiency)*expm(m[3:,3:]*(link.start_offset_s+link.capture_s-t))[S,C]
        u = k.conjugate()/norm if norm>0 else 0j
        rows.append({"arrival_time_s":float(t),"incident_real":float(f.real),"incident_imag":float(f.imag),
                     "incident_flux_s":float(abs(f)**2),"optimal_mode_real":float(u.real),
                     "optimal_mode_imag":float(u.imag),"optimal_mode_flux_s":float(abs(u)**2)})
    return rows


def public_branch(b):
    b=dict(b);a=b.pop("amplitude")
    return {**b,"amplitude_real":a.real,"amplitude_imag":a.imag}


def write_csv(path,rows):
    with path.open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)


def run(output_dir=Path("results/EXP-024")):
    dest=Path(output_dir);dest.mkdir(parents=True,exist_ok=True)
    base=Link()
    ideal=replace(base.source,excited_loss_s=0.,source_loss_s=0.,
                  kappa_external_s=2*np.pi*4000,kappa_internal_s=0.)
    def pair(link): return Transfer(link,link)
    cases={
        "nominal_direct":pair(base),
        "loss_free_rectangular":pair(replace(base,source=ideal,receiver=ideal)),
        "transmission_50pct":pair(replace(base,transmission=.5)),
        "transmission_10pct":pair(replace(base,transmission=.1)),
        "receiver_mode_50pct":pair(replace(base,receiver=replace(base.receiver,collection_efficiency=.5))),
        "receiver_early_10ms":pair(replace(base,start_offset_s=-.01)),
        "receiver_late_10ms":pair(replace(base,start_offset_s=.01)),
        "synchronized_flight_1ms":pair(replace(base,flight_s=.001)),
        "receiver_drive_half":pair(replace(base,receiver=replace(base.receiver,drive_hz=base.receiver.drive_hz/2))),
        "receiver_drive_double":pair(replace(base,receiver=replace(base.receiver,drive_hz=base.receiver.drive_hz*2))),
        "both_carrier_offset_50hz":pair(replace(base,source=replace(base.source,output_offset_hz=50))),
        "rail1_carrier_offset_50hz":Transfer(base,replace(base,source=replace(base.source,output_offset_hz=50))),
        "rail1_phase_0p3":Transfer(base,replace(base,phase_rad=.3)),
        "rail1_phase_corrected":Transfer(base,replace(base,phase_rad=.3),phase_correction_rad=-.3),
        "rail1_transmission_50pct":Transfer(base,replace(base,transmission=.5)),
        "distinct_source_ion_states":Transfer(residual_ion_overlap=0.),
        "short_lived_receiver_aux":pair(replace(base,receiver=replace(base.receiver,excited_loss_s=1e9))),
        "no_temporal_overlap":pair(replace(base,start_offset_s=.05)),
    }
    summary={"status":"hypothetical effective dual-rail cascaded model; not a demonstrated thorium receiver",
             "cases":{},"timing_and_drive_sweep":[]}
    rows=[]
    print("EXP-024: Photon-to-nuclear-qubit absorption and inter-ion transfer")
    print("Exact one-way single-excitation chain; rectangular controls; no physical herald.")
    for name,cfg in cases.items():
        result=evaluate(cfg);m=result["metrics"];b=public_branch(result["rail0"])
        summary["cases"][name]={"config":asdict(cfg),"rail0":b,"rail1":public_branch(result["rail1"]),**m}
        rows.append({"case":name,**m,**{"rail0_"+k:v for k,v in b.items()}})
        f=m["survival_weighted_conditional_fidelity"]
        print(f"{name:35s} P={m['mean_success']:.6g} F_cond={f if f is not None else 'n/a'} shape_bound0={b['matched_shape_upper_bound']:.6g}")
    for offset in np.linspace(-.03,.03,13):
        for scale in (.25,.5,.75,1.,1.5,2.,3.):
            link=replace(base,start_offset_s=float(offset),receiver=replace(base.receiver,drive_hz=base.receiver.drive_hz*scale))
            b=public_branch(branch_result(link))
            summary["timing_and_drive_sweep"].append({"offset_s":float(offset),"receiver_drive_scale":scale,**b})
    best=max(summary["timing_and_drive_sweep"],key=lambda row:row["actual_capture_probability"])
    summary["best_grid_case"]=best
    print(f"Best discrete sweep: P={best['actual_capture_probability']:.6f}, receiver offset={best['offset_s']*1e3:.1f} ms, drive scale={best['receiver_drive_scale']}")
    print("Shape-matched bound assumes availability of an optimal incident pulse, not achieved by this source.")
    (dest/"receiver_summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False),encoding="utf-8")
    write_csv(dest/"receiver_metrics.csv",rows)
    write_csv(dest/"timing_drive_sweep.csv",summary["timing_and_drive_sweep"])
    write_csv(dest/"receiver_wavepackets.csv",wavepacket(base))
    print("Saved results in",dest)
    return summary


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir",type=Path,default=Path("results/EXP-024"))
    run(parser.parse_args().output_dir)
