"""EXP-015: laser noise sensitivity for the 229Th3+ nuclear-qubit model.

Full EXP-014 Lindblad channel, with shot-static intensity, optical phase
and residual two-photon frequency errors. No measured laser noise data.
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

from .exp014_branching import (
    G, E, M, LOSS, N, Parameters, hamiltonian, collapse_operators,
    liouvillian, ket, projector, transition, vec, unvec, state_metrics,
)


@dataclass(frozen=True)
class Noise:
    """RMS inputs: fractional intensity CV, radians, ordinary Hz, s^-1."""
    intensity_cv_269: float = 0.0
    intensity_cv_330: float = 0.0
    intensity_log_correlation: float = 0.0
    phase_rms_269_rad: float = 0.0
    phase_rms_330_rad: float = 0.0
    phase_correlation: float = 0.0
    two_photon_detuning_rms_hz: float = 0.0
    extra_dephasing_s: float = 0.0

    def __post_init__(self):
        for k, v in asdict(self).items():
            if not math.isfinite(v) or (abs(v)>1 if "correlation" in k else v<0):
                raise ValueError(f"Invalid noise parameter {k}: {v}")


@dataclass(frozen=True)
class Shot:
    intensity_269: float = 1.0
    intensity_330: float = 1.0
    phase_269_rad: float = 0.0
    phase_330_rad: float = 0.0
    detuning_error_hz: float = 0.0

    def __post_init__(self):
        for k,v in asdict(self).items():
            if not math.isfinite(v) or (k.startswith("intensity") and v<=0):
                raise ValueError(f"Invalid shot parameter {k}: {v}")


def positive_intensity(cv, z):
    """Unit-mean lognormal intensity factor with coefficient of variation cv."""
    s = math.sqrt(math.log1p(cv*cv))
    return math.exp(s*z - 0.5*s*s)


def correlated(z1,z2,r):
    return r*z1 + math.sqrt(max(0.0, 1-r*r))*z2


def shot_from_normal(noise, z):
    """Five independent standard normals map to a physical shot."""
    z = np.asarray(z, float)
    if z.shape!=(5,) or not np.all(np.isfinite(z)):
        raise ValueError("Expected five finite standard-normal variates.")
    return Shot(
        positive_intensity(noise.intensity_cv_269,z[0]),
        positive_intensity(noise.intensity_cv_330,correlated(z[0],z[1],noise.intensity_log_correlation)),
        noise.phase_rms_269_rad*z[2],
        noise.phase_rms_330_rad*correlated(z[2],z[3],noise.phase_correlation),
        noise.two_photon_detuning_rms_hz*z[4],
    )


def noisy_hamiltonian(p, shot):
    """Keep nominal pulse duration and calibration; do not retune per shot.

    Both photons are absorbed: H_eg and H_me acquire +i phi phases.
    Thus effective g->m phase is phi_269+phi_330, not their difference.
    Differential light shifts emerge from the full intermediate-level model.
    """
    h = hamiltonian(p)
    for to,fr,factor,phase in (
        (E,G,shot.intensity_269,shot.phase_269_rad),
        (M,E,shot.intensity_330,shot.phase_330_rad),
    ):
        h[to,fr] *= math.sqrt(factor)*np.exp(1j*phase)
        h[fr,to] = h[to,fr].conjugate()
    h[M,M] -= 2*math.pi*shot.detuning_error_hz
    return h


def shot_channel(p=Parameters(), shot=Shot(), extra_dephasing_s=0., steps=200):
    """Constant-noise, full 4-state CPTP propagator (including leakage sink)."""
    if not math.isfinite(extra_dephasing_s) or extra_dephasing_s<0:
        raise ValueError("Extra dephasing must be finite and nonnegative.")
    if isinstance(steps,bool) or not isinstance(steps,(int,np.integer)) or steps<1:
        raise ValueError("steps must be a positive integer.")
    p_decay = replace(p,gamma_phi=p.gamma_phi+extra_dephasing_s)
    generator = liouvillian(noisy_hamiltonian(p,shot),collapse_operators(p_decay).values())
    return np.linalg.matrix_power(expm(generator*(p.pulse_s/steps)),steps)


def logical_inputs():
    return [ket(G),ket(M)] + [(ket(G)+phase*ket(M))/math.sqrt(2)
                              for phase in (1,-1,1j,-1j)]


def channel_metrics(channel):
    """Six-input leakage-inclusive average fidelity, fixed target X phase.

    Population transfer is for |g>; coherence and purity are measured
    for the |+> input after ensemble averaging (not averaged magnitudes).
    """
    x = transition(G,M)+transition(M,G)
    states = logical_inputs()
    out = [unvec(channel@vec(projector(s))) for s in states]
    fidelity = float(np.mean([np.vdot(x@s,r@(x@s)).real for s,r in zip(states,out)]))
    survival = float(np.mean([(r[G,G]+r[M,M]).real for r in out]))
    plus = state_metrics(out[2])
    return {
        "average_x_fidelity": fidelity,
        "average_gate_infidelity": 1-fidelity,
        "average_logical_survival": survival,
        "ground_input_isomer_population": float(out[0][M,M].real),
        "ground_input_outside_population": float(out[0][LOSS,LOSS].real),
        "plus_input_coherence_abs": plus["logical_coherence_abs"],
        "plus_input_full_purity": plus["full_purity"],
    }


def ensemble(p=Parameters(), noise=Noise(), samples=256, seed=229, normals=None):
    """Average physical channels over reproducible shot-static noise.

    No postselection. Standard error is over independent draws of the
    per-shot six-input average fidelity; not a hardware uncertainty.
    """
    if isinstance(samples,bool) or not isinstance(samples,(int,np.integer)) or samples<2:
        raise ValueError("samples must be an integer >= 2.")
    if normals is None:
        normals = np.random.default_rng(seed).standard_normal((samples,5))
    else:
        normals = np.asarray(normals,float)
        if normals.shape!=(samples,5) or not np.all(np.isfinite(normals)):
            raise ValueError("normals must have shape (samples,5) and be finite.")
    total = np.zeros((N*N,N*N),complex)
    values = np.empty(samples)
    # No random errors: evaluate once, rather than repeating the same channel.
    if not any(v for k,v in asdict(noise).items() if "correlation" not in k and k!="extra_dephasing_s"):
        average = shot_channel(p,extra_dephasing_s=noise.extra_dephasing_s)
        values.fill(channel_metrics(average)["average_x_fidelity"])
    else:
        for i,z in enumerate(normals):
            c = shot_channel(p,shot_from_normal(noise,z),noise.extra_dephasing_s)
            total += c
            values[i] = channel_metrics(c)["average_x_fidelity"]
        average = total/samples
    metrics = channel_metrics(average)
    metrics.update({
        "mc_standard_error": float(np.std(values,ddof=1)/math.sqrt(samples)),
        "shot_fidelity_p05": float(np.quantile(values,.05)),
        "shot_fidelity_p95": float(np.quantile(values,.95)),
        "samples": int(samples), "seed": int(seed),
    })
    return {"metrics":metrics,"channel":average,"shot_fidelities":values}


def run(output_dir=Path("results/EXP-015"), samples=256, seed=229):
    dest=Path(output_dir)
    dest.mkdir(parents=True,exist_ok=True)
    p=Parameters()
    cases={
        "exp014_baseline":Noise(),
        "intensity_1pct_each":Noise(intensity_cv_269=.01,intensity_cv_330=.01),
        "intensity_5pct_each":Noise(intensity_cv_269=.05,intensity_cv_330=.05),
        "phase_0p10rad_each":Noise(phase_rms_269_rad=.10,phase_rms_330_rad=.10),
        "phase_0p30rad_each":Noise(phase_rms_269_rad=.30,phase_rms_330_rad=.30),
        "frequency_10hz_rms":Noise(two_photon_detuning_rms_hz=10),
        "frequency_50hz_rms":Noise(two_photon_detuning_rms_hz=50),
        "combined":Noise(intensity_cv_269=.05,intensity_cv_330=.05,phase_rms_269_rad=.1,
                         phase_rms_330_rad=.1,two_photon_detuning_rms_hz=10),
        "fast_dephasing_proxy":Noise(extra_dephasing_s=10),
    }
    summary={"status":"hypothetical noise sensitivity, not measured device data",
             "base_parameters":asdict(p),"scenarios":{}}
    print("EXP-015: Laser noise and nuclear-qubit X-gate robustness")
    print("Full EXP-014 Lindblad model; shot-static noise, separate dephasing proxy.")
    print(f"Samples: {samples}; random seed: {seed}; 4 ms benchmark.")
    print("Scenario                      P(isomer)   Avg X fidelity  MC std error   |rho_gm| (+ input)")
    for name,noise in cases.items():
        r=ensemble(p,noise,samples,seed)
        m=r["metrics"]
        summary["scenarios"][name]={"noise":asdict(noise),**m}
        print(f"{name:29s} {m['ground_input_isomer_population']:10.6f} "
              f"{m['average_x_fidelity']:15.6f} {m['mc_standard_error']:13.6f} "
              f"{m['plus_input_coherence_abs']:17.6f}")
    base=summary["scenarios"]["exp014_baseline"]["average_x_fidelity"]
    for row in summary["scenarios"].values():
        row["excess_infidelity_vs_baseline"]=base-row["average_x_fidelity"]
    (dest/"laser_noise_summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False),encoding="utf-8")
    keys=list(next(iter(summary["scenarios"].values())).keys())
    keys.remove("noise")
    with (dest/"laser_noise_sweep.csv").open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=["scenario",*keys])
        w.writeheader()
        for name,row in summary["scenarios"].items():
            w.writerow({"scenario":name,**{k:row[k] for k in keys}})
    print("Saved",dest/"laser_noise_summary.json")
    print("Saved",dest/"laser_noise_sweep.csv")
    print("WARNING: noise parameters, branching, and pulse calibration are assumptions.")
    return summary


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir",type=Path,default=Path("results/EXP-015"))
    parser.add_argument("--samples",type=int,default=256)
    parser.add_argument("--seed",type=int,default=229)
    a=parser.parse_args()
    run(a.output_dir,a.samples,a.seed)
