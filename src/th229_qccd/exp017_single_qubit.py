"""EXP-017: universal single-qubit gate sensitivity in the Th-229 3+ QCCD model."""
from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
from dataclasses import dataclass, replace, asdict

import numpy as np
from scipy.linalg import expm

from .exp014_branching import (
    G, E, M, LOSS, N, CODE, Parameters, collapse_operators, liouvillian,
    ket, projector, transition, vec, unvec,
)
from .exp015_laser_noise import Shot, noisy_hamiltonian, logical_inputs
from .exp016_spam import readout_probabilities

X = np.array([[0, 1], [1, 0]], complex)
Y = np.array([[0, -1j], [1j, 0]], complex)
Z = np.diag([1., -1.]).astype(complex)
I = np.eye(2, dtype=complex)
H = (X + Z) / math.sqrt(2)


@dataclass(frozen=True)
class Rotation:
    """Rotation axis in the equatorial plane, or an ideal virtual-Z update."""
    axis: str
    angle: float
    phase: float = 0.

    def __post_init__(self):
        if self.axis not in ("xy", "z"):
            raise ValueError("axis must be xy or z")
        if not math.isfinite(self.angle) or not math.isfinite(self.phase):
            raise ValueError("angles must be finite")
        if self.axis == "z" and self.phase != 0:
            raise ValueError("z rotation does not take a phase")


@dataclass(frozen=True)
class Control:
    """Fixed shot offsets and fractional pulse-duration error."""
    shot: Shot = Shot()
    duration_error: float = 0.
    extra_dephasing_s: float = 0.

    def __post_init__(self):
        if not isinstance(self.shot, Shot):
            raise ValueError("shot must be a Shot")
        if not math.isfinite(self.duration_error) or self.duration_error <= -1:
            raise ValueError("duration error must exceed -1")
        if not math.isfinite(self.extra_dephasing_s) or self.extra_dephasing_s < 0:
            raise ValueError("dephasing must be finite and nonnegative")


def rx(angle):
    return Rotation("xy", angle)


def ry(angle):
    return Rotation("xy", angle, math.pi/2)


def rz(angle):
    return Rotation("z", angle)


def ideal_rotation(r):
    axis = Z if r.axis == "z" else math.cos(r.phase)*X + math.sin(r.phase)*Y
    return math.cos(r.angle/2)*I - 1j*math.sin(r.angle/2)*axis


def ideal_sequence(sequence):
    u = I.copy()
    for r in sequence:
        u = ideal_rotation(r) @ u
    return u


def euler_sequence(alpha, beta, gamma):
    """Chronological list for Rz(gamma) Ry(beta) Rz(alpha)."""
    return (rz(alpha), ry(beta), rz(gamma))


def gate_library():
    return {"X": (rx(math.pi),), "Y": (ry(math.pi),),
            "Z_virtual": (rz(math.pi),),
            "H": (rz(math.pi), ry(math.pi/2)),
            "Rx_pi_2": (rx(math.pi/2),), "Ry_pi_2": (ry(math.pi/2),),
            "arbitrary_euler": euler_sequence(.31, 1.17, -.71)}


def pulse_duration(r, p=Parameters(), control=Control()):
    if r.axis == "z":
        return 0.
    return p.pulse_s * abs(r.angle)/math.pi * (1+control.duration_error)


def unitary_channel(u):
    return np.kron(u.conj(), u)


def virtual_z_channel(angle):
    # Phase-reference convention: assign m phase +angle relative to g,
    # leave e and LOSS unchanged. Logical action is Rz up to global phase.
    u = np.eye(N, dtype=complex)
    u[M, M] = np.exp(1j*angle)
    return unitary_channel(u)


def rotation_channel(r, p=Parameters(), control=Control(), steps=200):
    """Full four-level channel for a square pulse; fixed nominal drive strength.

    No recalibration when angle or actual duration changes.
    Z is a perfect, instantaneous reference-frame operation, not a
    demonstrated physical Z pulse. Its extension outside the code is a convention.
    """
    if isinstance(steps, bool) or not isinstance(steps, (int, np.integer)) or steps < 1:
        raise ValueError("steps must be a positive integer")
    if r.axis == "z":
        return virtual_z_channel(r.angle)
    t = pulse_duration(r, p, control)
    if t == 0:
        return np.eye(N*N, dtype=complex)
    # The two-photon amplitude is proportional to 1/Delta.
    # Negative angles and negative intermediate detuning change its sign.
    phase = r.phase + (math.pi if r.angle < 0 else 0.) + (
        math.pi if p.one_photon_detuning_hz < 0 else 0.)
    s = replace(control.shot, phase_330_rad=control.shot.phase_330_rad+phase)
    h = noisy_hamiltonian(p, s)
    rates = replace(p, gamma_phi=p.gamma_phi+control.extra_dephasing_s)
    generator = liouvillian(h, collapse_operators(rates).values())
    return np.linalg.matrix_power(expm(generator*(t/steps)), steps)


def sequence_channel(sequence, p=Parameters(), control=Control(), steps=200):
    c = np.eye(N*N, dtype=complex)
    for r in sequence:
        c = rotation_channel(r, p, control, steps) @ c
    return c


def apply_channel(channel, rho):
    return unvec(channel @ vec(rho))


def logical_target(u, psi):
    out = np.zeros(N, complex)
    out[CODE] = u @ psi[CODE]
    return out


def gate_metrics(channel, target):
    """Six pure Pauli input states give exact qubit Haar state-average overlap.
    Leakage is counted as failure. Conditional overlap ratio is survival-weighted.
    """
    f, s = [], []
    for psi in logical_inputs():
        out = apply_channel(channel, projector(psi))
        aim = logical_target(target, psi)
        f.append(float(np.vdot(aim, out @ aim).real))
        s.append(float(np.trace(out[np.ix_(CODE, CODE)]).real))
    fidelity, survival = float(np.mean(f)), float(np.mean(s))
    return {"average_fidelity": fidelity, "average_infidelity": 1-fidelity,
            "average_logical_survival": survival, "average_leakage": 1-survival,
            "survival_weighted_conditional_fidelity": fidelity/survival if survival > 1e-12 else None,
            "six_input_fidelities": f}


def bloch_metrics(rho):
    code = rho[np.ix_(CODE, CODE)]
    s = float(np.trace(code).real)
    components = [float(np.trace(code @ op).real) for op in (X,Y,Z)]
    return {"logical_survival":s, "bloch_unconditional":components,
            "bloch_conditional":[v/s for v in components] if s > 1e-12 else None,
            "conditional_logical_purity":float(np.trace(code @ code).real/s**2) if s > 1e-12 else None,
            "full_purity":float(np.trace(rho @ rho).real),
            "outside_population":float(rho[LOSS,LOSS].real),
            "intermediate_population":float(rho[E,E].real)}


def repeated_gate(sequence, repetitions, p=Parameters(), control=Control(), steps=200):
    if isinstance(repetitions,bool) or not isinstance(repetitions,(int,np.integer)) or repetitions < 0:
        raise ValueError("repetitions must be a nonnegative integer")
    c = sequence_channel(sequence,p,control,steps)
    u = ideal_sequence(sequence)
    return gate_metrics(np.linalg.matrix_power(c,repetitions),np.linalg.matrix_power(u,repetitions))


def basis_readout(axis, psi, p=Parameters(), control=Control(), steps=200):
    """Rotate X or Y eigenbasis onto Z, then apply EXP-016 count POVM.
    Ideal input is specified separately from physical basis-rotation/readout.
    """
    rotations = {"Z": (), "X": (ry(-math.pi/2),), "Y": (rx(math.pi/2),)}
    if axis not in rotations:
        raise ValueError("basis must be X, Y or Z")
    rho = apply_channel(sequence_channel(rotations[axis],p,control,steps),projector(psi))
    return {"true_zero":float(rho[G,G].real), "true_one":float(rho[M,M].real),
            "reports_0_1_reject":readout_probabilities(rho).tolist()}


def run(output_dir=Path("results/EXP-017")):
    dest=Path(output_dir); dest.mkdir(parents=True,exist_ok=True)
    base=Parameters()
    ideal=replace(base,gamma_p=0.,gamma_s=0.,gamma_phi=0.)
    gates=gate_library()
    cases={
        "coherent_limit":(ideal,Control()),
        "baseline":(base,Control()),
        "duration_plus_5pct":(base,Control(duration_error=.05)),
        "duration_minus_5pct":(base,Control(duration_error=-.05)),
        "intensity_269_plus_5pct":(base,Control(Shot(intensity_269=1.05))),
        "phase_plus_0p1rad":(base,Control(Shot(phase_330_rad=.1))),
        "detuning_plus_25hz":(base,Control(Shot(detuning_error_hz=25.))),
        "dephasing_10_per_s":(base,Control(extra_dephasing_s=10.)),
    }
    summary={"status":"theoretical sensitivity model, not measured hardware",
             "parameters":asdict(base),"virtual_z":"ideal frame reference; physical implementation unverified",
             "scenarios":{},"repetition":[],"basis_readout":{},"bloch":[]}
    print("EXP-017: Universal single-qubit gate dynamics, 229Th3+")
    print("Fixed 4 ms pi-pulse benchmark; full EXP-014/015 channel.")
    print("Z is an ideal virtual frame update, not a physical gate demonstration.")
    rows=[]
    for name,(p,control) in cases.items():
        entry={"parameters":asdict(p),"control":asdict(control),"gates":{}}
        for label,seq in gates.items():
            metrics=gate_metrics(sequence_channel(seq,p,control),ideal_sequence(seq))
            metrics["drive_duration_s"]=sum(pulse_duration(r,p,control) for r in seq)
            entry["gates"][label]=metrics
            rows.append([name,label,metrics["drive_duration_s"],metrics["average_fidelity"],
                         metrics["average_logical_survival"],metrics["average_leakage"]])
        summary["scenarios"][name]=entry
        print(f"{name:27s} X={entry['gates']['X']['average_fidelity']:.6f} "
              f"Y={entry['gates']['Y']['average_fidelity']:.6f} H={entry['gates']['H']['average_fidelity']:.6f}")
    print("Repeated physical X gates (unconditional average fidelity):")
    for label,control in (("baseline",Control()),("duration_plus_5pct",Control(duration_error=.05))):
        for n in (1,2,4,8,16,32):
            m=repeated_gate(gates["X"],n,base,control)
            summary["repetition"].append({"case":label,"count":n,**m})
            print(f"  {label:22s} n={n:2d} F_avg={m['average_fidelity']:.6f} survival={m['average_logical_survival']:.6f}")
    print("Basis readout for ideal positive eigenstate input:")
    for axis,psi in (("Z",ket(G)),("X",(ket(G)+ket(M))/math.sqrt(2)),
                     ("Y",(ket(G)+1j*ket(M))/math.sqrt(2))):
        m=basis_readout(axis,psi)
        summary["basis_readout"][axis]=m
        print(f"  {axis}: true zero={m['true_zero']:.6f}; report zero={m['reports_0_1_reject'][0]:.6f}")
    for angle in np.linspace(0,2*math.pi,41):
        r=rx(float(angle))
        rho=apply_channel(rotation_channel(r),projector(ket(G)))
        summary["bloch"].append({"time_s":pulse_duration(r),"angle_rad":float(angle),**bloch_metrics(rho)})
    (dest/"single_qubit_summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False),encoding="utf-8")
    with (dest/"gate_sweep.csv").open("w",encoding="utf-8",newline="") as f:
        w=csv.writer(f); w.writerow(["scenario","gate","drive_duration_s","average_fidelity","survival","leakage"]); w.writerows(rows)
    with (dest/"bloch_trace.csv").open("w",encoding="utf-8",newline="") as f:
        w=csv.writer(f); w.writerow(["time_s","angle_rad","survival","rx","ry","rz","conditional_purity"])
        for b in summary["bloch"]:
            w.writerow([b["time_s"],b["angle_rad"],b["logical_survival"],*b["bloch_unconditional"],b["conditional_logical_purity"]])
    print("Saved outputs in",dest)
    print("WARNING: hypothetical controls, branching and readout; no laboratory gate certification.")
    return summary


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir",type=Path,default=Path("results/EXP-017"))
    run(parser.parse_args().output_dir)
