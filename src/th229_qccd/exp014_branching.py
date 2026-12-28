"""EXP-014: branching-resolved Lindblad sensitivity model for 229Th3+.

Four states: g, e, m (EXP-013) plus an absorbing outside-state reservoir.
Uses NumPy/SciPy matrix exponentials, not a time-step ODE across 10 GHz.
All branching fractions and pure-dephasing rates are hypothetical.
The upper isomer state cannot be reached by spontaneous decay from e;
no e-to-m spontaneous-emission channel is included.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
from dataclasses import dataclass, asdict, replace
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from .exp013_three_level import (
    ONE_PHOTON_DETUNING_HZ, PI_PULSE_DURATION_S,
    ELECTRONIC_7S_LIFETIME_S, INTERMEDIATE_DECAY_RATE_NOMINAL_S,
    INTERMEDIATE_DECAY_RATE_LOW_S, make_drive_parameters,
    build_rotating_frame_hamiltonian, simulate_three_level_no_jump,
)

G, E, M, LOSS = range(4)
N = 4
CODE = [G, M]


@dataclass(frozen=True)
class Branching:
    """Fractions of 7P decay into selected g or other states."""
    to_ground: float = 0.5
    to_loss: float = 0.5

    def __post_init__(self):
        values = (self.to_ground, self.to_loss)
        if any(not math.isfinite(x) or not 0 <= x <= 1 for x in values):
            raise ValueError("Branching fractions must be finite and in [0,1].")
        if not math.isclose(sum(values), 1.0, rel_tol=0.0, abs_tol=1e-12):
            raise ValueError("Branching fractions must sum to one.")


@dataclass(frozen=True)
class Parameters:
    pulse_s: float = PI_PULSE_DURATION_S
    one_photon_detuning_hz: float = ONE_PHOTON_DETUNING_HZ
    two_photon_detuning_hz: float = 0.0
    gamma_p: float = INTERMEDIATE_DECAY_RATE_NOMINAL_S
    gamma_s: float = 1.0 / ELECTRONIC_7S_LIFETIME_S
    gamma_phi: float = 0.0  # pure logical coherence decay rate, s^-1
    branching: Branching = Branching()

    def __post_init__(self):
        if not math.isfinite(self.pulse_s) or self.pulse_s <= 0:
            raise ValueError("Pulse duration must be positive and finite.")
        if not math.isfinite(self.one_photon_detuning_hz) or self.one_photon_detuning_hz == 0:
            raise ValueError("One-photon detuning must be finite and nonzero.")
        if not math.isfinite(self.two_photon_detuning_hz):
            raise ValueError("Two-photon detuning must be finite.")
        if any(not math.isfinite(x) or x < 0 for x in (self.gamma_p, self.gamma_s, self.gamma_phi)):
            raise ValueError("Decay rates must be finite and nonnegative.")
        if not isinstance(self.branching, Branching):
            raise ValueError("branching must be a Branching object.")


def ket(i):
    return np.eye(N, dtype=complex)[:, i]


def projector(psi):
    return np.outer(psi, psi.conj())


def transition(to, source):
    return np.outer(ket(to), ket(source).conj())


def hamiltonian(p):
    """Extend EXP-013 H/hbar (rad/s) by an uncoupled absorbing state."""
    drive = make_drive_parameters(p.pulse_s, p.one_photon_detuning_hz,
                                  p.two_photon_detuning_hz)
    h = np.zeros((N, N), complex)
    h[:3, :3] = build_rotating_frame_hamiltonian(
        drive.omega_269_rad_s, drive.omega_330_rad_s,
        p.one_photon_detuning_hz, p.two_photon_detuning_hz)
    return h


def collapse_operators(p):
    """Independent incoherent decay channels; no coherent photon recovery."""
    b = p.branching
    channels = {
        "e_to_g": math.sqrt(p.gamma_p * b.to_ground) * transition(G, E),
        "e_to_loss": math.sqrt(p.gamma_p * b.to_loss) * transition(LOSS, E),
        "g_to_loss": math.sqrt(p.gamma_s) * transition(LOSS, G),
        "m_to_loss": math.sqrt(p.gamma_s) * transition(LOSS, M),
        "pure_dephasing": math.sqrt(p.gamma_phi / 2) *
                          (transition(G, G) - transition(M, M)),
    }
    return channels


def vec(a):
    return np.asarray(a).reshape(-1, order="F")


def unvec(v):
    return np.asarray(v).reshape((N, N), order="F")


def liouvillian(h, collapses):
    """Column-stacked GKSL generator: vec(A rho B)=(B.T kron A) vec(rho)."""
    ident = np.eye(N)
    l = -1j * (np.kron(ident, h) - np.kron(h.T, ident))
    for c in collapses:
        d = c.conj().T @ c
        l += np.kron(c.conj(), c) - 0.5 * (
            np.kron(ident, d) + np.kron(d.T, ident))
    return l


def density(psi):
    psi = np.asarray(psi, complex)
    if psi.shape != (N,) or not np.all(np.isfinite(psi)) or not np.isclose(
            np.vdot(psi, psi), 1, rtol=0, atol=1e-12):
        raise ValueError("Expected a normalized four-component state.")
    return projector(psi)


def propagator(p, points=201):
    """One constant-H step, with cumulative expected radiative event counts.

    Counts are unconditional expectations, NOT probability of at least one
    jump. An ion returned to the driven manifold may radiate again.
    """
    if isinstance(points, bool) or not isinstance(points, (int, np.integer)) or points < 2:
        raise ValueError("points must be an integer >= 2.")
    l = liouvillian(hamiltonian(p), collapse_operators(p).values())
    a = np.zeros((N*N+2, N*N+2), complex)
    a[:N*N, :N*N] = l
    a[N*N, :N*N] = p.gamma_p * vec(transition(E, E).T)
    a[N*N+1, :N*N] = p.gamma_s * vec((transition(G, G)+transition(M, M)).T)
    return expm(a * (p.pulse_s / (points-1)))


def propagate(p=Parameters(), psi=None, points=201):
    """Unconditional density matrices and count trajectories (no renormalization)."""
    if psi is None:
        psi = ket(G)
    step = propagator(p, points)
    x = np.zeros(N*N+2, complex)
    x[:N*N] = vec(density(psi))
    rhos = np.empty((points, N, N), complex)
    counts = np.empty((points, 2))
    for i in range(points):
        rhos[i] = unvec(x[:N*N])
        counts[i] = x[N*N:].real
        if i+1 < points:
            x = step @ x
    return {"times_s": np.linspace(0, p.pulse_s, points),
            "rho": rhos, "populations": np.diagonal(rhos, axis1=1, axis2=2).real,
            "expected_p_events": counts[:, 0], "expected_s_events": counts[:, 1]}


def state_metrics(rho):
    logical = rho[np.ix_(CODE, CODE)]
    survival = float(np.trace(logical).real)
    return {"ground": float(rho[G,G].real), "intermediate": float(rho[E,E].real),
            "isomer": float(rho[M,M].real), "outside": float(rho[LOSS,LOSS].real),
            "logical_survival": survival,
            "logical_coherence_abs": float(abs(rho[G,M])),
            "full_purity": float(np.trace(rho @ rho).real),
            "conditional_logical_purity": (
                float(np.trace(logical @ logical).real / survival**2)
                if survival > 1e-12 else None)}


def gate_metrics(p=Parameters(), points=201):
    """Unconditional average X-gate overlap over six Pauli eigenstates.

    The six states are a qubit state 2-design. Loss/outside and residual
    intermediate population contribute zero target overlap. This is a
    leakage-inclusive state-average fidelity, not postselected fidelity.
    """
    channel = np.linalg.matrix_power(propagator(p, points), points-1)[:N*N, :N*N]
    X = transition(G,M) + transition(M,G)
    states = [ket(G), ket(M)]
    for phase in (1, -1, 1j, -1j):
        states.append((ket(G)+phase*ket(M))/math.sqrt(2))
    fidelities, survivals = [], []
    for psi in states:
        rho = unvec(channel @ vec(projector(psi)))
        ideal = X @ psi
        fidelities.append(float(np.vdot(ideal, rho @ ideal).real))
        survivals.append(float((rho[G,G]+rho[M,M]).real))
    return {"average_x_fidelity": float(np.mean(fidelities)),
            "average_logical_survival": float(np.mean(survivals)),
            "average_gate_infidelity": 1.0-float(np.mean(fidelities)),
            "six_input_fidelities": fidelities}


def run(output_dir=Path("results/EXP-014")):
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    base = Parameters()
    scenarios = {
        "absorbing_reference": replace(base, branching=Branching(0,1)),
        "half_ground_return": base,
        "all_ground_return": replace(base, branching=Branching(1,0)),
        "ninety_percent_ground_return": replace(base, branching=Branching(.9,.1)),
        "lower_decay": replace(base, gamma_p=INTERMEDIATE_DECAY_RATE_LOW_S),
        "detuned_50_hz": replace(base, two_photon_detuning_hz=50),
        "dephasing_10_per_s": replace(base, gamma_phi=10),
    }
    summary = {"model_status": "theoretical sensitivity model, not measured device data",
               "branching_status": "hypothetical independent decay channels",
               "scenarios": {}}
    rows = []
    print("EXP-014: Branching-resolved Lindblad dynamics, 229Th3+")
    print("Sensitivity assumptions only; no measured branching fractions.")
    print("Drive benchmark: 4 ms pi pulse, 10 GHz one-photon detuning.")
    print("Scenario                     P(isomer)    P(outside)    avg X fidelity   E[7P events]")
    for name, p in scenarios.items():
        result = propagate(p)
        final = state_metrics(result["rho"][-1])
        gate = gate_metrics(p)
        plus = propagate(p, (ket(G)+ket(M))/math.sqrt(2))
        entry = {"parameters": asdict(p), **final, **gate,
                 "plus_input_final_coherence_abs": float(abs(plus["rho"][-1,G,M])),
                 "expected_p_events": float(result["expected_p_events"][-1]),
                 "expected_s_events": float(result["expected_s_events"][-1])}
        summary["scenarios"][name] = entry
        print(f"{name:28s} {final['isomer']:10.6f} {final['outside']:12.6f} "
              f"{gate['average_x_fidelity']:15.6f} {entry['expected_p_events']:13.6f}")
        for i, t in enumerate(result["times_s"]):
            rows.append([name, t, *result["populations"][i],
                         abs(result["rho"][i,G,M]),
                         result["expected_p_events"][i], result["expected_s_events"][i]])
    print("Coherence and purity for initial |+> (coherence) or |g> (purity):")
    for name, entry in summary["scenarios"].items():
        print(f"{name:28s} |rho_gm|={entry['plus_input_final_coherence_abs']:.6f} " 
              f"purity={entry['full_purity']:.6f} " 
              f"logical survival={entry['logical_survival']:.6f}")
    ref = simulate_three_level_no_jump(points=201)
    absorb = summary["scenarios"]["absorbing_reference"]
    summary["exp013_comparison"] = {
        "exp013_isomer_no_jump": ref["final_isomer_no_jump"],
        "exp014_absorbing_isomer": absorb["isomer"],
        "difference": absorb["isomer"]-ref["final_isomer_no_jump"]}
    print("EXP-013 absorbing-limit isomer:", f"{ref['final_isomer_no_jump']:.9f}")
    print("EXP-014 difference:", f"{summary['exp013_comparison']['difference']:+.3e}")
    summary_path = output_dir / "branching_summary.json"
    summary_path.write_text(json.dumps(summary, indent=2, allow_nan=False), encoding="utf-8")
    with (output_dir / "branching_traces.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(["scenario","time_s","P_g","P_e","P_m","P_outside",
                         "abs_rho_gm","expected_7P_events","expected_7S_events"])
        writer.writerows(rows)
    print("Saved", summary_path)
    print("Saved", output_dir / "branching_traces.csv")
    print("WARNING: inferred drive, simplified independent channels; not a gate demonstration.")
    return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=Path("results/EXP-014"))
    run(parser.parse_args().output_dir)
