"""EXP-005: driven two-level nuclear-transition Rabi dynamics.

The basis follows EXP-003:
    |0> = selected 229gTh3+ nuclear-ground component
    |1> = selected 229mTh3+ nuclear-isomer component

Literature anchor:
Campbell et al., PRL 108, 120802 (2012), estimate that assuming a
0.2 mu_N clock-transition matrix element, a cw intensity of 10 mW/cm^2
would produce a clock Rabi frequency of approximately 1 Hz.

That is a theoretical estimate, not a measured Rabi frequency. This module
interprets "1 Hz" as cyclic Rabi frequency f_R = Omega/(2*pi) = 1 Hz.
This convention is explicit so it can be changed if a source-specific
definition is established.

The model uses a rotating-frame two-level Hamiltonian and an isomer->ground
amplitude-damping channel. It does not include a full hyperfine-resolved
angular matrix element, polarization-dependent Clebsch-Gordan factors,
laser linewidth, motional sidebands, or QCCD transport.
"""
from __future__ import annotations

import csv
import json
import math
from pathlib import Path

import numpy as np

REFERENCE_INTENSITY_MW_CM2 = 10.0
REFERENCE_RABI_CYCLIC_HZ = 1.0  # Campbell 2012 estimate, convention stated above.
REFERENCE_MATRIX_ELEMENT_MU_N = 0.2  # assumed lower estimate in Campbell 2012.
ISOMER_HALF_LIFE_S = 1400.0
T1_S = ISOMER_HALF_LIFE_S / math.log(2.0)

# Sensitivity cases around the published theoretical reference point.
INTENSITY_CASES_MW_CM2 = (1.0, 10.0, 100.0)
DETUNING_CASES_HZ = (0.0, 0.1, 0.5, 1.0)


def rabi_cyclic_hz_from_intensity(intensity_mw_cm2: float) -> float:
    """Scale the reference Rabi frequency as sqrt(intensity).

    Assumes the same effective matrix element and polarization factor.
    This is a normalized sensitivity scaling, not a new apparatus prediction.
    """
    if not math.isfinite(intensity_mw_cm2) or intensity_mw_cm2 < 0:
        raise ValueError("intensity_mw_cm2 must be finite and nonnegative")
    return REFERENCE_RABI_CYCLIC_HZ * math.sqrt(
        intensity_mw_cm2 / REFERENCE_INTENSITY_MW_CM2
    )


def pi_pulse_duration_s(rabi_cyclic_hz: float) -> float:
    """For a resonant drive, t_pi = 1/(2 f_R)."""
    if not math.isfinite(rabi_cyclic_hz) or rabi_cyclic_hz <= 0:
        raise ValueError("rabi_cyclic_hz must be finite and positive")
    return 1.0 / (2.0 * rabi_cyclic_hz)


def ideal_excited_probability(
    time_s: np.ndarray | float,
    rabi_cyclic_hz: float,
    detuning_hz: float = 0.0,
) -> np.ndarray:
    """Ideal coherent two-level transition probability from |0> to |1>.

    H_rot / hbar = pi*f_R*sigma_x + pi*delta*sigma_z.
    P1(t) = f_R^2/(f_R^2+delta^2) * sin^2(pi*t*sqrt(f_R^2+delta^2)).
    """
    if not math.isfinite(rabi_cyclic_hz) or rabi_cyclic_hz < 0:
        raise ValueError("rabi_cyclic_hz must be finite and nonnegative")
    if not math.isfinite(detuning_hz):
        raise ValueError("detuning_hz must be finite")
    t = np.asarray(time_s, dtype=float)
    if not np.all(np.isfinite(t)) or np.any(t < 0):
        raise ValueError("time_s must be finite and nonnegative")
    effective = math.hypot(rabi_cyclic_hz, detuning_hz)
    if effective == 0:
        return np.zeros_like(t, dtype=float)
    contrast = (rabi_cyclic_hz / effective) ** 2
    return contrast * np.sin(math.pi * effective * t) ** 2


def simulate_qutip(
    intensity_mw_cm2: float = REFERENCE_INTENSITY_MW_CM2,
    detuning_hz: float = 0.0,
    times_s: np.ndarray | None = None,
    include_population_decay: bool = True,
) -> dict:
    """Simulate the driven qubit with QuTiP mesolve."""
    try:
        import qutip as qt
    except ImportError as exc:
        raise RuntimeError(
            "QuTiP is required for EXP-005. Install project dependencies first."
        ) from exc

    if not math.isfinite(detuning_hz):
        raise ValueError("detuning_hz must be finite")
    if times_s is None:
        # Four cycles at the reference 1 Hz cyclic Rabi frequency.
        times_s = np.linspace(0.0, 4.0, 1601)
    times_s = np.asarray(times_s, dtype=float)
    if times_s.ndim != 1 or len(times_s) < 2:
        raise ValueError("times_s must be a 1D array with at least two points")
    if not np.all(np.isfinite(times_s)) or np.any(np.diff(times_s) < 0):
        raise ValueError("times_s must be finite and nondecreasing")
    if times_s[0] < 0:
        raise ValueError("times_s cannot be negative")

    f_rabi = rabi_cyclic_hz_from_intensity(intensity_mw_cm2)
    # Angular frequencies: Omega=2*pi*f_R and Delta=2*pi*delta.
    omega_rad_s = 2.0 * math.pi * f_rabi
    delta_rad_s = 2.0 * math.pi * detuning_hz

    # H/hbar = (Omega/2)*sigma_x + (Delta/2)*sigma_z.
    hamiltonian = 0.5 * omega_rad_s * qt.sigmax() + 0.5 * delta_rad_s * qt.sigmaz()

    ground = qt.basis(2, 0)
    rho0 = qt.ket2dm(ground)

    collapse_ops = []
    if include_population_decay:
        # Our basis is |0>=ground, |1>=isomer: decay is |1> -> |0>.
        isomer_to_ground = qt.basis(2, 0) * qt.basis(2, 1).dag()
        collapse_ops.append(math.sqrt(1.0 / T1_S) * isomer_to_ground)

    projector_isomer = qt.basis(2, 1) * qt.basis(2, 1).dag()
    result = qt.mesolve(
        hamiltonian, rho0, times_s, c_ops=collapse_ops,
        e_ops=[projector_isomer],
        options={"store_states": True},
    )
    population = np.asarray(result.expect[0], dtype=float)
    ideal = ideal_excited_probability(times_s, f_rabi, detuning_hz)

    return {
        "times_s": times_s,
        "isomer_population": population,
        "ideal_no_decay_population": ideal,
        "rabi_cyclic_hz": f_rabi,
        "omega_rad_s": omega_rad_s,
        "detuning_hz": detuning_hz,
        "T1_s": T1_S,
        "include_population_decay": include_population_decay,
    }


def calculate_summary() -> dict:
    intensity_rows = []
    for intensity in INTENSITY_CASES_MW_CM2:
        f_rabi = rabi_cyclic_hz_from_intensity(intensity)
        intensity_rows.append({
            "intensity_mW_cm2": intensity,
            "rabi_cyclic_frequency_Hz": f_rabi,
            "angular_Rabi_frequency_rad_s": 2.0 * math.pi * f_rabi,
            "pi_pulse_duration_s": pi_pulse_duration_s(f_rabi),
            "two_pi_period_s": 1.0 / f_rabi,
            "status": "scaled_from_literature_theoretical_estimate",
        })

    detuning_rows = []
    f0 = REFERENCE_RABI_CYCLIC_HZ
    for detuning in DETUNING_CASES_HZ:
        effective = math.hypot(f0, detuning)
        p_max = 0.0 if effective == 0 else (f0 / effective) ** 2
        detuning_rows.append({
            "detuning_Hz": detuning,
            "ideal_max_isomer_probability": p_max,
            "status": "ideal_two_level_analytic_result",
        })

    return {
        "experiment": "EXP-005",
        "model": "driven_effective_two_level_nuclear_transition",
        "basis": {
            "ket_0": "selected 229gTh3+ nuclear-ground component",
            "ket_1": "selected 229mTh3+ nuclear-isomer component",
        },
        "literature_anchor": {
            "matrix_element_assumption_mu_N": REFERENCE_MATRIX_ELEMENT_MU_N,
            "reference_intensity_mW_cm2": REFERENCE_INTENSITY_MW_CM2,
            "reference_rabi_frequency_Hz": REFERENCE_RABI_CYCLIC_HZ,
            "source": "Campbell et al., PRL 108, 120802 (2012), arXiv:1110.2490",
            "status": "theoretical_estimate_not_measurement",
            "frequency_convention": "interpreted as cyclic frequency f_R=Omega/(2*pi); angular drive is Omega=2*pi*f_R",
        },
        "decay_input": {
            "isomer_half_life_s": ISOMER_HALF_LIFE_S,
            "derived_T1_s": T1_S,
            "status": "measured half-life converted to exponential population lifetime",
        },
        "hamiltonian": "H_rot/hbar = (Omega/2)*sigma_x + (Delta/2)*sigma_z",
        "equations": {
            "angular_rabi": "Omega = 2*pi*f_R",
            "angular_detuning": "Delta = 2*pi*delta",
            "ideal_population": "P1(t)=f_R^2/(f_R^2+delta^2)*sin^2(pi*t*sqrt(f_R^2+delta^2))",
            "resonant_pi_pulse": "t_pi = 1/(2*f_R)",
            "intensity_scaling": "f_R(I)=f_ref*sqrt(I/I_ref), assuming unchanged matrix element and polarization factor",
        },
        "intensity_sensitivity": intensity_rows,
        "detuning_sensitivity": detuning_rows,
        "limitations": [
            "The 0.2 mu_N matrix element is an assumed lower estimate in the 2012 proposal, not a direct measured matrix element for this selected transition.",
            "The approximately 1 Hz Rabi frequency at 10 mW/cm^2 is a theoretical estimate, not a measured Th-2293+ Rabi oscillation.",
            "The source's frequency convention is not explicitly encoded in the quoted one-line estimate; this project explicitly interprets it as cyclic frequency f_R=Omega/(2*pi).",
            "The intensity scaling assumes constant polarization and transition matrix element; no polarization-specific angular matrix element is evaluated.",
            "No hyperfine-resolved drive matrix elements, laser linewidth, motional sidebands, QCCD transport, or readout model is included.",
        ],
    }


def main() -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    out = Path("results/EXP-005")
    out.mkdir(parents=True, exist_ok=True)
    summary = calculate_summary()
    (out / "rabi_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )

    time = np.linspace(0.0, 4.0, 1601)
    trace_rows = []
    fig, ax = plt.subplots(figsize=(8, 5))
    for intensity in INTENSITY_CASES_MW_CM2:
        sim = simulate_qutip(
            intensity_mw_cm2=float(intensity),
            detuning_hz=0.0,
            times_s=time,
            include_population_decay=True,
        )
        ax.plot(
            sim["times_s"], sim["isomer_population"],
            label=f"{intensity:g} mW/cm²",
        )
        for t, p, ideal in zip(
            sim["times_s"], sim["isomer_population"],
            sim["ideal_no_decay_population"],
        ):
            trace_rows.append({
                "intensity_mW_cm2": intensity,
                "time_s": float(t),
                "isomer_population_with_T1_decay": float(p),
                "ideal_isomer_population_no_decay": float(ideal),
                "rabi_cyclic_Hz": sim["rabi_cyclic_hz"],
                "T1_s": T1_S,
            })

    ax.set_xlabel("Drive time (s)")
    ax.set_ylabel("Isomer-state population")
    ax.set_title("EXP-005: driven nuclear-transition Rabi dynamics")
    ax.set_ylim(-0.02, 1.02)
    ax.grid(True, alpha=0.25)
    ax.legend(title="Illustrative intensity")
    fig.tight_layout()
    fig.savefig(out / "rabi_oscillations.png", dpi=160)
    plt.close(fig)

    with (out / "rabi_traces.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(trace_rows[0].keys()))
        writer.writeheader()
        writer.writerows(trace_rows)

    print("EXP-005: driven effective nuclear-transition model")
    print("Simulation engine: QuTiP mesolve")
    print("Basis: |0>=229gTh3+ ground; |1>=229mTh3+ isomer")
    print("Literature anchor: approximately 1 Hz at 10 mW/cm^2, assuming 0.2 mu_N")
    print("Interpretation used: cyclic Rabi frequency f_R = Omega/(2*pi)")
    print(f"Derived T1 from 1400 s half-life: {T1_S:.3f} s")
    print("\nIntensity sensitivity:")
    for row in summary["intensity_sensitivity"]:
        print(
            f"I={row['intensity_mW_cm2']:g} mW/cm^2: "
            f"f_R={row['rabi_cyclic_frequency_Hz']:.4f} Hz; "
            f"t_pi={row['pi_pulse_duration_s']:.4f} s"
        )
    print("\nIdeal detuning sensitivity at the 1 Hz reference drive:")
    for row in summary["detuning_sensitivity"]:
        print(
            f"detuning={row['detuning_Hz']:.1f} Hz: "
            f"maximum P1={row['ideal_max_isomer_probability']:.6f}"
        )
    print("\nSaved results/EXP-005/rabi_summary.json")
    print("Saved results/EXP-005/rabi_traces.csv")
    print("Saved results/EXP-005/rabi_oscillations.png")
    print("\nWARNING: Rabi anchor and intensity scaling are theoretical estimates, not measured results.")


if __name__ == "__main__":
    main()
