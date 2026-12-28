"""EXP-007: phenomenological laser-cooling and motional-state preparation.

This is a single-mode rate-equation / thermal-reservoir model.  Cooling
rates and final occupations are sensitivity assumptions, not measured
229Th3+ device parameters or a validated laser-cooling scheme.
"""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import qutip as qt
from scipy.constants import Boltzmann, hbar, pi

TRAP_FREQUENCY_HZ = 1.0e6
ETA_GROUND_STATE = 0.198912  # EXP-006 reference at 1 MHz, 148.382 nm equivalent k
INITIAL_NBAR = 20.0
TARGET_NBAR = 0.05
COOLING_RATES_PER_S = (0.5, 2.0, 5.0)
DURATION_S = 5.0
N_TIME_POINTS = 251
FREQUENCY_ASSUMPTION_HZ = TRAP_FREQUENCY_HZ
CUTOFF = 120


def validate_occupations(initial_nbar: float, target_nbar: float) -> None:
    if initial_nbar < 0 or target_nbar < 0:
        raise ValueError("Mean phonon occupations must be non-negative.")
    if target_nbar > initial_nbar:
        raise ValueError("Cooling target must not exceed initial occupation.")


def cooling_occupation(
    time_s: np.ndarray | float,
    initial_nbar: float,
    target_nbar: float,
    cooling_rate_per_s: float,
) -> np.ndarray:
    """Mean occupation for dn/dt=-gamma*(n-n_target)."""
    validate_occupations(initial_nbar, target_nbar)
    if cooling_rate_per_s < 0:
        raise ValueError("Cooling rate must be non-negative.")
    t = np.asarray(time_s, dtype=float)
    if np.any(t < 0):
        raise ValueError("Time values must be non-negative.")
    return target_nbar + (initial_nbar - target_nbar) * np.exp(
        -cooling_rate_per_s * t
    )


def effective_mode_temperature(nbar: float, frequency_hz: float) -> float:
    """Temperature corresponding to a thermal oscillator with occupation nbar."""
    if nbar < 0 or frequency_hz <= 0:
        raise ValueError("Occupation must be >= 0 and frequency must be > 0.")
    if nbar == 0:
        return 0.0
    omega = 2.0 * pi * frequency_hz
    return hbar * omega / (Boltzmann * np.log1p(1.0 / nbar))


def ld_rms(eta: float, nbar: float) -> float:
    """Thermal-state RMS Lamb-Dicke parameter eta*sqrt(2*nbar+1)."""
    if eta < 0 or nbar < 0:
        raise ValueError("eta and nbar must be non-negative.")
    return eta * np.sqrt(2.0 * nbar + 1.0)


def sideband_coupling_ratios(eta: float, nbar: float) -> tuple[float, float]:
    """Thermal-averaged first-order estimates for red and blue sidebands."""
    if eta < 0 or nbar < 0:
        raise ValueError("eta and nbar must be non-negative.")
    return eta * np.sqrt(nbar), eta * np.sqrt(nbar + 1.0)


def simulate_cooling_qutip(
    initial_nbar: float,
    target_nbar: float,
    cooling_rate_per_s: float,
    duration_s: float = DURATION_S,
    n_time_points: int = N_TIME_POINTS,
    cutoff: int = CUTOFF,
) -> pd.DataFrame:
    """Simulate damping into a thermal reservoir using QuTiP."""
    validate_occupations(initial_nbar, target_nbar)
    if cooling_rate_per_s < 0 or duration_s < 0 or n_time_points < 2:
        raise ValueError("Invalid cooling rate, duration, or number of time points.")
    if cutoff < 2 or initial_nbar >= cutoff:
        raise ValueError("Fock cutoff must exceed the initial mean occupation.")

    a = qt.destroy(cutoff)
    number = a.dag() * a
    rho0 = qt.thermal_dm(cutoff, initial_nbar)
    collapse_ops = [
        np.sqrt(cooling_rate_per_s * (target_nbar + 1.0)) * a,
    ]
    if target_nbar > 0:
        collapse_ops.append(np.sqrt(cooling_rate_per_s * target_nbar) * a.dag())

    times = np.linspace(0.0, duration_s, n_time_points)
    if cooling_rate_per_s == 0:
        numeric = np.full_like(times, initial_nbar, dtype=float)
    else:
        result = qt.mesolve(
            0.0 * number, rho0, times, collapse_ops, e_ops=[number],
            options={"store_states": False},
        )
        numeric = np.asarray(result.expect[0], dtype=float)

    analytic = cooling_occupation(
        times, initial_nbar, target_nbar, cooling_rate_per_s
    )
    return pd.DataFrame({
        "time_s": times,
        "nbar_qutip": numeric,
        "nbar_analytic": analytic,
        "absolute_error": np.abs(numeric - analytic),
    })


def run_experiment(output_dir: str | Path = "results/EXP-007") -> dict:
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)
    times = np.linspace(0.0, DURATION_S, N_TIME_POINTS)

    cooling_frames = []
    summary_cases = []
    for rate in COOLING_RATES_PER_S:
        frame = simulate_cooling_qutip(
            INITIAL_NBAR, TARGET_NBAR, rate, DURATION_S, N_TIME_POINTS, CUTOFF
        )
        frame.insert(0, "cooling_rate_per_s", rate)
        cooling_frames.append(frame)
        final_n = float(frame["nbar_qutip"].iloc[-1])
        summary_cases.append({
            "cooling_rate_per_s": rate,
            "initial_nbar": INITIAL_NBAR,
            "target_nbar": TARGET_NBAR,
            "final_nbar_qutip": final_n,
            "final_nbar_analytic": float(frame["nbar_analytic"].iloc[-1]),
            "max_abs_error": float(frame["absolute_error"].max()),
            "final_ld_rms": float(ld_rms(ETA_GROUND_STATE, final_n)),
            "effective_temperature_uK": effective_mode_temperature(
                final_n, FREQUENCY_ASSUMPTION_HZ
            ) * 1e6,
        })

    combined = pd.concat(cooling_frames, ignore_index=True)
    combined.to_csv(out / "cooling_dynamics.csv", index=False)

    fig, ax = plt.subplots(figsize=(8, 5))
    for rate, frame in zip(COOLING_RATES_PER_S, cooling_frames):
        ax.plot(frame["time_s"], frame["nbar_qutip"], label=f"{rate:g} s⁻¹")
    ax.axhline(TARGET_NBAR, linestyle="--", label="target occupation")
    ax.set(xlabel="Time (s)", ylabel="Mean phonon occupation, n̄",
           title="EXP-007: single-mode motional cooling")
    ax.grid(True, alpha=0.3)
    ax.legend(title="Cooling rate")
    fig.tight_layout()
    fig.savefig(out / "cooling_dynamics.png", dpi=180)
    plt.close(fig)

    sweep_rows = []
    for rate in COOLING_RATES_PER_S:
        for t in (0.0, 0.5, 1.0, 2.0, 5.0):
            nbar = float(cooling_occupation(t, INITIAL_NBAR, TARGET_NBAR, rate))
            red, blue = sideband_coupling_ratios(ETA_GROUND_STATE, nbar)
            sweep_rows.append({
                "cooling_rate_per_s": rate,
                "time_s": t,
                "nbar": nbar,
                "ld_rms": float(ld_rms(ETA_GROUND_STATE, nbar)),
                "red_sideband_ratio": float(red),
                "blue_sideband_ratio": float(blue),
            })
    pd.DataFrame(sweep_rows).to_csv(out / "cooling_sideband_metrics.csv", index=False)

    summary = {
        "experiment": "EXP-007",
        "model": "single harmonic mode coupled to a phenomenological thermal cooling reservoir",
        "trap_frequency_hz": FREQUENCY_ASSUMPTION_HZ,
        "eta_reference": ETA_GROUND_STATE,
        "initial_nbar": INITIAL_NBAR,
        "target_nbar": TARGET_NBAR,
        "cooling_rates_per_s": list(COOLING_RATES_PER_S),
        "duration_s": DURATION_S,
        "fock_cutoff": CUTOFF,
        "cases": summary_cases,
        "limitations": [
            "Cooling rates and target occupation are illustrative sensitivity assumptions.",
            "This is not a measured 229Th3+ cooling rate or a validated laser-cooling transition scheme.",
            "The reference eta inherits EXP-006's single-photon-equivalent wavelength simplification.",
            "Real two-photon clock-transition geometry requires its own effective wave-vector calculation.",
            "The model omits recoil details, laser detuning, saturation, spontaneous-emission branching, and multi-mode coupling."
        ],
    }
    (out / "cooling_summary.json").write_text(json.dumps(summary, indent=2))
    print("EXP-007: laser cooling and motional-state preparation")
    print("Model: one harmonic mode coupled to a phenomenological thermal cooling reservoir")
    print(f"Trap frequency assumption: {FREQUENCY_ASSUMPTION_HZ / 1e6:.3f} MHz")
    print(f"Initial nbar={INITIAL_NBAR:.3f}; target nbar={TARGET_NBAR:.3f}")
    print("Cooling cases:")
    for case in summary_cases:
        print(
            f"  rate={case['cooling_rate_per_s']:.1f}/s: "
            f"nbar(5 s)={case['final_nbar_qutip']:.6f}; "
            f"analytic={case['final_nbar_analytic']:.6f}; "
            f"LD RMS={case['final_ld_rms']:.6f}"
        )
    print(f"Saved {out / 'cooling_summary.json'}")
    print(f"Saved {out / 'cooling_dynamics.csv'}")
    print(f"Saved {out / 'cooling_dynamics.png'}")
    print(f"Saved {out / 'cooling_sideband_metrics.csv'}")
    print("WARNING: cooling parameters are sensitivity assumptions, not measured device data.")
    return summary


if __name__ == "__main__":
    run_experiment()
