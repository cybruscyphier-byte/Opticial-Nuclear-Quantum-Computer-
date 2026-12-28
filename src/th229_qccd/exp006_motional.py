"""EXP-006: single-ion motional dynamics for 229Th3+.

Scope:
- single-ion, single harmonic mode;
- 229Th3+ inertial mass estimated from neutral atomic mass minus 3 electron
  masses (electronic binding-energy correction neglected);
- 148.382 nm single-photon wavevector used as a baseline reference;
- trap frequencies, mode angle, initial phonon occupation, and heating rates
  are explicitly sensitivity-sweep assumptions, not measurements of a
  particular Th-229 QCCD device.

The source group also describes a two-photon 269.66/329.91 nm route. For that
configuration, replace k by the geometry-dependent effective wavevector
(k1 +/- k2) projected onto the selected motional mode. This module does not
pretend the 148.382 nm single-photon eta is the value for that two-photon setup.
"""
from __future__ import annotations

import csv
import json
import math
from pathlib import Path

import numpy as np

# CODATA/NIST constants.
HBAR_J_S = 1.054571817e-34
C_M_S = 299792458.0
U_KG = 1.66053906892e-27
ELECTRON_RELATIVE_MASS_U = 5.485799090441e-4
KB_J_K = 1.380649e-23
EV_J = 1.602176634e-19

# 229Th neutral atomic mass from evaluated nuclide data source.
TH229_NEUTRAL_ATOMIC_MASS_U = 229.031793027
ION_CHARGE_STATE = 3

# Nuclear transition energy used in EXP-001; single-photon equivalent wavelength.
NUCLEAR_TRANSITION_ENERGY_EV = 8.355733554021

# Sensitivity sweep, not experimentally calibrated trap values for Th-2293+.
TRAP_FREQUENCIES_HZ = (100_000.0, 500_000.0, 1_000_000.0, 3_000_000.0)
MODE_ANGLES_DEG = (0.0, 45.0, 90.0)
INITIAL_PHONON_OCCUPATIONS = (0.0, 0.5, 5.0, 20.0)
HEATING_RATE_CASES_S = (0.0, 1.0, 10.0)  # initial d<n>/dt in phonons/s; assumed
REFERENCE_TRAP_FREQUENCY_HZ = 1_000_000.0
REFERENCE_MODE_ANGLE_DEG = 0.0
REFERENCE_INITIAL_NBAR = 0.0
THERMAL_BATH_NBAR = 1000.0  # phenomenological bath parameter, not trap temperature
HEATING_DURATION_S = 1.0
HEATING_TIME_POINTS = 201
OSCILLATOR_CUTOFF = 80


def ion_mass_kg() -> float:
    """Approximate 229Th3+ ion mass.

    Uses neutral atomic mass - 3 electron masses. The small ionization
    binding-energy/c^2 correction is neglected and documented.
    """
    ion_mass_u = (
        TH229_NEUTRAL_ATOMIC_MASS_U
        - ION_CHARGE_STATE * ELECTRON_RELATIVE_MASS_U
    )
    return ion_mass_u * U_KG


def single_photon_wavelength_m() -> float:
    """Calculate lambda=h*c/E from the nuclear transition energy."""
    h_j_s = 2.0 * math.pi * HBAR_J_S
    return h_j_s * C_M_S / (NUCLEAR_TRANSITION_ENERGY_EV * EV_J)


def zero_point_length_m(trap_frequency_hz: float) -> float:
    """Ground-state rms length sqrt(hbar/(2*m*omega))."""
    if not math.isfinite(trap_frequency_hz) or trap_frequency_hz <= 0:
        raise ValueError("trap_frequency_hz must be finite and positive")
    omega = 2.0 * math.pi * trap_frequency_hz
    return math.sqrt(HBAR_J_S / (2.0 * ion_mass_kg() * omega))


def lamb_dicke_parameter(
    trap_frequency_hz: float,
    wavelength_m: float | None = None,
    mode_angle_deg: float = 0.0,
    mode_participation: float = 1.0,
) -> float:
    """Single-ion eta = |k dot e_mode| * z_zpf * mode_participation."""
    if wavelength_m is None:
        wavelength_m = single_photon_wavelength_m()
    if not math.isfinite(wavelength_m) or wavelength_m <= 0:
        raise ValueError("wavelength_m must be finite and positive")
    if not math.isfinite(mode_angle_deg):
        raise ValueError("mode_angle_deg must be finite")
    if not math.isfinite(mode_participation) or mode_participation < 0:
        raise ValueError("mode_participation must be finite and nonnegative")
    k = 2.0 * math.pi / wavelength_m
    projection = abs(math.cos(math.radians(mode_angle_deg)))
    return k * projection * zero_point_length_m(trap_frequency_hz) * mode_participation


def ld_rms_parameter(eta: float, mean_phonon_number: float) -> float:
    """RMS Lamb-Dicke excursion eta*sqrt(2*nbar+1)."""
    if not math.isfinite(eta) or eta < 0:
        raise ValueError("eta must be finite and nonnegative")
    if not math.isfinite(mean_phonon_number) or mean_phonon_number < 0:
        raise ValueError("mean_phonon_number must be finite and nonnegative")
    return eta * math.sqrt(2.0 * mean_phonon_number + 1.0)


def motional_energy_j(trap_frequency_hz: float, mean_phonon_number: float) -> float:
    """Mean oscillator energy hbar*omega*(nbar+1/2)."""
    if not math.isfinite(mean_phonon_number) or mean_phonon_number < 0:
        raise ValueError("mean_phonon_number must be finite and nonnegative")
    omega = 2.0 * math.pi * trap_frequency_hz
    return HBAR_J_S * omega * (mean_phonon_number + 0.5)


def sideband_coupling_ratios_ld(eta: float, fock_n: int) -> dict[str, float]:
    """First-order Lamb-Dicke sideband matrix-element ratios for Fock |n>.

    Red: |Omega_(n->n-1)|/Omega_carrier ~ eta*sqrt(n)
    Blue: |Omega_(n->n+1)|/Omega_carrier ~ eta*sqrt(n+1)
    """
    if not math.isfinite(eta) or eta < 0:
        raise ValueError("eta must be finite and nonnegative")
    if not isinstance(fock_n, int) or fock_n < 0:
        raise ValueError("fock_n must be a nonnegative integer")
    return {
        "red_sideband_ratio": eta * math.sqrt(fock_n),
        "blue_sideband_ratio": eta * math.sqrt(fock_n + 1),
    }


def thermal_bath_expected_nbar(
    times_s: np.ndarray,
    nbar_initial: float,
    initial_heating_rate_s: float,
    bath_nbar: float = THERMAL_BATH_NBAR,
) -> np.ndarray:
    """Expected occupation for a thermal oscillator bath.

    The damping constant gamma is chosen so that d<n>/dt at t=0 equals the
    requested initial heating rate:
      nbar(t) = n_bath + (nbar0 - n_bath)*exp(-gamma*t)
      gamma = heating_rate_initial/(n_bath - nbar0).

    This is a phenomenological thermal-bath sensitivity model. A real
    anomalous-heating spectrum may require a different model.
    """
    t = np.asarray(times_s, dtype=float)
    if t.ndim != 1 or not np.all(np.isfinite(t)) or np.any(t < 0):
        raise ValueError("times_s must be a finite nonnegative 1D array")
    for value, name in (
        (nbar_initial, "nbar_initial"),
        (initial_heating_rate_s, "initial_heating_rate_s"),
        (bath_nbar, "bath_nbar"),
    ):
        if not math.isfinite(value) or value < 0:
            raise ValueError(f"{name} must be finite and nonnegative")
    if bath_nbar <= nbar_initial and initial_heating_rate_s > 0:
        raise ValueError("bath_nbar must exceed nbar_initial for positive heating")
    if initial_heating_rate_s == 0:
        return np.full_like(t, nbar_initial, dtype=float)
    gamma = initial_heating_rate_s / (bath_nbar - nbar_initial)
    return bath_nbar + (nbar_initial - bath_nbar) * np.exp(-gamma * t)


def simulate_heating_qutip(
    trap_frequency_hz: float = REFERENCE_TRAP_FREQUENCY_HZ,
    nbar_initial: float = REFERENCE_INITIAL_NBAR,
    initial_heating_rate_s: float = 1.0,
    duration_s: float = HEATING_DURATION_S,
    n_time_points: int = HEATING_TIME_POINTS,
    cutoff: int = OSCILLATOR_CUTOFF,
    bath_nbar: float = THERMAL_BATH_NBAR,
) -> dict:
    """Simulate a single harmonic mode coupled to a thermal bath using QuTiP.

    A rotating/interacting frame is used (H=0) because this observable
    experiment tracks phonon number; the free oscillator Hamiltonian commutes
    with number and therefore does not change <n>.
    """
    try:
        import qutip as qt
    except ImportError as exc:
        raise RuntimeError(
            "QuTiP is required for EXP-006. Install project dependencies first."
        ) from exc

    if trap_frequency_hz <= 0 or not math.isfinite(trap_frequency_hz):
        raise ValueError("trap_frequency_hz must be finite and positive")
    if duration_s <= 0 or not math.isfinite(duration_s):
        raise ValueError("duration_s must be finite and positive")
    if not isinstance(n_time_points, int) or n_time_points < 2:
        raise ValueError("n_time_points must be an integer >= 2")
    if not isinstance(cutoff, int) or cutoff < 5:
        raise ValueError("cutoff must be an integer >= 5")

    times = np.linspace(0.0, duration_s, n_time_points)
    a = qt.destroy(cutoff)
    number = a.dag() * a
    rho0 = qt.thermal_dm(cutoff, nbar_initial)

    collapse_ops = []
    gamma = 0.0
    if initial_heating_rate_s > 0:
        if bath_nbar <= nbar_initial:
            raise ValueError("bath_nbar must exceed nbar_initial")
        gamma = initial_heating_rate_s / (bath_nbar - nbar_initial)
        collapse_ops = [
            math.sqrt(gamma * (bath_nbar + 1.0)) * a,
            math.sqrt(gamma * bath_nbar) * a.dag(),
        ]

    # Interaction picture with respect to H0 = hbar*omega*a†a.
    hamiltonian = 0.0 * number
    result = qt.mesolve(
        hamiltonian, rho0, times, c_ops=collapse_ops,
        e_ops=[number],
        options={"store_states": False},
    )
    numeric_nbar = np.asarray(result.expect[0], dtype=float)
    analytic_nbar = thermal_bath_expected_nbar(
        times, nbar_initial, initial_heating_rate_s, bath_nbar
    )
    return {
        "times_s": times,
        "numeric_nbar": numeric_nbar,
        "analytic_nbar": analytic_nbar,
        "gamma_s_inv": gamma,
        "trap_frequency_hz": trap_frequency_hz,
        "initial_nbar": nbar_initial,
        "initial_heating_rate_s": initial_heating_rate_s,
        "bath_nbar": bath_nbar,
        "cutoff": cutoff,
    }


def calculate_summary() -> dict:
    mass = ion_mass_kg()
    wavelength = single_photon_wavelength_m()
    k = 2.0 * math.pi / wavelength
    frequency_rows = []
    for freq in TRAP_FREQUENCIES_HZ:
        z0 = zero_point_length_m(freq)
        for angle in MODE_ANGLES_DEG:
            eta = lamb_dicke_parameter(freq, wavelength, angle)
            for nbar in INITIAL_PHONON_OCCUPATIONS:
                ld_value = ld_rms_parameter(eta, nbar)
                frequency_rows.append({
                    "trap_frequency_Hz": freq,
                    "mode_angle_deg": angle,
                    "initial_mean_phonon_number": nbar,
                    "zero_point_length_m": z0,
                    "lamb_dicke_eta": eta,
                    "ld_rms_parameter": ld_value,
                    "small_excursion_indicator_below_0p1": ld_value < 0.1,
                    "status": "sensitivity_scenario_not_device_measurement",
                })

    sidebands = []
    eta_ref = lamb_dicke_parameter(
        REFERENCE_TRAP_FREQUENCY_HZ,
        wavelength,
        REFERENCE_MODE_ANGLE_DEG,
    )
    for n in (0, 1, 5, 20):
        ratios = sideband_coupling_ratios_ld(eta_ref, n)
        sidebands.append({
            "Fock_n": n,
            "eta": eta_ref,
            **ratios,
            "status": "first_order_Lamb_Dicke_approximation",
        })

    return {
        "experiment": "EXP-006",
        "system": "single 229Th3+ ion, one harmonic motional mode",
        "ion_mass": {
            "neutral_atomic_mass_u": TH229_NEUTRAL_ATOMIC_MASS_U,
            "charge_state": ION_CHARGE_STATE,
            "approx_ion_mass_kg": mass,
            "approx_ion_mass_u": mass / U_KG,
            "method": "neutral atomic mass minus three electron masses",
            "limitation": "small ionization binding-energy/c^2 correction neglected",
        },
        "nuclear_transition_reference": {
            "energy_eV": NUCLEAR_TRANSITION_ENERGY_EV,
            "single_photon_equivalent_wavelength_nm": wavelength * 1e9,
            "single_photon_wavevector_m_inv": k,
            "important_scope": "single-photon-equivalent baseline only; not the geometry-dependent effective wavevector of a two-photon drive",
        },
        "equations": {
            "harmonic_oscillator": "H = hbar*omega*(a†a + 1/2)",
            "zero_point_length": "x_zpf = sqrt(hbar/(2*m*omega))",
            "lamb_dicke": "eta = |Delta_k dot e_mode|*sqrt(hbar/(2*m*omega))*mode_participation",
            "ld_condition": "eta*sqrt(2*nbar+1) << 1",
            "mean_energy": "E = hbar*omega*(nbar+1/2)",
            "red_sideband_ratio": "Omega_red/Omega_carrier ~ eta*sqrt(n)",
            "blue_sideband_ratio": "Omega_blue/Omega_carrier ~ eta*sqrt(n+1)",
            "thermal_bath_heating": "nbar(t)=n_bath+(nbar0-n_bath)*exp(-gamma*t)",
        },
        "sweep_assumptions": {
            "trap_frequencies_Hz": list(TRAP_FREQUENCIES_HZ),
            "mode_angles_deg": list(MODE_ANGLES_DEG),
            "initial_phonon_occupations": list(INITIAL_PHONON_OCCUPATIONS),
            "initial_heating_rates_phonons_per_s": list(HEATING_RATE_CASES_S),
            "reference_trap_frequency_Hz": REFERENCE_TRAP_FREQUENCY_HZ,
            "reference_mode_angle_deg": REFERENCE_MODE_ANGLE_DEG,
            "thermal_bath_nbar": THERMAL_BATH_NBAR,
            "status": "analyst-selected sensitivity parameters, not measured Th-229 trap data",
        },
        "eta_sweep": frequency_rows,
        "sideband_examples": sidebands,
        "heating_model": {
            "description": "QuTiP thermal-reservoir Lindblad model, initialized from a thermal motional state",
            "collapse_operators": [
                "sqrt(gamma*(n_bath+1))*a",
                "sqrt(gamma*n_bath)*a†",
            ],
            "gamma_choice": "initial_heating_rate/(n_bath-nbar_initial)",
            "warning": "phenomenological thermal-bath approximation; not a measured anomalous-heating spectrum",
        },
        "limitations": [
            "Trap frequencies, phonon occupations, mode angles, and heating rates are sensitivity assumptions.",
            "The 148.382 nm wavevector is a single-photon-equivalent baseline. A two-photon excitation scheme requires its own vector geometry and effective wavevector.",
            "Only one ion and one motional mode are modelled; QCCD chains require coupled normal modes and mode participation factors.",
            "No electrode geometry, rf micromotion, excess micromotion, anomalous electric-field noise spectrum, or time-dependent transport waveform is included.",
            "This is not a QCCD shuttling-fidelity or gate-fidelity result.",
        ],
    }


def main() -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    out = Path("results/EXP-006")
    out.mkdir(parents=True, exist_ok=True)
    summary = calculate_summary()
    (out / "motional_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )

    with (out / "lamb_dicke_sweep.csv").open("w", newline="", encoding="utf-8") as f:
        rows = summary["eta_sweep"]
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)

    freq_mhz = np.array(TRAP_FREQUENCIES_HZ, dtype=float) / 1e6
    eta_axis = [
        lamb_dicke_parameter(f, mode_angle_deg=0.0)
        for f in TRAP_FREQUENCIES_HZ
    ]
    fig, ax = plt.subplots(figsize=(8, 5))
    ax.plot(freq_mhz, eta_axis, marker="o")
    ax.set_xlabel("Trap secular frequency (MHz)")
    ax.set_ylabel("Lamb–Dicke parameter η")
    ax.set_title("EXP-006: 229Th3+ single-photon baseline η vs trap frequency")
    ax.grid(True, alpha=0.25)
    fig.tight_layout()
    fig.savefig(out / "lamb_dicke_vs_frequency.png", dpi=160)
    plt.close(fig)

    heating_rows = []
    fig, ax = plt.subplots(figsize=(8, 5))
    for rate in HEATING_RATE_CASES_S:
        sim = simulate_heating_qutip(
            trap_frequency_hz=REFERENCE_TRAP_FREQUENCY_HZ,
            nbar_initial=REFERENCE_INITIAL_NBAR,
            initial_heating_rate_s=rate,
        )
        ax.plot(sim["times_s"], sim["numeric_nbar"], label=f"{rate:g} quanta/s initial slope")
        for t, n_num, n_ref in zip(
            sim["times_s"], sim["numeric_nbar"], sim["analytic_nbar"]
        ):
            heating_rows.append({
                "trap_frequency_Hz": REFERENCE_TRAP_FREQUENCY_HZ,
                "initial_nbar": REFERENCE_INITIAL_NBAR,
                "initial_heating_rate_phonons_per_s": rate,
                "time_s": float(t),
                "numeric_mean_nbar": float(n_num),
                "analytic_mean_nbar": float(n_ref),
                "bath_nbar": THERMAL_BATH_NBAR,
                "gamma_s_inv": sim["gamma_s_inv"],
            })
    ax.set_xlabel("Elapsed time (s)")
    ax.set_ylabel("Mean phonon number")
    ax.set_title("EXP-006: illustrative motional heating sensitivity")
    ax.grid(True, alpha=0.25)
    ax.legend()
    fig.tight_layout()
    fig.savefig(out / "motional_heating.png", dpi=160)
    plt.close(fig)

    with (out / "heating_dynamics.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(heating_rows[0].keys()))
        writer.writeheader()
        writer.writerows(heating_rows)

    mass = ion_mass_kg()
    wavelength_nm = single_photon_wavelength_m() * 1e9
    print("EXP-006: 229Th3+ single-ion motional dynamics")
    print("Model: one harmonic mode; QuTiP thermal-bath heating simulation")
    print(f"Approximate 229Th3+ mass: {mass:.9e} kg")
    print(f"Single-photon-equivalent nuclear wavelength: {wavelength_nm:.6f} nm")
    print("\nLamb-Dicke parameter at 0-degree mode angle and nbar=0:")
    for f in TRAP_FREQUENCIES_HZ:
        eta = lamb_dicke_parameter(f, mode_angle_deg=0.0)
        x0 = zero_point_length_m(f)
        print(f"trap={f/1e6:.3f} MHz: x_zpf={x0*1e9:.4f} nm; eta={eta:.6f}")
    print("\nHeating simulation at 1 MHz, starting from nbar=0:")
    for rate in HEATING_RATE_CASES_S:
        sim = simulate_heating_qutip(initial_heating_rate_s=rate)
        print(
            f"initial heating slope={rate:.1f} quanta/s: "
            f"nbar(1 s)={sim['numeric_nbar'][-1]:.6f}; "
            f"analytic={sim['analytic_nbar'][-1]:.6f}"
        )

    print("\nSaved results/EXP-006/motional_summary.json")
    print("Saved results/EXP-006/lamb_dicke_sweep.csv")
    print("Saved results/EXP-006/lamb_dicke_vs_frequency.png")
    print("Saved results/EXP-006/heating_dynamics.csv")
    print("Saved results/EXP-006/motional_heating.png")
    print("\nWARNING: trap and heating parameters are sensitivity assumptions, not measured device data.")


if __name__ == "__main__":
    main()
