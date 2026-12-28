"""EXP-013: Full three-level electron-bridge dynamics (no-jump model).

Coherent states:
    |g> = |229gTh3+, 7S1/2>
    |e> = |229gTh3+, 7P1/2>
    |m> = |229mTh3+, 7S1/2>

Two laser fields couple g<->e and e<->m. The intermediate state is
explicitly retained. Dissipation is represented through a non-Hermitian
no-emission Hamiltonian and cumulative event/leakage probabilities.

This is a reduced theoretical model, not a full branching-resolved atomic
master equation or an experimental demonstration.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

# Literature benchmarks for the proposed 270 nm + 330 nm scheme.
ONE_PHOTON_DETUNING_HZ = 10.0e9
PI_PULSE_DURATION_S = 4.0e-3
ELECTRONIC_7S_LIFETIME_S = 0.60
PUBLISHED_SPONTANEOUS_EMISSION_BENCHMARK = 0.02

# Approximate 7P1/2 lifetime scale stated in the 2023 229Th3+ EB proposal.
# This is an order-of-magnitude model input, not a precision measurement
# of the total decay rate for the selected hyperfine component.
INTERMEDIATE_LIFETIME_NOMINAL_S = 1.0e-9
INTERMEDIATE_DECAY_RATE_NOMINAL_S = 1.0 / INTERMEDIATE_LIFETIME_NOMINAL_S

# Lower-rate sensitivity case. This is a comparison scenario, not an
# assertion that this is the complete 7P1/2 total decay rate.
INTERMEDIATE_DECAY_RATE_LOW_S = 3.0e8


@dataclass(frozen=True)
class DriveParameters:
    effective_rabi_rad_s: float
    omega_269_rad_s: float
    omega_330_rad_s: float
    one_photon_detuning_rad_s: float
    two_photon_detuning_rad_s: float


def _finite(name: str, value: float) -> float:
    value = float(value)
    if not math.isfinite(value):
        raise ValueError(f"{name} must be finite.")
    return value


def _positive_finite(name: str, value: float) -> float:
    value = _finite(name, value)
    if value <= 0.0:
        raise ValueError(f"{name} must be positive and finite.")
    return value


def effective_rabi_angular_frequency(pi_pulse_duration_s: float) -> float:
    """Effective two-photon angular Rabi frequency for a resonant pi pulse."""
    duration = _positive_finite("Pi-pulse duration", pi_pulse_duration_s)
    return math.pi / duration


def single_photon_rabi_for_effective_drive(
    effective_rabi_rad_s: float,
    one_photon_detuning_hz: float,
) -> float:
    """Infer equal single-photon Rabi frequencies from far-detuned coupling.

    With both one-photon Rabi frequencies equal to Omega and angular
    one-photon detuning Delta, adiabatic elimination gives

        Omega_eff ~= Omega_269 * Omega_330 / (2 Delta)
                   = Omega**2 / (2 Delta).

    Therefore Omega = sqrt(2 |Delta| Omega_eff). This sets a benchmark
    drive scale; it is not an independent dipole-matrix calculation.
    """
    omega_eff = _positive_finite("Effective Rabi frequency", effective_rabi_rad_s)
    detuning_hz = abs(_finite("One-photon detuning", one_photon_detuning_hz))
    if detuning_hz == 0.0:
        raise ValueError("One-photon detuning must be nonzero.")
    delta_rad_s = 2.0 * math.pi * detuning_hz
    return math.sqrt(2.0 * delta_rad_s * omega_eff)


def make_drive_parameters(
    pi_pulse_duration_s: float = PI_PULSE_DURATION_S,
    one_photon_detuning_hz: float = ONE_PHOTON_DETUNING_HZ,
    two_photon_detuning_hz: float = 0.0,
) -> DriveParameters:
    """Build equal-Rabi two-colour drive parameters from benchmark settings."""
    duration = _positive_finite("Pi-pulse duration", pi_pulse_duration_s)
    detuning_hz = _finite("One-photon detuning", one_photon_detuning_hz)
    if detuning_hz == 0.0:
        raise ValueError("One-photon detuning must be nonzero.")
    two_detuning_hz = _finite("Two-photon detuning", two_photon_detuning_hz)

    omega_eff = effective_rabi_angular_frequency(duration)
    omega_single = single_photon_rabi_for_effective_drive(
        omega_eff, detuning_hz
    )
    return DriveParameters(
        effective_rabi_rad_s=omega_eff,
        omega_269_rad_s=omega_single,
        omega_330_rad_s=omega_single,
        one_photon_detuning_rad_s=2.0 * math.pi * detuning_hz,
        two_photon_detuning_rad_s=2.0 * math.pi * two_detuning_hz,
    )


def adiabatic_intermediate_population_estimate(
    omega_269_rad_s: float,
    one_photon_detuning_hz: float,
) -> float:
    """Small virtual population estimate for the intermediate state.

    For a weakly driven far-detuned two-level leg,
    P_e ~= (Omega_269 / (2 Delta))**2.
    """
    omega = _positive_finite("269-nm Rabi frequency", omega_269_rad_s)
    detuning_hz = abs(_finite("One-photon detuning", one_photon_detuning_hz))
    if detuning_hz == 0.0:
        raise ValueError("One-photon detuning must be nonzero.")
    delta = 2.0 * math.pi * detuning_hz
    return (omega / (2.0 * delta)) ** 2


def spontaneous_event_probability_from_average_population(
    average_intermediate_population: float,
    intermediate_decay_rate_s: float,
    pulse_duration_s: float,
) -> float:
    """Constant-average-population estimate: 1-exp(-Gamma * P_e * t)."""
    p_e = _finite("Average intermediate population", average_intermediate_population)
    gamma = _finite("Intermediate decay rate", intermediate_decay_rate_s)
    duration = _finite("Pulse duration", pulse_duration_s)
    if not 0.0 <= p_e <= 1.0:
        raise ValueError("Average intermediate population must be in [0, 1].")
    if gamma < 0.0:
        raise ValueError("Intermediate decay rate cannot be negative.")
    if duration < 0.0:
        raise ValueError("Pulse duration cannot be negative.")
    return -math.expm1(-gamma * p_e * duration)


def build_rotating_frame_hamiltonian(
    omega_269_rad_s: float,
    omega_330_rad_s: float,
    one_photon_detuning_hz: float,
    two_photon_detuning_hz: float = 0.0,
) -> np.ndarray:
    """Return the 3x3 coherent Hamiltonian divided by hbar.

    Basis order is |g>, |e>, |m>. The rotating-frame convention is

       H/hbar = [[ 0,       Omega269/2,             0],
                 [Omega269/2, -Delta,       Omega330/2],
                 [ 0,       Omega330/2,       -delta ]],

    with Delta=2*pi*one_photon_detuning and
    delta=2*pi*two_photon_detuning. All entries have units rad/s.
    """
    omega_1 = _positive_finite("269-nm Rabi frequency", omega_269_rad_s)
    omega_2 = _positive_finite("330-nm Rabi frequency", omega_330_rad_s)
    detuning_1 = _finite("One-photon detuning", one_photon_detuning_hz)
    detuning_2 = _finite("Two-photon detuning", two_photon_detuning_hz)
    if detuning_1 == 0.0:
        raise ValueError("One-photon detuning must be nonzero.")

    Delta = 2.0 * math.pi * detuning_1
    delta = 2.0 * math.pi * detuning_2
    return np.array(
        [
            [0.0, omega_1 / 2.0, 0.0],
            [omega_1 / 2.0, -Delta, omega_2 / 2.0],
            [0.0, omega_2 / 2.0, -delta],
        ],
        dtype=complex,
    )


def _integral_exp(rate: complex, duration: float) -> complex:
    """Stable integral of exp(rate*t) from zero to duration."""
    z = rate * duration
    if abs(z) < 1.0e-9:
        return duration
    return np.expm1(z) / rate


def _component_population_integral(
    component_index: int,
    duration: float,
    eigenvalues: np.ndarray,
    eigenvectors: np.ndarray,
    initial_coefficients: np.ndarray,
) -> float:
    """Exact integral of one no-jump state population for constant H."""
    amplitudes = eigenvectors[component_index, :] * initial_coefficients
    total = 0.0j
    for j in range(3):
        for k in range(3):
            rate = eigenvalues[j] + np.conjugate(eigenvalues[k])
            total += (
                amplitudes[j]
                * np.conjugate(amplitudes[k])
                * _integral_exp(rate, duration)
            )
    return max(0.0, float(total.real))


def simulate_three_level_no_jump(
    pi_pulse_duration_s: float = PI_PULSE_DURATION_S,
    one_photon_detuning_hz: float = ONE_PHOTON_DETUNING_HZ,
    two_photon_detuning_hz: float = 0.0,
    intermediate_decay_rate_s: float = INTERMEDIATE_DECAY_RATE_NOMINAL_S,
    electronic_7s_decay_rate_s: float = 1.0 / ELECTRONIC_7S_LIFETIME_S,
    points: int = 301,
) -> dict[str, np.ndarray | float]:
    """Simulate the three-state ladder with first-event loss channels.

    The coherent Hilbert space is three-dimensional. A non-Hermitian
    no-jump Hamiltonian accounts for:
      * intermediate spontaneous-emission events at Gamma_P;
      * leakage from both 7S logical states at gamma_7S.

    The cumulative probabilities of these first events are integrated
    analytically from the eigendecomposition. An emitted photon is treated
    as leaving the coherent three-state trajectory (absorbing-event
    approximation); post-emission re-excitation and detailed branching
    fractions are not included.

    Returned g/e/m populations are unnormalized no-jump populations.
    The two cumulative event probabilities plus these populations sum to 1.
    """
    duration = _positive_finite("Pi-pulse duration", pi_pulse_duration_s)
    gamma_p = _finite("Intermediate decay rate", intermediate_decay_rate_s)
    gamma_s = _finite("7S electronic decay rate", electronic_7s_decay_rate_s)
    if gamma_p < 0.0 or gamma_s < 0.0:
        raise ValueError("Decay rates cannot be negative.")
    if isinstance(points, bool) or int(points) != points or points < 2:
        raise ValueError("points must be an integer of at least 2.")

    drive = make_drive_parameters(
        duration, one_photon_detuning_hz, two_photon_detuning_hz
    )
    hamiltonian = build_rotating_frame_hamiltonian(
        drive.omega_269_rad_s,
        drive.omega_330_rad_s,
        one_photon_detuning_hz,
        two_photon_detuning_hz,
    )

    # No-jump amplitude generator: d|psi>/dt = A |psi>.
    # The 7P decay acts on |e>; the 7S lifetime acts on |g> and |m>.
    rates = np.array([gamma_s, gamma_p, gamma_s], dtype=float)
    generator = -1j * hamiltonian - 0.5 * np.diag(rates)

    eigenvalues, eigenvectors = np.linalg.eig(generator)
    initial_state = np.array([1.0 + 0.0j, 0.0j, 0.0j])
    initial_coefficients = np.linalg.solve(eigenvectors, initial_state)

    times = np.linspace(0.0, duration, int(points))
    populations = np.empty((3, len(times)), dtype=float)
    scattered = np.empty(len(times), dtype=float)
    electronic_leakage = np.empty(len(times), dtype=float)
    survival = np.empty(len(times), dtype=float)

    for index, time_value in enumerate(times):
        state = eigenvectors @ (
            initial_coefficients * np.exp(eigenvalues * time_value)
        )
        populations[:, index] = np.maximum(0.0, np.abs(state) ** 2)

        integral_g = _component_population_integral(
            0, time_value, eigenvalues, eigenvectors, initial_coefficients
        )
        integral_e = _component_population_integral(
            1, time_value, eigenvalues, eigenvectors, initial_coefficients
        )
        integral_m = _component_population_integral(
            2, time_value, eigenvalues, eigenvectors, initial_coefficients
        )

        scattered[index] = gamma_p * integral_e
        electronic_leakage[index] = gamma_s * (integral_g + integral_m)
        survival[index] = float(np.sum(populations[:, index]))

    return {
        "times_s": times,
        "ground_no_jump": populations[0],
        "intermediate_no_jump": populations[1],
        "isomer_no_jump": populations[2],
        "spontaneous_event_probability": np.clip(scattered, 0.0, 1.0),
        "electronic_leakage_probability": np.clip(electronic_leakage, 0.0, 1.0),
        "no_jump_survival": np.clip(survival, 0.0, 1.0),
        "average_intermediate_population": (
            _component_population_integral(
                1, duration, eigenvalues, eigenvectors, initial_coefficients
            )
            / duration
        ),
        "final_ground_no_jump": float(populations[0, -1]),
        "final_intermediate_no_jump": float(populations[1, -1]),
        "final_isomer_no_jump": float(populations[2, -1]),
        "final_spontaneous_event_probability": float(scattered[-1]),
        "final_electronic_leakage_probability": float(electronic_leakage[-1]),
        "final_no_jump_survival": float(survival[-1]),
        "drive_parameters": drive,
    }


def run() -> None:
    drive = make_drive_parameters()
    p_virtual = adiabatic_intermediate_population_estimate(
        drive.omega_269_rad_s, ONE_PHOTON_DETUNING_HZ
    )

    print("EXP-013: Three-level electron-bridge dynamics")
    print("Coherent states: |g, 7S1/2> <-> |e, 7P1/2> <-> |m, 7S1/2>")
    print("Rotating-frame three-state Hamiltonian with first-event loss channels.")
    print("Reduced theoretical model; not an experimental result.")
    print()
    print(f"One-photon detuning: {ONE_PHOTON_DETUNING_HZ / 1e9:.3f} GHz")
    print("Two-photon detuning: 0.000 Hz")
    print(f"Benchmark pi-pulse duration: {PI_PULSE_DURATION_S * 1e3:.3f} ms")
    print(f"Effective two-photon Omega: {drive.effective_rabi_rad_s:.6f} rad/s")
    print(f"269-nm single-photon Omega: {drive.omega_269_rad_s:.6e} rad/s")
    print(f"330-nm EB single-photon Omega: {drive.omega_330_rad_s:.6e} rad/s")
    print(f"Adiabatic virtual intermediate population estimate: {p_virtual:.6e}")
    print(f"7S electronic lifetime: {ELECTRONIC_7S_LIFETIME_S:.3f} s")
    print(f"Published spontaneous-emission benchmark: {100*PUBLISHED_SPONTANEOUS_EMISSION_BENCHMARK:.2f}% per pi pulse")
    print()

    for label, gamma_p in (
        ("Nominal 1 ns intermediate lifetime scale", INTERMEDIATE_DECAY_RATE_NOMINAL_S),
        ("Lower-rate sensitivity case", INTERMEDIATE_DECAY_RATE_LOW_S),
    ):
        result = simulate_three_level_no_jump(
            intermediate_decay_rate_s=gamma_p,
            points=301,
        )
        print(label)
        print(f"  Intermediate decay rate: {gamma_p:.3e} s^-1")
        print(
            "  Average intermediate no-jump population: "
            f"{result['average_intermediate_population']:.6e}"
        )
        print(
            "  Spontaneous-event probability: "
            f"{100*result['final_spontaneous_event_probability']:.4f}%"
        )
        print(
            "  7S electronic leakage probability: "
            f"{100*result['final_electronic_leakage_probability']:.4f}%"
        )
        print(
            "  Final isomer no-jump population: "
            f"{result['final_isomer_no_jump']:.6f}"
        )
        print(
            "  Total no-jump survival: "
            f"{100*result['final_no_jump_survival']:.4f}%"
        )
        print()

    nominal = simulate_three_level_no_jump()
    detuned = simulate_three_level_no_jump(two_photon_detuning_hz=50.0)
    print("Two-photon detuning comparison (nominal intermediate decay):")
    print(
        f"  Resonant final isomer no-jump population: "
        f"{nominal['final_isomer_no_jump']:.6f}"
    )
    print(
        f"  +50 Hz final isomer no-jump population: "
        f"{detuned['final_isomer_no_jump']:.6f}"
    )
    print()
    print("The no-jump g/e/m populations are unnormalized conditional populations.")
    print("Their sum plus the cumulative first-event probabilities equals one.")
    print("Decay branching and dynamics after a spontaneous photon are omitted.")


if __name__ == "__main__":
    run()
