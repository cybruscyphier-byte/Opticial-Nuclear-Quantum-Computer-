"""EXP-009: Off-resonant two-photon electron-bridge dynamics.

Reduced theoretical model for the proposed 229Th3+ pathway:
|g, 7S1/2> -> |g, 7P1/2> -> |m, 7S1/2>.

The far-detuned 7P1/2 state is treated as virtually populated. The
nuclear ground/isomer pair is represented by an effective two-level
Hamiltonian. This is not a full atomic-structure calculation.
"""
from __future__ import annotations

import math
import numpy as np
import qutip as qt
from scipy.constants import c, h, elementary_charge

# Rounded diagram values carried forward from EXP-008. Not exact setpoints.
LASER_1_WAVELENGTH_NM = 269.66
LASER_2_WAVELENGTH_NM = 329.91
NUCLEAR_TRANSITION_REFERENCE_EV = 8.355733554021

# Benchmarks from Zaheer et al., Phys. Rev. A 111, 012601 (2025).
ONE_PHOTON_DETUNING_HZ = 10.0e9
PI_PULSE_DURATION_S = 4.0e-3
ELECTRONIC_COHERENCE_LIMIT_S = 0.60
SPONTANEOUS_EMISSION_PROBABILITY_PER_PI_PULSE = 0.02

# Approximate lifetime scale for the 7P1/2 state (order of 1 ns).
# Used only to invert the published scattering benchmark.
INTERMEDIATE_STATE_LIFETIME_S = 1.0e-9
EV_J = elementary_charge


def _positive_finite(name: str, value: float) -> float:
    value = float(value)
    if not math.isfinite(value) or value <= 0.0:
        raise ValueError(f"{name} must be positive and finite.")
    return value


def photon_energy_ev(wavelength_nm: float) -> float:
    """Photon energy in eV for wavelength in nm."""
    wavelength_nm = _positive_finite("Wavelength", wavelength_nm)
    return h * c / (wavelength_nm * 1e-9) / EV_J


def two_photon_energy_ev(wavelength_1_nm: float, wavelength_2_nm: float) -> float:
    """Energy sum for absorption of one photon from each laser."""
    return photon_energy_ev(wavelength_1_nm) + photon_energy_ev(wavelength_2_nm)


def energy_mismatch_ev(
    wavelength_1_nm: float,
    wavelength_2_nm: float,
    reference_energy_ev: float = NUCLEAR_TRANSITION_REFERENCE_EV,
) -> float:
    """Two-photon energy sum minus the supplied nuclear reference energy."""
    reference = _positive_finite("Reference energy", reference_energy_ev)
    return two_photon_energy_ev(wavelength_1_nm, wavelength_2_nm) - reference


def energy_mismatch_hz(mismatch_ev: float) -> float:
    """Convert an energy mismatch in eV to ordinary frequency in Hz."""
    mismatch_ev = float(mismatch_ev)
    if not math.isfinite(mismatch_ev):
        raise ValueError("Energy mismatch must be finite.")
    return mismatch_ev * EV_J / h


def effective_rabi_angular_frequency(pi_pulse_duration_s: float) -> float:
    """Calibrated effective angular Rabi frequency for a resonant pi pulse."""
    duration = _positive_finite("Pi-pulse duration", pi_pulse_duration_s)
    return math.pi / duration


def ideal_excitation_probability(
    omega_eff_rad_s: float,
    two_photon_detuning_hz: float,
    duration_s: float,
) -> float:
    """Ideal two-level probability for constant drive and detuning.

    H/hbar = (Omega_eff/2) sigma_x + (delta/2) sigma_z,
    where delta = 2*pi*two_photon_detuning_hz.
    """
    omega = _positive_finite("Effective Rabi frequency", omega_eff_rad_s)
    detuning = float(two_photon_detuning_hz)
    duration = float(duration_s)
    if not math.isfinite(detuning):
        raise ValueError("Two-photon detuning must be finite.")
    if not math.isfinite(duration) or duration < 0.0:
        raise ValueError("Duration must be finite and nonnegative.")
    delta = 2.0 * math.pi * detuning
    generalized = math.hypot(omega, delta)
    return (omega / generalized) ** 2 * math.sin(0.5 * generalized * duration) ** 2


def average_virtual_population_from_scattering_benchmark(
    scattering_probability: float,
    intermediate_lifetime_s: float,
    pulse_duration_s: float,
) -> float:
    """Infer mean virtual 7P population from a scattering benchmark.

    P_sc = 1 - exp(-P_virtual * t_pulse / tau_7P). This is an inverse
    estimate from the published ~2% benchmark, not a prediction from
    transition matrix elements.
    """
    probability = float(scattering_probability)
    if not math.isfinite(probability) or not 0.0 <= probability < 1.0:
        raise ValueError("Scattering probability must be in [0, 1).")
    lifetime = _positive_finite("Intermediate lifetime", intermediate_lifetime_s)
    duration = _positive_finite("Pulse duration", pulse_duration_s)
    return -math.log1p(-probability) * lifetime / duration


def scattering_probability(
    average_virtual_population: float,
    intermediate_lifetime_s: float,
    pulse_duration_s: float,
) -> float:
    """Estimate scattering from a constant time-averaged virtual population."""
    population = float(average_virtual_population)
    if not math.isfinite(population) or not 0.0 <= population <= 1.0:
        raise ValueError("Average virtual population must be in [0, 1].")
    lifetime = _positive_finite("Intermediate lifetime", intermediate_lifetime_s)
    duration = float(pulse_duration_s)
    if not math.isfinite(duration) or duration < 0.0:
        raise ValueError("Pulse duration must be finite and nonnegative.")
    return -math.expm1(-population * duration / lifetime)


def simulate_effective_dynamics(
    pi_pulse_duration_s: float = PI_PULSE_DURATION_S,
    electronic_coherence_limit_s: float = ELECTRONIC_COHERENCE_LIMIT_S,
    two_photon_detuning_hz: float = 0.0,
    points: int = 401,
) -> dict[str, np.ndarray]:
    """QuTiP model with phenomenological 7S electronic-state leakage.

    Both logical states leak to |loss> at rate 1/T_el. With equal rates,
    the ground-isomer coherence decays at 1/T_el. This is an electronic
    limit, not a measured nuclear-qubit T1 or T2.
    """
    pulse = _positive_finite("Pi-pulse duration", pi_pulse_duration_s)
    coherence_limit = _positive_finite(
        "Electronic coherence limit", electronic_coherence_limit_s
    )
    detuning = float(two_photon_detuning_hz)
    if not math.isfinite(detuning):
        raise ValueError("Two-photon detuning must be finite.")
    if isinstance(points, bool) or int(points) != points or points < 2:
        raise ValueError("points must be an integer of at least 2.")

    omega = effective_rabi_angular_frequency(pulse)
    delta = 2.0 * math.pi * detuning

    ground = qt.basis(3, 0)
    isomer = qt.basis(3, 1)
    loss = qt.basis(3, 2)
    hamiltonian = (
        0.5 * omega * (isomer * ground.dag() + ground * isomer.dag())
        + 0.5 * delta * (isomer * isomer.dag() - ground * ground.dag())
    )
    gamma = 1.0 / coherence_limit
    collapse_ops = [
        math.sqrt(gamma) * loss * ground.dag(),
        math.sqrt(gamma) * loss * isomer.dag(),
    ]
    times = np.linspace(0.0, pulse, int(points))
    result = qt.mesolve(
        hamiltonian, ground.proj(), times, collapse_ops,
        e_ops=[ground.proj(), isomer.proj(), loss.proj()],
    )
    return {
        "times_s": times,
        "ground_population": np.asarray(result.expect[0], dtype=float),
        "isomer_population": np.asarray(result.expect[1], dtype=float),
        "loss_population": np.asarray(result.expect[2], dtype=float),
    }


def run() -> None:
    e1 = photon_energy_ev(LASER_1_WAVELENGTH_NM)
    e2 = photon_energy_ev(LASER_2_WAVELENGTH_NM)
    total = e1 + e2
    mismatch = energy_mismatch_ev(LASER_1_WAVELENGTH_NM, LASER_2_WAVELENGTH_NM)
    mismatch_hz = energy_mismatch_hz(mismatch)
    omega = effective_rabi_angular_frequency(PI_PULSE_DURATION_S)
    p_virtual = average_virtual_population_from_scattering_benchmark(
        SPONTANEOUS_EMISSION_PROBABILITY_PER_PI_PULSE,
        INTERMEDIATE_STATE_LIFETIME_S, PI_PULSE_DURATION_S,
    )
    p_sc = scattering_probability(p_virtual, INTERMEDIATE_STATE_LIFETIME_S, PI_PULSE_DURATION_S)

    print("EXP-009: Off-resonant two-photon electron-bridge dynamics")
    print("Pathway: |g, 7S1/2> -> |g, 7P1/2> -> |m, 7S1/2>")
    print("Reduced theoretical model; not an experimental result.")
    print()
    print(f"Laser 1 wavelength: {LASER_1_WAVELENGTH_NM:.3f} nm")
    print(f"Laser 1 photon energy: {e1:.9f} eV")
    print(f"Laser 2 wavelength: {LASER_2_WAVELENGTH_NM:.3f} nm")
    print(f"Laser 2 photon energy: {e2:.9f} eV")
    print(f"Nominal two-photon energy sum: {total:.9f} eV")
    print(f"EXP-001 reference energy: {NUCLEAR_TRANSITION_REFERENCE_EV:.9f} eV")
    print(f"Nominal sum-reference mismatch: {mismatch:+.9f} eV")
    print(f"Equivalent frequency mismatch: {mismatch_hz / 1e9:+.6f} GHz")
    print("Rounded diagram wavelengths are not exact laser setpoints.")
    print()
    print(f"One-photon detuning benchmark: {ONE_PHOTON_DETUNING_HZ / 1e9:.3f} GHz")
    print(f"Minimum pi-pulse benchmark: {PI_PULSE_DURATION_S * 1e3:.3f} ms")
    print(f"Calibrated effective two-photon Omega: {omega:.6f} rad/s")
    print(f"Equivalent cyclic Rabi frequency: {omega / (2.0 * math.pi):.6f} Hz")
    print(f"Electronic coherence-time limit: {ELECTRONIC_COHERENCE_LIMIT_S:.3f} s")
    print()
    print("Scattering benchmark and inverse virtual-population estimate:")
    print(f"Published scattering benchmark per pi pulse: {100 * SPONTANEOUS_EMISSION_PROBABILITY_PER_PI_PULSE:.3f}%")
    print(f"Approximate 7P1/2 lifetime scale: {INTERMEDIATE_STATE_LIFETIME_S:.3e} s")
    print(f"Inferred average virtual 7P population: {p_virtual:.6e}")
    print(f"Reconstructed scattering probability: {100 * p_sc:.3f}%")
    print("Virtual population is inferred from the benchmark, not independently predicted.")
    print()
    print("Ideal excitation probability after one 4 ms pulse:")
    print("Two-photon detuning (Hz) | P(isomer)")
    for detuning in (0.0, 25.0, 50.0, 100.0, 250.0):
        p = ideal_excitation_probability(omega, detuning, PI_PULSE_DURATION_S)
        print(f"{detuning:23.1f} | {p:.6f}")

    trajectory = simulate_effective_dynamics()
    print()
    print("QuTiP final populations with phenomenological 0.6 s electronic limit:")
    print(f"Ground: {trajectory['ground_population'][-1]:.6f}")
    print(f"Isomer: {trajectory['isomer_population'][-1]:.6f}")
    print(f"Loss:   {trajectory['loss_population'][-1]:.6f}")


if __name__ == "__main__":
    run()
