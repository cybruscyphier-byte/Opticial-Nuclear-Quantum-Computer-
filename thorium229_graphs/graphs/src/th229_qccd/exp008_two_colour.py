"""EXP-008: Two-colour electron-bridge motional kinematics.

The default pathway models two absorbed photons, with
k_eff = k1 + k2. This is a theoretical geometry model, not a
full electron-bridge dynamics simulation or experimental result.
"""

import math

from scipy.constants import c, h, hbar

LAMBDA_1_M = 269.66e-9
LAMBDA_2_M = 329.91e-9
NUCLEAR_TRANSITION_EV = 8.355733554021
TH229_3PLUS_MASS_KG = 3.803135075e-25
EV_J = 1.602176634e-19


def photon_energy_ev(wavelength_m: float) -> float:
    """Photon energy in eV."""
    if wavelength_m <= 0:
        raise ValueError("Wavelength must be positive.")
    return h * c / wavelength_m / EV_J


def wave_number(wavelength_m: float) -> float:
    """Optical wave-number magnitude in rad/m."""
    if wavelength_m <= 0:
        raise ValueError("Wavelength must be positive.")
    return 2.0 * math.pi / wavelength_m


def effective_wavevector_magnitude(
    k1: float, k2: float, beam_angle_deg: float, pathway: str = "absorb_absorb"
) -> float:
    """Magnitude of the effective wave vector for a two-photon pathway.

    `absorb_absorb`: |k1_vector + k2_vector|
    `absorb_emit`:   |k1_vector - k2_vector|

    `beam_angle_deg` is the angle between the two beam wave vectors.
    """
    if k1 <= 0 or k2 <= 0:
        raise ValueError("Wave numbers must be positive.")
    if not 0.0 <= beam_angle_deg <= 180.0:
        raise ValueError("Beam angle must be between 0 and 180 degrees.")
    if pathway not in {"absorb_absorb", "absorb_emit"}:
        raise ValueError("pathway must be 'absorb_absorb' or 'absorb_emit'.")

    sign = 1.0 if pathway == "absorb_absorb" else -1.0
    angle = math.radians(beam_angle_deg)
    magnitude_sq = k1**2 + k2**2 + 2.0 * sign * k1 * k2 * math.cos(angle)
    return math.sqrt(max(0.0, magnitude_sq))


def zero_point_position(mass_kg: float, trap_frequency_hz: float) -> float:
    """Ground-state position spread for one harmonic motional mode."""
    if mass_kg <= 0 or trap_frequency_hz <= 0:
        raise ValueError("Mass and trap frequency must be positive.")
    omega = 2.0 * math.pi * trap_frequency_hz
    return math.sqrt(hbar / (2.0 * mass_kg * omega))


def projected_wavevector(keff: float, axis_angle_deg: float) -> float:
    """Absolute projection of k_eff onto the trap-mode axis, in rad/m."""
    if keff < 0:
        raise ValueError("Effective wave number cannot be negative.")
    if not 0.0 <= axis_angle_deg <= 180.0:
        raise ValueError("Axis angle must be between 0 and 180 degrees.")
    return abs(keff * math.cos(math.radians(axis_angle_deg)))


def lamb_dicke_parameter(keff_projection: float, x0_m: float) -> float:
    """Lamb-Dicke parameter eta = |k_eff dot axis| * x0."""
    if keff_projection < 0 or x0_m < 0:
        raise ValueError("Projection and zero-point position cannot be negative.")
    return keff_projection * x0_m


def thermal_lamb_dicke(eta: float, mean_occupation: float) -> float:
    """Thermal RMS Lamb-Dicke parameter eta*sqrt(2*nbar+1)."""
    if eta < 0 or mean_occupation < 0:
        raise ValueError("Eta and mean occupation cannot be negative.")
    return eta * math.sqrt(2.0 * mean_occupation + 1.0)


def doppler_shift_hz(keff_projection_rad_m: float, velocity_m_s: float) -> float:
    """Signed first-order Doppler shift, delta_f = k_projection*v/(2*pi)."""
    return keff_projection_rad_m * velocity_m_s / (2.0 * math.pi)


def run() -> None:
    e1 = photon_energy_ev(LAMBDA_1_M)
    e2 = photon_energy_ev(LAMBDA_2_M)
    k1 = wave_number(LAMBDA_1_M)
    k2 = wave_number(LAMBDA_2_M)

    trap_frequency_hz = 1.0e6
    x0 = zero_point_position(TH229_3PLUS_MASS_KG, trap_frequency_hz)

    print("EXP-008: Two-colour electron-bridge motional model")
    print("Pathway assumption: two absorbed photons; k_eff = k1 + k2")
    print("Theoretical geometry/kinematics model; not an experimental result.")
    print()
    print(f"Laser 1 wavelength: {LAMBDA_1_M * 1e9:.3f} nm")
    print(f"Laser 1 photon energy: {e1:.9f} eV")
    print(f"Laser 2 wavelength: {LAMBDA_2_M * 1e9:.3f} nm")
    print(f"Laser 2 photon energy: {e2:.9f} eV")
    print(f"Combined photon energy: {e1 + e2:.9f} eV")
    print(
        "Difference from EXP-001 nuclear reference: "
        f"{e1 + e2 - NUCLEAR_TRANSITION_EV:+.9f} eV"
    )
    print()
    print(f"Thorium-ion mass approximation: {TH229_3PLUS_MASS_KG:.9e} kg")
    print(f"Trap frequency: {trap_frequency_hz / 1e6:.3f} MHz")
    print(f"Zero-point position: {x0:.6e} m")
    print()
    print("Beam angle | k_eff (rad/m) | eta (mode axis aligned)")
    for angle in (0.0, 45.0, 90.0, 135.0, 180.0):
        keff = effective_wavevector_magnitude(k1, k2, angle)
        eta = lamb_dicke_parameter(keff, x0)
        print(f"{angle:9.1f} | {keff:13.6e} | {eta:.6f}")

    eta0 = lamb_dicke_parameter(
        effective_wavevector_magnitude(k1, k2, 0.0), x0
    )
    print()
    print("Thermal RMS eta for co-propagating beams, mode-axis aligned:")
    for nbar in (0.0, 0.5, 5.0, 20.0):
        print(f"nbar={nbar:5.1f}: eta_RMS={thermal_lamb_dicke(eta0, nbar):.6f}")


if __name__ == "__main__":
    run()
