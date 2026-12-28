"""EXP-010: Hyperfine-resolved two-photon resonance and laser calibration.

Data source:
Yu, Li & She, Chinese Physics B 35, 023701 (2026),
DOI 10.1088/1674-1056/ae0016.

This is a transparent frequency-budget model based on the paper's
tabulated predicted hyperfine transition frequencies. The values are
predictions with large uncertainties, not experimentally calibrated
229Th3+ laser setpoints.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

SPEED_OF_LIGHT_M_S = 299_792_458.0

# Central nuclear transition frequency for 229Th3+ in 7s_1/2,
# as reported in the 2026 frequency-prediction paper.
NUCLEAR_CENTER_GHZ = 2_020_408.351
NUCLEAR_CENTER_UNCERTAINTY_GHZ = 0.120

# Predicted magnetic-dipole hyperfine constants for 7s_1/2.
# Ground-state constant is MBPT-derived; isomer constant is predicted
# using the nuclear magnetic-moment ratio. Units: MHz.
GROUND_7S_A_MHZ = 6_111.0
GROUND_7S_A_UNCERTAINTY_MHZ = 878.0
ISOMER_7S_A_MHZ = -10_349.0
ISOMER_7S_A_UNCERTAINTY_MHZ = 1_308.0

# Tables VI and VII of Yu, Li & She (2026).
# Frequency units are GHz. Each source-table frequency has +/-12 GHz
# uncertainty, dominated by the underlying 232Th3+ spectroscopy.
LINE_FREQUENCY_UNCERTAINTY_GHZ = 12.0

# First leg: 229gTh3+(7s_1/2, F_i) -> 229gTh3+(7p_1/2, F_p).
FIRST_LEG_GHZ = {
    (2, 2): 1_112_510.0,
    (2, 3): 1_112_514.0,
    (3, 2): 1_112_492.0,
    (3, 3): 1_112_496.0,
}

# Second leg: 229gTh3+(7p_1/2, F_p) -> 229mTh3+(7s_1/2, F_f).
SECOND_LEG_GHZ = {
    (2, 1): 907_922.1,
    (2, 2): 907_901.4,
    (3, 2): 907_897.1,
}

# Recommended magnetic sublevel pathway from Table VIII / conclusion.
RECOMMENDED_PATHWAY = {
    "initial_F": 3,
    "initial_MF": 2,
    "intermediate_F": 3,
    "intermediate_MF": 3,
    "final_F": 2,
    "final_MF": 2,
    "laser_intensity_ratio_330_to_269": 5.76e10,
    "laser_intensity_ratio_relative_uncertainty": 0.166e10,
}


@dataclass(frozen=True)
class PathwayResult:
    initial_F: int
    intermediate_F: int
    final_F: int
    laser_1_frequency_ghz: float
    laser_2_frequency_ghz: float
    two_photon_sum_ghz: float
    hyperfine_target_ghz: float
    residual_ghz: float
    laser_1_wavelength_nm: float
    laser_2_wavelength_nm: float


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


def frequency_ghz_to_wavelength_nm(frequency_ghz: float) -> float:
    """Convert ordinary optical frequency in GHz to vacuum wavelength in nm."""
    frequency_ghz = _positive_finite("Frequency", frequency_ghz)
    return SPEED_OF_LIGHT_M_S / frequency_ghz


def wavelength_nm_to_frequency_ghz(wavelength_nm: float) -> float:
    """Convert vacuum wavelength in nm to ordinary frequency in GHz."""
    wavelength_nm = _positive_finite("Wavelength", wavelength_nm)
    return SPEED_OF_LIGHT_M_S / wavelength_nm


def hyperfine_shift_ghz(
    F: int,
    nuclear_spin: float,
    electronic_J: float,
    magnetic_dipole_A_MHz: float,
) -> float:
    """Magnetic-dipole hyperfine shift W_F = A*K/2 for a J=1/2 level.

    The present 7s_1/2 levels have J=1/2, so the electric-quadrupole
    term vanishes. A is supplied in MHz; the result is in GHz.
    """
    I = _positive_finite("Nuclear spin", nuclear_spin)
    J = _positive_finite("Electronic J", electronic_J)
    A_mhz = _finite("Hyperfine A", magnetic_dipole_A_MHz)
    if abs(2.0 * J - 1.0) > 1e-12:
        raise ValueError("This EXP-010 hyperfine model is restricted to J=1/2.")
    if isinstance(F, bool) or int(F) != F:
        raise ValueError("F must be an integer.")
    F = int(F)
    f_min = abs(I - J)
    f_max = I + J
    if F < f_min or F > f_max:
        raise ValueError("F is outside the allowed hyperfine manifold.")
    K = F * (F + 1.0) - I * (I + 1.0) - J * (J + 1.0)
    return 0.5 * K * A_mhz / 1000.0


def hyperfine_resolved_nuclear_frequency_ghz(
    initial_F: int,
    final_F: int,
) -> float:
    """Predicted nuclear resonance between g-7s(F_i) and m-7s(F_f).

    nu_transition = nu_center + W_m(F_f) - W_g(F_i).
    """
    W_ground = hyperfine_shift_ghz(
        initial_F, 2.5, 0.5, GROUND_7S_A_MHZ
    )
    W_isomer = hyperfine_shift_ghz(
        final_F, 1.5, 0.5, ISOMER_7S_A_MHZ
    )
    return NUCLEAR_CENTER_GHZ + W_isomer - W_ground


def hyperfine_target_uncertainty_ghz(initial_F: int, final_F: int) -> float:
    """Independent-error propagation for the hyperfine-resolved target."""
    ground_factor = abs(
        0.5
        * (
            initial_F * (initial_F + 1.0)
            - 2.5 * 3.5
            - 0.5 * 1.5
        )
    ) / 1000.0
    isomer_factor = abs(
        0.5
        * (
            final_F * (final_F + 1.0)
            - 1.5 * 2.5
            - 0.5 * 1.5
        )
    ) / 1000.0
    sigma_ground = ground_factor * GROUND_7S_A_UNCERTAINTY_MHZ
    sigma_isomer = isomer_factor * ISOMER_7S_A_UNCERTAINTY_MHZ
    return math.sqrt(
        NUCLEAR_CENTER_UNCERTAINTY_GHZ**2
        + sigma_ground**2
        + sigma_isomer**2
    )


def combined_line_uncertainty_if_independent_ghz() -> float:
    """Quadrature sum of the two +/-12 GHz line uncertainties.

    Correlations between the source predictions are not reported, so this
    is only an explicitly stated independent-error illustration.
    """
    return math.sqrt(2.0) * LINE_FREQUENCY_UNCERTAINTY_GHZ


def available_pathways() -> list[PathwayResult]:
    """Return all source-tabulated pairs sharing the same intermediate F."""
    results: list[PathwayResult] = []
    for (initial_F, intermediate_F), first_frequency in FIRST_LEG_GHZ.items():
        for (second_intermediate_F, final_F), second_frequency in SECOND_LEG_GHZ.items():
            if second_intermediate_F != intermediate_F:
                continue
            target = hyperfine_resolved_nuclear_frequency_ghz(initial_F, final_F)
            total = first_frequency + second_frequency
            results.append(
                PathwayResult(
                    initial_F=initial_F,
                    intermediate_F=intermediate_F,
                    final_F=final_F,
                    laser_1_frequency_ghz=first_frequency,
                    laser_2_frequency_ghz=second_frequency,
                    two_photon_sum_ghz=total,
                    hyperfine_target_ghz=target,
                    residual_ghz=total - target,
                    laser_1_wavelength_nm=frequency_ghz_to_wavelength_nm(first_frequency),
                    laser_2_wavelength_nm=frequency_ghz_to_wavelength_nm(second_frequency),
                )
            )
    return sorted(results, key=lambda item: (item.initial_F, item.intermediate_F, item.final_F))


def get_pathway(initial_F: int, intermediate_F: int, final_F: int) -> PathwayResult:
    """Return a pathway by its F labels or raise ValueError."""
    for pathway in available_pathways():
        if (
            pathway.initial_F == initial_F
            and pathway.intermediate_F == intermediate_F
            and pathway.final_F == final_F
        ):
            return pathway
    raise ValueError("No tabulated transition pair exists for this F pathway.")


def calibrated_laser_settings(
    pathway: PathwayResult,
    one_photon_detuning_ghz: float = 10.0,
    two_photon_detuning_ghz: float = 0.0,
) -> dict[str, float]:
    """Calibrate a laser pair against the hyperfine-resolved two-photon target.

    Laser 1 is placed at a chosen offset from its tabulated first-leg line.
    Laser 2 is then calculated from the state-specific two-photon target,
    rather than simply shifted from its rounded tabulated line:

        nu1 = nu1_res + Delta_1
        nu2 = nu_2gamma_target + delta_2gamma - nu1

    This explicitly corrects the small nonzero residual between the
    tabulated optical-frequency sum and the hyperfine target. It is a
    frequency-bookkeeping model, not a laser-control system.
    """
    delta_1 = _finite("One-photon detuning", one_photon_detuning_ghz)
    delta_2 = _finite("Two-photon detuning", two_photon_detuning_ghz)
    nu1 = pathway.laser_1_frequency_ghz + delta_1
    nu2 = pathway.hyperfine_target_ghz + delta_2 - nu1
    _positive_finite("Calibrated laser 1 frequency", nu1)
    _positive_finite("Calibrated laser 2 frequency", nu2)
    return {
        "laser_1_frequency_ghz": nu1,
        "laser_2_frequency_ghz": nu2,
        "two_photon_sum_ghz": nu1 + nu2,
        "two_photon_target_ghz": pathway.hyperfine_target_ghz,
        "laser_1_wavelength_nm": frequency_ghz_to_wavelength_nm(nu1),
        "laser_2_wavelength_nm": frequency_ghz_to_wavelength_nm(nu2),
        "one_photon_detuning_ghz": delta_1,
        "two_photon_detuning_ghz": delta_2,
        "laser_2_offset_from_tabulated_ghz": nu2 - pathway.laser_2_frequency_ghz,
    }


def run() -> None:
    print("EXP-010: Hyperfine-resolved two-photon resonance and laser calibration")
    print("Source: Yu, Li & She, Chinese Physics B 35, 023701 (2026)")
    print("Predicted spectroscopy values; not experimentally calibrated setpoints.")
    print()
    print(f"Nuclear 7s center frequency: {NUCLEAR_CENTER_GHZ:,.3f} GHz")
    print(f"Nuclear-center uncertainty: +/-{NUCLEAR_CENTER_UNCERTAINTY_GHZ:.3f} GHz")
    print(
        "7s hyperfine A constants (predicted): "
        f"Ag={GROUND_7S_A_MHZ:.0f}+/-{GROUND_7S_A_UNCERTAINTY_MHZ:.0f} MHz, "
        f"Am={ISOMER_7S_A_MHZ:.0f}+/-{ISOMER_7S_A_UNCERTAINTY_MHZ:.0f} MHz"
    )
    print(
        f"Each tabulated optical line uncertainty: +/-{LINE_FREQUENCY_UNCERTAINTY_GHZ:.1f} GHz"
    )
    print(
        "Two-line sum uncertainty if independent: "
        f"+/-{combined_line_uncertainty_if_independent_ghz():.3f} GHz"
    )
    print()
    print("Matched hyperfine pathways (same intermediate F):")
    print("Fi -> Fp -> Ff | laser 1 (GHz) | laser 2 (GHz) | sum (GHz) | target (GHz) | residual (GHz)")
    for path in available_pathways():
        print(
            f"{path.initial_F:2d} -> {path.intermediate_F:2d} -> {path.final_F:2d} | "
            f"{path.laser_1_frequency_ghz:13,.1f} | "
            f"{path.laser_2_frequency_ghz:13,.1f} | "
            f"{path.two_photon_sum_ghz:11,.1f} | "
            f"{path.hyperfine_target_ghz:12,.4f} | "
            f"{path.residual_ghz:+.4f}"
        )

    recommended = get_pathway(3, 3, 2)
    settings = calibrated_laser_settings(
        recommended,
        one_photon_detuning_ghz=10.0,
        two_photon_detuning_ghz=0.0,
    )
    print()
    print("Published recommended sublevel path:")
    print("|g, 7S1/2, F=3, MF=+/-2> -> |g, 7P1/2, F=3, MF=+/-3>")
    print("-> |m, 7S1/2, F=2, MF=+/-2>")
    print("Base tabulated optical frequency pair:")
    print(
        f"Laser 1: {recommended.laser_1_frequency_ghz:,.1f} GHz "
        f"({recommended.laser_1_wavelength_nm:.6f} nm)"
    )
    print(
        f"Laser 2: {recommended.laser_2_frequency_ghz:,.1f} GHz "
        f"({recommended.laser_2_wavelength_nm:.6f} nm)"
    )
    print()
    print("Illustrative 10 GHz one-photon offset, calibrated to the hyperfine target:")
    print(
        f"Laser 1: {settings['laser_1_frequency_ghz']:,.4f} GHz "
        f"({settings['laser_1_wavelength_nm']:.6f} nm)"
    )
    print(
        f"Laser 2: {settings['laser_2_frequency_ghz']:,.4f} GHz "
        f"({settings['laser_2_wavelength_nm']:.6f} nm)"
    )
    print(
        "Laser 2 offset from its tabulated line: "
        f"{settings['laser_2_offset_from_tabulated_ghz']:+.4f} GHz"
    )
    print(f"Calibrated two-photon sum: {settings['two_photon_sum_ghz']:,.4f} GHz")
    print(f"Hyperfine target: {settings['two_photon_target_ghz']:,.4f} GHz")
    print()
    print(
        "Calibration caution: +/-12 GHz predicted line uncertainties are "
        "comparable to a 10 GHz one-photon offset. Experimental spectroscopy "
        "is required to locate the actual line centers."
    )


if __name__ == "__main__":
    run()
