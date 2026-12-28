"""EXP-011: Electron-bridge Rabi-frequency matching.

Uses the hyperfine-state intensity-ratio predictions in Table VIII of:
S.-C. Yu, C.-B. Li, and L. She, Chinese Physics B 35, 023701 (2026),
DOI 10.1088/1674-1056/ae0016.

The module calculates dimensionless matching conditions and relative
Rabi-frequency balance. It does not prescribe actual laser powers.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

# Table VIII: I_330 / I_269.
# Parenthetical uncertainties follow the paper's notation:
# 2.88(83) means 2.88 +/- 0.83, etc.
@dataclass(frozen=True)
class RabiMatch:
    F: int
    abs_MF: int
    intensity_ratio_330_to_269: float
    uncertainty_330_to_269: float


MATCH_DATA = {
    (2, 2): RabiMatch(2, 2, 2.88e11, 0.83e11),
    (3, 3): RabiMatch(3, 3, 1.73e11, 0.50e11),
    (3, 2): RabiMatch(3, 2, 5.76e10, 1.66e10),
}

# Hyperfine-resolved EB matrix element for the recommended 3, +/-3 -> 2, +/-2
# transition, in atomic units, as given in the 2026 paper.
EB_MATRIX_ELEMENT_AU = 2.39e-6
EB_MATRIX_ELEMENT_UNCERTAINTY_AU = 0.34e-6

# Reduced ordinary 7s_1/2 -> 7p_1/2 E1 matrix element, in atomic units.
ORDINARY_E1_REDUCED_MATRIX_ELEMENT_AU = 2.4375

# Literature comparison cited by the 2026 paper. This is a reported
# model maximum under its assumptions, not an output of this module.
PUBLISHED_MAX_EXCITATION_EFFICIENCY = 0.279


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


def get_rabi_match(F: int, MF: int) -> RabiMatch:
    """Look up the published matching ratio for an F, +/-|MF| pair."""
    if isinstance(F, bool) or int(F) != F:
        raise ValueError("F must be an integer.")
    if isinstance(MF, bool) or int(MF) != MF:
        raise ValueError("MF must be an integer.")
    key = (int(F), abs(int(MF)))
    try:
        return MATCH_DATA[key]
    except KeyError as exc:
        raise ValueError("No Table VIII intensity ratio exists for this F, MF pair.") from exc


def required_330_intensity(
    intensity_269: float,
    F: int,
    MF: int,
) -> float:
    """Return the relative 330-nm intensity matching the 269-nm Rabi rate.

    The input intensity is an arbitrary positive normalized intensity unit.
    The output uses the same units. This is a ratio-based calculation,
    not a practical laser-power recommendation.
    """
    i269 = _positive_finite("269-nm intensity", intensity_269)
    match = get_rabi_match(F, MF)
    return i269 * match.intensity_ratio_330_to_269


def relative_rabi_frequency(
    actual_intensity_ratio_330_to_269: float,
    F: int,
    MF: int,
) -> float:
    """Calculate Omega_330 / Omega_269 relative to the equal-Rabi condition.

    Under the paper's Gaussian-beam relation Omega proportional to
    sqrt(intensity) times the transition matrix element, the ratio is

        Omega_330/Omega_269 = sqrt(actual_intensity_ratio / match_ratio).
    """
    actual_ratio = _positive_finite(
        "Actual I330/I269 ratio", actual_intensity_ratio_330_to_269
    )
    match = get_rabi_match(F, MF)
    return math.sqrt(actual_ratio / match.intensity_ratio_330_to_269)


def relative_rabi_frequency_uncertainty(
    actual_intensity_ratio_330_to_269: float,
    F: int,
    MF: int,
) -> float:
    """Propagate the Table VIII matching-ratio uncertainty to relative Omega.

    First-order propagation assumes the selected actual intensity ratio is
    exact and the Table VIII ratio uncertainty is the only uncertainty.
    """
    q = relative_rabi_frequency(actual_intensity_ratio_330_to_269, F, MF)
    match = get_rabi_match(F, MF)
    return 0.5 * q * (
        match.uncertainty_330_to_269 / match.intensity_ratio_330_to_269
    )


def matching_ratio_relative_uncertainty(F: int, MF: int) -> float:
    """Return fractional one-sigma uncertainty of the Table VIII ratio."""
    match = get_rabi_match(F, MF)
    return match.uncertainty_330_to_269 / match.intensity_ratio_330_to_269


def effective_matrix_element_ratio_from_matching(F: int, MF: int) -> float:
    """Infer |D_EB/D_269| from the equal-Rabi intensity ratio.

    This is an effective ratio implied by the paper's matching condition,
    not a new independent atomic-structure calculation.
    """
    match = get_rabi_match(F, MF)
    return 1.0 / math.sqrt(match.intensity_ratio_330_to_269)


def run() -> None:
    print("EXP-011: Electron-bridge Rabi-frequency matching")
    print("Source: Yu, Li & She, Chinese Physics B 35, 023701 (2026), Table VIII")
    print("Relative-intensity model; not an experimental laser-power prescription.")
    print()
    print("Equal-Rabi matching ratios, I330/I269:")
    print("Initial hyperfine state | I330/I269 | relative uncertainty")
    for key in ((2, 2), (3, 3), (3, 2)):
        match = MATCH_DATA[key]
        rel_unc = 100.0 * matching_ratio_relative_uncertainty(match.F, match.abs_MF)
        print(
            f"F={match.F}, |MF|={match.abs_MF:1d}              | "
            f"{match.intensity_ratio_330_to_269:.3e} | {rel_unc:.2f}%"
        )

    recommended = get_rabi_match(3, 2)
    print()
    print("Recommended pathway:")
    print("|g, 7S1/2, F=3, MF=+/-2> -> |g, 7P1/2, F=3, MF=+/-3>")
    print("-> |m, 7S1/2, F=2, MF=+/-2>")
    print(
        "Required equal-Rabi intensity ratio: "
        f"I330/I269 = {recommended.intensity_ratio_330_to_269:.3e} "
        f"+/- {recommended.uncertainty_330_to_269:.2e}"
    )
    print(
        "Effective |D_EB/D_269| implied by matching: "
        f"{effective_matrix_element_ratio_from_matching(3, 2):.6e}"
    )
    print(
        "Reported EB matrix element: "
        f"{EB_MATRIX_ELEMENT_AU:.2e} +/- {EB_MATRIX_ELEMENT_UNCERTAINTY_AU:.2e} a.u."
    )
    print(
        "Ordinary 7s-7p reduced E1 matrix element: "
        f"{ORDINARY_E1_REDUCED_MATRIX_ELEMENT_AU:.4f} a.u."
    )
    print(
        "Published maximum excitation-efficiency benchmark: "
        f"{100 * PUBLISHED_MAX_EXCITATION_EFFICIENCY:.1f}%"
    )
    print("This benchmark is cited from prior modelling; it is not computed here.")
    print()
    print("Relative Omega330/Omega269 for selected fractions of matching intensity:")
    print("Actual I330/I269 as fraction of match | Relative Rabi frequency")
    for fraction in (0.01, 0.1, 1.0, 10.0, 100.0):
        q = relative_rabi_frequency(
            fraction * recommended.intensity_ratio_330_to_269, 3, 2
        )
        print(f"{fraction:35.2f} | {q:.6f}")
    print()
    print("Interpretation: q=1 means equal Rabi frequencies; q<1 means the")
    print("330-nm EB drive is weaker, and q>1 means it is stronger.")
    print("All quantities are theoretical relative comparisons.")


if __name__ == "__main__":
    run()
