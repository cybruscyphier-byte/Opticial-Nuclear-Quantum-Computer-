"""EXP-012: Polarization selection rules and hyperfine angular factors.

Models the angular part of the selected 269 nm + 330 nm sequence:

|g, 7S1/2, F=3, MF=+/-2>
 -> |g, 7P1/2, F=3, MF=+/-3>
 -> |m, 7S1/2, F=2, MF=+/-2>.

The first leg is ordinary E1. The EB leg is treated as an effective
rank-1 E1-like operator in F-space, following the Wigner-Eckart treatment
in the 2026 thorium paper. These are angular factors only, not complete
transition strengths; reduced matrix elements are separate inputs.
"""

from __future__ import annotations

import math
from dataclasses import dataclass


def _integer(name: str, value: int) -> int:
    if isinstance(value, bool):
        raise ValueError(f"{name} must be an integer.")
    try:
        numeric = float(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{name} must be an integer.") from exc
    if not math.isfinite(numeric) or not numeric.is_integer():
        raise ValueError(f"{name} must be an integer.")
    return int(numeric)


def _factorial(value: int) -> int:
    if value < 0:
        raise ValueError("Factorial argument cannot be negative.")
    return math.factorial(value)


def wigner_3j_integer(
    j1: int,
    j2: int,
    j3: int,
    m1: int,
    m2: int,
    m3: int,
) -> float:
    """Calculate a Wigner 3-j symbol for integer angular momenta.

    EXP-012's total hyperfine F and rank-1 photon angular momentum are
    integers. The implementation uses the Racah factorial sum and the
    standard Condon-Shortley phase convention.
    """
    j1 = _integer("j1", j1)
    j2 = _integer("j2", j2)
    j3 = _integer("j3", j3)
    m1 = _integer("m1", m1)
    m2 = _integer("m2", m2)
    m3 = _integer("m3", m3)

    if min(j1, j2, j3) < 0:
        raise ValueError("Angular momenta must be nonnegative.")

    # Selection rules: triangle condition, magnetic sum, and |m| <= j.
    if m1 + m2 + m3 != 0:
        return 0.0
    if any(abs(m) > j for j, m in ((j1, m1), (j2, m2), (j3, m3))):
        return 0.0
    if j3 < abs(j1 - j2) or j3 > j1 + j2:
        return 0.0

    triangle = (
        _factorial(j1 + j2 - j3)
        * _factorial(j1 - j2 + j3)
        * _factorial(-j1 + j2 + j3)
        / _factorial(j1 + j2 + j3 + 1)
    )
    norm_squared = (
        triangle
        * _factorial(j1 + m1)
        * _factorial(j1 - m1)
        * _factorial(j2 + m2)
        * _factorial(j2 - m2)
        * _factorial(j3 + m3)
        * _factorial(j3 - m3)
    )
    norm = math.sqrt(norm_squared)

    z_min = max(0, j2 - j3 - m1, j1 - j3 + m2)
    z_max = min(j1 + j2 - j3, j1 - m1, j2 + m2)

    total = 0.0
    for z in range(z_min, z_max + 1):
        denominator = (
            _factorial(z)
            * _factorial(j1 + j2 - j3 - z)
            * _factorial(j1 - m1 - z)
            * _factorial(j2 + m2 - z)
            * _factorial(j3 - j2 + m1 + z)
            * _factorial(j3 - j1 - m2 + z)
        )
        total += (-1) ** z / denominator

    phase = (-1) ** (j1 - j2 - m3)
    return phase * norm * total


def polarization_label(q: int) -> str:
    """Map spherical polarization index q to its conventional label.

    q=+1: sigma+, q=0: pi, q=-1: sigma-.
    """
    q = _integer("q", q)
    labels = {-1: "sigma-", 0: "pi", 1: "sigma+"}
    try:
        return labels[q]
    except KeyError as exc:
        raise ValueError("Dipole polarization index q must be -1, 0, or +1.") from exc


def angular_3j_coefficient(
    F_initial: int,
    M_initial: int,
    F_final: int,
    M_final: int,
    q: int,
) -> float:
    """Return the Wigner-3j angular coefficient for a rank-1 transition.

    The full Wigner-Eckart matrix element also contains a reduced
    hyperfine matrix element. This function returns only the 3-j factor.
    """
    Fi = _integer("F_initial", F_initial)
    Mi = _integer("M_initial", M_initial)
    Ff = _integer("F_final", F_final)
    Mf = _integer("M_final", M_final)
    q = _integer("q", q)

    if min(Fi, Ff) < 0:
        raise ValueError("F values must be nonnegative.")
    if q not in (-1, 0, 1):
        raise ValueError("Dipole polarization index q must be -1, 0, or +1.")

    return wigner_3j_integer(Ff, 1, Fi, -Mf, q, Mi)


def angular_line_strength_factor(
    F_initial: int,
    M_initial: int,
    F_final: int,
    M_final: int,
    q: int,
) -> float:
    """Return |3-j|^2, the magnetic-sublevel angular factor.

    It multiplies the squared reduced hyperfine matrix element in a
    Wigner-Eckart line strength. It is not a complete physical line strength.
    """
    coefficient = angular_3j_coefficient(
        F_initial, M_initial, F_final, M_final, q
    )
    return coefficient * coefficient


def rank1_transition_is_allowed(
    F_initial: int,
    M_initial: int,
    F_final: int,
    M_final: int,
    q: int,
) -> bool:
    """Whether a rank-1 component has a nonzero magnetic-sublevel factor."""
    return angular_line_strength_factor(
        F_initial, M_initial, F_final, M_final, q
    ) > 0.0


@dataclass(frozen=True)
class PolarizationOption:
    q: int
    polarization: str
    final_M: int
    angular_coefficient: float
    line_strength_factor: float


def allowed_polarizations(
    F_initial: int,
    M_initial: int,
    F_final: int,
) -> list[PolarizationOption]:
    """Enumerate nonzero q=-1,0,+1 components for a fixed initial M."""
    Fi = _integer("F_initial", F_initial)
    Mi = _integer("M_initial", M_initial)
    Ff = _integer("F_final", F_final)
    if min(Fi, Ff) < 0:
        raise ValueError("F values must be nonnegative.")
    options: list[PolarizationOption] = []
    for q in (-1, 0, 1):
        Mf = Mi + q
        coefficient = angular_3j_coefficient(Fi, Mi, Ff, Mf, q)
        strength = coefficient * coefficient
        if strength > 0.0:
            options.append(
                PolarizationOption(
                    q=q,
                    polarization=polarization_label(q),
                    final_M=Mf,
                    angular_coefficient=coefficient,
                    line_strength_factor=strength,
                )
            )
    return options


@dataclass(frozen=True)
class PathwayBranch:
    branch_sign: int
    initial_M: int
    intermediate_M: int
    final_M: int
    laser_269_q: int
    laser_330_q: int
    laser_269_polarization: str
    laser_330_polarization: str
    laser_269_strength_factor: float
    laser_330_strength_factor: float
    net_photon_q: int


def recommended_pathway_branch(branch_sign: int = 1) -> PathwayBranch:
    """Return the recommended positive- or negative-MF pathway branch."""
    sign = _integer("branch_sign", branch_sign)
    if sign not in (-1, 1):
        raise ValueError("branch_sign must be +1 or -1.")

    initial_M = 2 * sign
    intermediate_M = 3 * sign
    final_M = 2 * sign
    q_269 = sign
    q_330 = -sign

    strength_269 = angular_line_strength_factor(
        3, initial_M, 3, intermediate_M, q_269
    )
    strength_330 = angular_line_strength_factor(
        3, intermediate_M, 2, final_M, q_330
    )
    if strength_269 == 0.0 or strength_330 == 0.0:
        raise RuntimeError("The hard-coded recommended pathway violates a rank-1 rule.")

    return PathwayBranch(
        branch_sign=sign,
        initial_M=initial_M,
        intermediate_M=intermediate_M,
        final_M=final_M,
        laser_269_q=q_269,
        laser_330_q=q_330,
        laser_269_polarization=polarization_label(q_269),
        laser_330_polarization=polarization_label(q_330),
        laser_269_strength_factor=strength_269,
        laser_330_strength_factor=strength_330,
        net_photon_q=q_269 + q_330,
    )


def run() -> None:
    print("EXP-012: Polarization selection rules and hyperfine angular factors")
    print("Path: |g, 7S1/2, F=3> -> |g, 7P1/2, F=3> -> |m, 7S1/2, F=2>")
    print("Rank-1 angular model; EB leg treated as an effective E1-like operator.")
    print("The values below are 3-j angular factors only, not full matrix elements.")
    print()
    print("269-nm first-leg options from |g, F=3, MF=+2> to F'=3:")
    print("q | polarization | final MF | |3j|^2")
    for option in allowed_polarizations(3, 2, 3):
        print(
            f"{option.q:+d} | {option.polarization:12s} | "
            f"{option.final_M:+3d} | {option.line_strength_factor:.8f}"
        )

    print()
    print("Recommended two-laser pathway, positive-M branch:")
    plus = recommended_pathway_branch(+1)
    print(
        f"269 nm: F=3, MF={plus.initial_M:+d} -> F'=3, MF={plus.intermediate_M:+d}; "
        f"q={plus.laser_269_q:+d} ({plus.laser_269_polarization}), "
        f"|3j|^2={plus.laser_269_strength_factor:.8f}"
    )
    print(
        f"330 nm EB: F'=3, MF={plus.intermediate_M:+d} -> Fm=2, MF={plus.final_M:+d}; "
        f"q={plus.laser_330_q:+d} ({plus.laser_330_polarization}), "
        f"|3j|^2={plus.laser_330_strength_factor:.8f}"
    )
    print(f"Net absorbed-photon angular projection q_total: {plus.net_photon_q:+d}")

    print()
    print("Negative-M branch:")
    minus = recommended_pathway_branch(-1)
    print(
        f"269 nm: MF={minus.initial_M:+d} -> {minus.intermediate_M:+d}; "
        f"q={minus.laser_269_q:+d} ({minus.laser_269_polarization})"
    )
    print(
        f"330 nm EB: MF={minus.intermediate_M:+d} -> {minus.final_M:+d}; "
        f"q={minus.laser_330_q:+d} ({minus.laser_330_polarization})"
    )
    print(f"Net absorbed-photon angular projection q_total: {minus.net_photon_q:+d}")
    print()
    print("The two legs require opposite spherical polarization components")
    print("for a fixed +MF or -MF branch. Both branches have net q_total=0.")
    print("Actual laboratory polarization depends on the magnetic-field axis")
    print("and beam geometry; those vector projections are not modelled here.")


if __name__ == "__main__":
    run()
