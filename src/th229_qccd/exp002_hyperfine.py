"""EXP-002: hyperfine energy shifts for the 229Th3+ 5f 2F5/2 level.

All energies are reported as MHz shifts relative to the hyperfine
center of gravity. The isomer 5f constants are ratio-transferred estimates,
not direct measurements in that electronic level.
"""
from __future__ import annotations
import csv
import json
import math
from pathlib import Path

# Nuclear spins and electronic angular momentum for 5f 2F5/2.
I_GROUND = 5.0 / 2.0
I_ISOMER = 3.0 / 2.0
J_ELECTRONIC = 5.0 / 2.0

# 229gTh3+, 5f 2F5/2: Zitzer et al., Phys. Rev. A 111, L050802 (2025).
A_G_5F_MHZ = 82.0
SIGMA_A_G_5F_MHZ = 0.2
B_G_5F_MHZ = 2270.3
SIGMA_B_G_5F_MHZ = 1.8

# 229gTh3+, 6d 2D3/2: Campbell et al. (2011), Table I.
A_G_6D_MHZ = 155.3
SIGMA_A_G_6D_MHZ = 1.2
B_G_6D_MHZ = 2265.0
SIGMA_B_G_6D_MHZ = 9.0

# 229mTh3+, 6d 2D3/2: Yamaguchi et al., Nature 629 (2024).
A_M_6D_MHZ = -267.0
SIGMA_A_M_6D_MHZ = 3.0
B_M_6D_MHZ = 1288.0
SIGMA_B_M_6D_MHZ = 10.0


def inferred_isomer_5f_constants() -> dict[str, float]:
    """Transfer nuclear/electronic ratios to the 5f 2F5/2 level.

    Assumes independent input uncertainties. Does not include unreported
    covariance or additional atomic-structure systematic uncertainty.
    """
    a_m_5f = A_M_6D_MHZ * A_G_5F_MHZ / A_G_6D_MHZ
    sigma_a_m_5f = abs(a_m_5f) * math.sqrt(
        (SIGMA_A_M_6D_MHZ / A_M_6D_MHZ) ** 2
        + (SIGMA_A_G_5F_MHZ / A_G_5F_MHZ) ** 2
        + (SIGMA_A_G_6D_MHZ / A_G_6D_MHZ) ** 2
    )

    b_m_5f = B_M_6D_MHZ * B_G_5F_MHZ / B_G_6D_MHZ
    sigma_b_m_5f = abs(b_m_5f) * math.sqrt(
        (SIGMA_B_M_6D_MHZ / B_M_6D_MHZ) ** 2
        + (SIGMA_B_G_5F_MHZ / B_G_5F_MHZ) ** 2
        + (SIGMA_B_G_6D_MHZ / B_G_6D_MHZ) ** 2
    )
    return {
        "A_m_5f_MHz": a_m_5f,
        "sigma_A_m_5f_MHz": sigma_a_m_5f,
        "B_m_5f_MHz": b_m_5f,
        "sigma_B_m_5f_MHz": sigma_b_m_5f,
    }


def hyperfine_shift_mhz(I: float, J: float, F: int, A: float, B: float) -> float:
    """Magnetic-dipole + electric-quadrupole hyperfine shift in MHz."""
    f_min = abs(I - J)
    f_max = I + J
    if F < f_min - 1e-9 or F > f_max + 1e-9:
        raise ValueError(f"F={F} is not allowed for I={I}, J={J}")
    K = F * (F + 1.0) - I * (I + 1.0) - J * (J + 1.0)
    dipole = 0.5 * A * K
    quadrupole_factor = (
        0.75 * K * (K + 1.0) - I * (I + 1.0) * J * (J + 1.0)
    ) / (2.0 * I * (2.0 * I - 1.0) * J * (2.0 * J - 1.0))
    return dipole + B * quadrupole_factor


def hyperfine_shift_uncertainty_mhz(
    I: float, J: float, F: int, sigma_A: float, sigma_B: float
) -> float:
    """First-order uncertainty, assuming uncorrelated A and B."""
    K = F * (F + 1.0) - I * (I + 1.0) - J * (J + 1.0)
    dE_dA = 0.5 * K
    dE_dB = (
        0.75 * K * (K + 1.0) - I * (I + 1.0) * J * (J + 1.0)
    ) / (2.0 * I * (2.0 * I - 1.0) * J * (2.0 * J - 1.0))
    return math.sqrt((dE_dA * sigma_A) ** 2 + (dE_dB * sigma_B) ** 2)


def manifold_rows(name: str, I: float, A: float, sigma_A: float,
                  B: float, sigma_B: float, parameter_status: str) -> list[dict]:
    rows = []
    for F in range(int(abs(I - J_ELECTRONIC)), int(I + J_ELECTRONIC) + 1):
        energy = hyperfine_shift_mhz(I, J_ELECTRONIC, F, A, B)
        uncertainty = hyperfine_shift_uncertainty_mhz(
            I, J_ELECTRONIC, F, sigma_A, sigma_B
        )
        rows.append({
            "manifold": name,
            "I": I,
            "J": J_ELECTRONIC,
            "F": F,
            "degeneracy_2F_plus_1": 2 * F + 1,
            "A_MHz": A,
            "sigma_A_MHz": sigma_A,
            "B_MHz": B,
            "sigma_B_MHz": sigma_B,
            "shift_MHz": energy,
            "sigma_shift_MHz": uncertainty,
            "parameter_status": parameter_status,
        })
    return rows


def calculate() -> dict:
    iso = inferred_isomer_5f_constants()
    ground_rows = manifold_rows(
        "229gTh3+", I_GROUND, A_G_5F_MHZ, SIGMA_A_G_5F_MHZ,
        B_G_5F_MHZ, SIGMA_B_G_5F_MHZ, "measured_constants"
    )
    isomer_rows = manifold_rows(
        "229mTh3+", I_ISOMER, iso["A_m_5f_MHz"],
        iso["sigma_A_m_5f_MHz"], iso["B_m_5f_MHz"],
        iso["sigma_B_m_5f_MHz"], "derived_by_ratio_transfer"
    )
    return {
        "experiment": "EXP-002",
        "electronic_level": "5f 2F5/2",
        "electronic_angular_momentum_J": J_ELECTRONIC,
        "ground_nuclear_spin_I": I_GROUND,
        "isomer_nuclear_spin_I": I_ISOMER,
        "ground_constants": {
            "A_MHz": A_G_5F_MHZ, "sigma_A_MHz": SIGMA_A_G_5F_MHZ,
            "B_MHz": B_G_5F_MHZ, "sigma_B_MHz": SIGMA_B_G_5F_MHZ,
            "status": "measured_in_229gTh3+_5f_2F5/2"
        },
        "isomer_constants_5f": {
            **iso,
            "status": "derived_by_transferring_229m/229g_hyperfine_ratios_from_6d_2D3/2",
            "warning": "Not a direct measurement in the 5f 2F5/2 level; covariance and additional atomic-structure systematics are not included."
        },
        "equation": (
            "E_F/h = A*K/2 + B*[3*K*(K+1)/4 - I*(I+1)*J*(J+1)]/"
            "[2*I*(2*I-1)*J*(2*J-1)], "
            "K=F*(F+1)-I*(I+1)-J*(J+1)"
        ),
        "ground_levels": ground_rows,
        "isomer_levels": isomer_rows,
        "interpretation": (
            "Hyperfine shifts are relative to the center of gravity. "
            "This experiment maps level structure; it does not yet choose "
            "a computational qubit pair or demonstrate gate performance."
        )
    }


def main() -> None:
    result = calculate()
    results_dir = Path("results/EXP-002")
    results_dir.mkdir(parents=True, exist_ok=True)
    (results_dir / "hyperfine_summary.json").write_text(
        json.dumps(result, indent=2) + "\n", encoding="utf-8"
    )
    with (results_dir / "hyperfine_levels.csv").open(
        "w", newline="", encoding="utf-8"
    ) as f:
        rows = result["ground_levels"] + result["isomer_levels"]
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)

    print("EXP-002: 229Th3+ 5f 2F5/2 hyperfine structure")
    print("\nGround nuclear manifold (measured constants):")
    for row in result["ground_levels"]:
        print(f"F={row['F']}: {row['shift_MHz']: .3f} +/- "
              f"{row['sigma_shift_MHz']:.3f} MHz")
    iso = result["isomer_constants_5f"]
    print("\nIsomer nuclear manifold (ratio-transferred constants):")
    print(f"A_m(5f) = {iso['A_m_5f_MHz']:.3f} +/- "
          f"{iso['sigma_A_m_5f_MHz']:.3f} MHz")
    print(f"B_m(5f) = {iso['B_m_5f_MHz']:.3f} +/- "
          f"{iso['sigma_B_m_5f_MHz']:.3f} MHz")
    for row in result["isomer_levels"]:
        print(f"F={row['F']}: {row['shift_MHz']: .3f} +/- "
              f"{row['sigma_shift_MHz']:.3f} MHz")
    print("\nSaved:")
    print(results_dir / "hyperfine_summary.json")
    print(results_dir / "hyperfine_levels.csv")
    print("\nCAUTION: isomer 5f constants are derived, not directly measured.")

if __name__ == "__main__":
    main()
