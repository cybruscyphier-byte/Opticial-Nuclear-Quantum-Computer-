"""EXP-004: candidate 229Th3+ nuclear-clock hyperfine pair and Zeeman symmetry.

Literature-proposed stretched-state branches:
  ground: 5f 2F5/2, Ig=5/2, Fg=5, mFg=+/-5
  isomer: 5f 2F5/2, Im=3/2, Fm=4, mFm=+/-4

The two branches are distinct transitions. Their first-order Zeeman shifts
are modelled as opposite signs using the approximately 4 kHz/mT coefficient
estimated in Campbell et al. (2012). Averaging cancels a common static
first-order field shift in this simplified model.

This is a clock-transition candidate analysis, not proof of a computational
gate, transition Rabi frequency, or QCCD operation.
"""
from __future__ import annotations

import csv
import json
import math
from pathlib import Path

import numpy as np

J = 2.5
I_G = 2.5
I_M = 1.5
F_G = 5
F_M = 4
MF_G_BRANCHES = (+5, -5)
MF_M_BRANCHES = (+4, -4)

# 229gTh3+ 5f 2F5/2 constants: measured by Zitzer et al. (2025).
A_G_MHZ = 82.0
SIGMA_A_G_MHZ = 0.2
B_G_MHZ = 2270.3
SIGMA_B_G_MHZ = 1.8

# 229mTh3+ 5f 2F5/2 constants: ratio-transferred estimates, not direct 5f measurements.
A_M_MHZ = -140.9788
SIGMA_A_M_MHZ = 1.953
B_M_MHZ = 1291.0139
SIGMA_B_M_MHZ = 11.306

# Campbell et al. (2012): theoretical estimate for the opposite branch slopes.
ZEEMAN_SLOPE_KHZ_PER_MT = 4.0
NUCLEAR_CENTER_HZ = 2.020407384335076e15


def hyperfine_shift_mhz(I: float, J_: float, F: int, A: float, B: float) -> float:
    """Magnetic-dipole + electric-quadrupole hyperfine shift in MHz."""
    if F < abs(I - J_) or F > I + J_:
        raise ValueError("F is not allowed for supplied I and J")
    K = F * (F + 1.0) - I * (I + 1.0) - J_ * (J_ + 1.0)
    dipole = 0.5 * A * K
    q_factor = (
        0.75 * K * (K + 1.0) - I * (I + 1.0) * J_ * (J_ + 1.0)
    ) / (2.0 * I * (2.0 * I - 1.0) * J_ * (2.0 * J_ - 1.0))
    return dipole + B * q_factor


def hyperfine_shift_sigma_mhz(
    I: float, J_: float, F: int, sigma_A: float, sigma_B: float
) -> float:
    """First-order uncertainty assuming uncorrelated A and B uncertainties."""
    K = F * (F + 1.0) - I * (I + 1.0) - J_ * (J_ + 1.0)
    dA = 0.5 * K
    dB = (
        0.75 * K * (K + 1.0) - I * (I + 1.0) * J_ * (J_ + 1.0)
    ) / (2.0 * I * (2.0 * I - 1.0) * J_ * (2.0 * J_ - 1.0))
    return math.sqrt((dA * sigma_A) ** 2 + (dB * sigma_B) ** 2)


def hyperfine_transition_offset_mhz() -> float:
    """Isomer F=4 minus ground F=5 shift, relative to nuclear centroids."""
    e_g = hyperfine_shift_mhz(I_G, J, F_G, A_G_MHZ, B_G_MHZ)
    e_m = hyperfine_shift_mhz(I_M, J, F_M, A_M_MHZ, B_M_MHZ)
    return e_m - e_g


def branch_frequency_shifts_hz(field_plus_mT: float, field_minus_mT: float) -> dict:
    """Return Zeeman branch shifts without subtracting near-2-PHz floats.

    A positive-sign branch has +k*B_plus; the opposite branch has -k*B_minus.
    The average residual is calculated directly to avoid floating-point
    cancellation when adding tiny shifts to an optical-frequency-sized value.
    """
    if not all(math.isfinite(x) for x in (field_plus_mT, field_minus_mT)):
        raise ValueError("Magnetic fields must be finite")

    k_hz_per_mT = ZEEMAN_SLOPE_KHZ_PER_MT * 1e3
    plus_shift_hz = k_hz_per_mT * field_plus_mT
    minus_shift_hz = -k_hz_per_mT * field_minus_mT
    average_residual_hz = 0.5 * (plus_shift_hz + minus_shift_hz)
    return {
        "plus_branch_zeeman_shift_Hz": plus_shift_hz,
        "minus_branch_zeeman_shift_Hz": minus_shift_hz,
        "averaged_first_order_residual_Hz": average_residual_hz,
        "field_difference_mT": field_plus_mT - field_minus_mT,
    }


def calculate() -> dict:
    ground_shift = hyperfine_shift_mhz(I_G, J, F_G, A_G_MHZ, B_G_MHZ)
    isomer_shift = hyperfine_shift_mhz(I_M, J, F_M, A_M_MHZ, B_M_MHZ)
    ground_sigma = hyperfine_shift_sigma_mhz(
        I_G, J, F_G, SIGMA_A_G_MHZ, SIGMA_B_G_MHZ
    )
    isomer_sigma = hyperfine_shift_sigma_mhz(
        I_M, J, F_M, SIGMA_A_M_MHZ, SIGMA_B_M_MHZ
    )
    offset = isomer_shift - ground_shift
    offset_sigma = math.sqrt(ground_sigma**2 + isomer_sigma**2)

    fields = np.linspace(-0.1, 0.1, 101)
    rows = []
    for field in fields:
        shifts = branch_frequency_shifts_hz(float(field), float(field))
        rows.append({
            "common_field_mT": float(field),
            "plus_branch_shift_kHz": shifts["plus_branch_zeeman_shift_Hz"] / 1e3,
            "minus_branch_shift_kHz": shifts["minus_branch_zeeman_shift_Hz"] / 1e3,
            "averaged_first_order_residual_kHz":
                shifts["averaged_first_order_residual_Hz"] / 1e3,
        })

    mismatch_examples = []
    for delta_b_pT in (0.0, 1.0, 10.0, 100.0):
        delta_b_mT = delta_b_pT * 1e-9
        residual_hz = (
            ZEEMAN_SLOPE_KHZ_PER_MT * 1e3 * delta_b_mT / 2.0
        )
        mismatch_examples.append({
            "field_difference_between_branches_pT": delta_b_pT,
            "averaged_residual_shift_Hz": residual_hz,
            "status": "illustrative_sensitivity_calculation",
        })

    return {
        "experiment": "EXP-004",
        "candidate": "stretched-state 5f 2F5/2 nuclear clock pair",
        "ground_state": {
            "I": I_G, "J": J, "F": F_G,
            "mF_branches": list(MF_G_BRANCHES),
            "description": "229gTh3+ |5f 2F5/2, I=5/2; F=5, mF=+/-5>",
            "hyperfine_shift_MHz": ground_shift,
            "hyperfine_shift_uncertainty_MHz": ground_sigma,
            "constants_status": "measured_in_5f_2F5/2",
        },
        "isomer_state": {
            "I": I_M, "J": J, "F": F_M,
            "mF_branches": list(MF_M_BRANCHES),
            "description": "229mTh3+ |5f 2F5/2, I=3/2; F=4, mF=+/-4>",
            "hyperfine_shift_MHz": isomer_shift,
            "hyperfine_shift_uncertainty_MHz": isomer_sigma,
            "constants_status": "derived_by_ratio_transfer_not_direct_5f_measurement",
        },
        "hyperfine_transition_offset": {
            "value_MHz": offset,
            "uncertainty_MHz": offset_sigma,
            "meaning": "isomer F=4 shift minus ground F=5 shift, relative to nuclear hyperfine centres",
        },
        "first_order_zeeman_model": {
            "slope_kHz_per_mT": ZEEMAN_SLOPE_KHZ_PER_MT,
            "status": "theoretical_estimate_from_Campbell_2012",
            "plus_branch": "+slope * B",
            "minus_branch": "-slope * B",
            "averaging": "common static first-order shift cancels when both branches experience the same field",
        },
        "candidate_pair_status": "literature_proposed_clock_transition_candidate_not_validated_computational_qubit",
        "mismatch_sensitivity": mismatch_examples,
        "limitations": [
            "The isomer 5f hyperfine constants are ratio-transferred estimates, not direct measurements in this level.",
            "The approximately 4 kHz/mT first-order differential Zeeman slope is a theoretical estimate from the 2012 proposal.",
            "The virtual clock transition averages two opposite stretched-state branches; neither branch alone is first-order field-insensitive.",
            "This does not calculate the nuclear M1 matrix element, Rabi frequency, gate fidelity, or QCCD operation.",
            "A computational-qubit control protocol must establish state preparation, branch selection, polarization coupling, and readout.",
        ],
    }


def main() -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    out = Path("results/EXP-004")
    out.mkdir(parents=True, exist_ok=True)
    summary = calculate()
    (out / "candidate_pair_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )

    fields = np.linspace(-0.1, 0.1, 101)
    rows = []
    plus = []
    minus = []
    average = []
    for field in fields:
        shifts = branch_frequency_shifts_hz(float(field), float(field))
        p = shifts["plus_branch_zeeman_shift_Hz"] / 1e3
        m = shifts["minus_branch_zeeman_shift_Hz"] / 1e3
        a = shifts["averaged_first_order_residual_Hz"] / 1e3
        plus.append(p); minus.append(m); average.append(a)
        rows.append({
            "common_field_mT": float(field),
            "plus_branch_shift_kHz": p,
            "minus_branch_shift_kHz": m,
            "averaged_first_order_residual_kHz": a,
        })

    with (out / "zeeman_branch_sweep.csv").open(
        "w", newline="", encoding="utf-8"
    ) as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)

    fig, ax = plt.subplots(figsize=(8, 5))
    ax.plot(fields, plus, label="mF + branch")
    ax.plot(fields, minus, label="mF − branch")
    ax.plot(fields, average, label="averaged branches")
    ax.set_xlabel("Common magnetic field (mT)")
    ax.set_ylabel("First-order frequency shift (kHz)")
    ax.set_title("EXP-004: opposite stretched-state Zeeman branches")
    ax.grid(True, alpha=0.25)
    ax.legend()
    fig.tight_layout()
    fig.savefig(out / "zeeman_branch_sweep.png", dpi=160)
    plt.close(fig)

    print("EXP-004: candidate stretched-state clock pair")
    print("Ground: 229gTh3+ |5f 2F5/2, I=5/2; F=5, mF=+/-5>")
    print("Isomer: 229mTh3+ |5f 2F5/2, I=3/2; F=4, mF=+/-4>")
    print(f"Ground F=5 hyperfine shift: {summary['ground_state']['hyperfine_shift_MHz']:.3f} +/- {summary['ground_state']['hyperfine_shift_uncertainty_MHz']:.3f} MHz")
    print(f"Isomer F=4 hyperfine shift: {summary['isomer_state']['hyperfine_shift_MHz']:.3f} +/- {summary['isomer_state']['hyperfine_shift_uncertainty_MHz']:.3f} MHz")
    print(f"Hyperfine transition offset: {summary['hyperfine_transition_offset']['value_MHz']:.3f} +/- {summary['hyperfine_transition_offset']['uncertainty_MHz']:.3f} MHz")
    print(f"Modelled Zeeman slope magnitude: {ZEEMAN_SLOPE_KHZ_PER_MT:.1f} kHz/mT (2012 theoretical estimate)")
    print("For equal fields, averaging the opposite branches cancels the first-order shift.")
    print("\nSaved results/EXP-004/candidate_pair_summary.json")
    print("Saved results/EXP-004/zeeman_branch_sweep.csv")
    print("Saved results/EXP-004/zeeman_branch_sweep.png")
    print("\nWARNING: this is a clock-pair model, not a demonstrated quantum gate.")


if __name__ == "__main__":
    main()
