"""EXP-003: phenomenological coherence model for a 229Th nuclear clock qubit.

Effective two-level convention:
    |0> = selected 229gTh3+ nuclear-ground-state component
    |1> = selected 229mTh3+ isomer component

This is an effective open-system model, not a hyperfine-resolved or
experimentally calibrated T2 prediction. The measured isomer half-life
sets the amplitude-damping input. Pure-dephasing times are illustrative
sensitivity-sweep parameters, not experimental measurements.
"""
from __future__ import annotations

import csv
import json
import math
from pathlib import Path

import numpy as np

ISOMER_HALF_LIFE_S = 1400.0
ISOMER_HALF_LIFE_LOWER_S = 1100.0
ISOMER_HALF_LIFE_UPPER_S = 2000.0

# Sensitivity cases only: these are NOT measured Th-229 T_phi values.
T_PHI_SCENARIOS_S: tuple[float | None, ...] = (100.0, 1_000.0, 10_000.0, None)

T_MAX_S = 5_000.0
N_TIME_POINTS = 1001


def t1_from_half_life(half_life_s: float) -> float:
    """Convert an exponential population half-life to the 1/e time T1."""
    if not math.isfinite(half_life_s) or half_life_s <= 0:
        raise ValueError("half_life_s must be a finite positive number")
    return half_life_s / math.log(2.0)


def t2_from_t1_tphi(t1_s: float, tphi_s: float | None) -> float:
    """T2 for independent Markovian amplitude damping and pure dephasing."""
    if not math.isfinite(t1_s) or t1_s <= 0:
        raise ValueError("t1_s must be a finite positive number")
    if tphi_s is None:
        return 2.0 * t1_s
    if not math.isfinite(tphi_s) or tphi_s <= 0:
        raise ValueError("tphi_s must be positive or None")
    return 1.0 / (1.0 / (2.0 * t1_s) + 1.0 / tphi_s)


def analytic_curves(
    times_s: np.ndarray, half_life_s: float, tphi_s: float | None
) -> tuple[np.ndarray, np.ndarray, float, float]:
    """Return normalized coherence and P1(t) for an initial |+> state.

    Since |+>=(|0>+|1>)/sqrt(2), P1(0)=1/2. Under amplitude
    damping |1> -> |0>, P1(t)=0.5*exp(-t/T1).
    """
    times_s = np.asarray(times_s, dtype=float)
    if times_s.ndim != 1 or len(times_s) < 2:
        raise ValueError("times_s must be a 1D array with at least two points")
    if not np.all(np.isfinite(times_s)) or np.any(np.diff(times_s) < 0):
        raise ValueError("times_s must be finite and nondecreasing")
    if times_s[0] < 0:
        raise ValueError("times_s cannot contain negative values")
    t1_s = t1_from_half_life(half_life_s)
    t2_s = t2_from_t1_tphi(t1_s, tphi_s)
    coherence = np.exp(-times_s / t2_s)
    excited_population = 0.5 * np.exp(-times_s / t1_s)
    return coherence, excited_population, t1_s, t2_s


def simulate_qutip_scenario(
    tphi_s: float | None,
    half_life_s: float = ISOMER_HALF_LIFE_S,
    times_s: np.ndarray | None = None,
) -> dict:
    """Run QuTiP mesolve with |1> -> |0> amplitude damping and pure dephasing."""
    try:
        import qutip as qt
    except ImportError as exc:
        raise RuntimeError(
            "QuTiP is required for EXP-003. Install project dependencies first."
        ) from exc

    if times_s is None:
        times_s = np.linspace(0.0, T_MAX_S, N_TIME_POINTS)
    times_s = np.asarray(times_s, dtype=float)
    coherence_analytic, population_analytic, t1_s, t2_s = analytic_curves(
        times_s, half_life_s, tphi_s
    )

    # Rotating-frame H=0 isolates relaxation/dephasing in this first model.
    hamiltonian = 0.0 * qt.sigmaz()
    plus = (qt.basis(2, 0) + qt.basis(2, 1)).unit()
    rho0 = qt.ket2dm(plus)

    # Explicit basis operator: |0><1| maps the isomer |1> to ground |0>.
    # Do not substitute qt.sigmam() here: its spin-basis convention has
    # the opposite direction for our declared |0>, |1> computational basis.
    isomer_to_ground = qt.basis(2, 0) * qt.basis(2, 1).dag()
    collapse_ops = [math.sqrt(1.0 / t1_s) * isomer_to_ground]

    if tphi_s is not None:
        # This convention produces off-diagonal decay at rate 1/T_phi.
        collapse_ops.append(math.sqrt(1.0 / (2.0 * tphi_s)) * qt.sigmaz())

    result = qt.mesolve(
        hamiltonian, rho0, times_s,
        c_ops=collapse_ops,
        e_ops=[],
        options={"store_states": True},
    )
    coherence = np.array(
        [2.0 * abs(state.full()[0, 1]) for state in result.states], dtype=float
    )
    excited_population = np.array(
        [float(np.real(state.full()[1, 1])) for state in result.states],
        dtype=float,
    )
    return {
        "times_s": times_s,
        "coherence": coherence,
        "excited_population": excited_population,
        "analytic_coherence": coherence_analytic,
        "analytic_excited_population": population_analytic,
        "T1_s": t1_s,
        "T2_s": t2_s,
        "Tphi_s": tphi_s,
        "backend": "QuTiP mesolve",
    }


def calculate_summary() -> dict:
    t1_central = t1_from_half_life(ISOMER_HALF_LIFE_S)
    scenarios = []
    for tphi_s in T_PHI_SCENARIOS_S:
        t2_s = t2_from_t1_tphi(t1_central, tphi_s)
        c1000 = math.exp(-1000.0 / t2_s)
        p1000 = 0.5 * math.exp(-1000.0 / t1_central)
        scenarios.append({
            "Tphi_s": tphi_s,
            "T1_s": t1_central,
            "T2_s": t2_s,
            "coherence_at_1000s": c1000,
            "isomer_population_at_1000s_from_initial_plus": p1000,
            "Tphi_status": (
                "illustrative_assumption_not_measured"
                if tphi_s is not None else "ideal_no_pure_dephasing_limit"
            ),
        })
    return {
        "experiment": "EXP-003",
        "model": "effective_two_level_nuclear_clock_transition",
        "initial_state": "|+> = (|0> + |1>)/sqrt(2)",
        "basis_convention": {
            "ket_0": "selected 229gTh3+ nuclear-ground-state component",
            "ket_1": "selected 229mTh3+ nuclear-isomer component",
            "hyperfine_pair": "not yet selected; unresolved effective model",
        },
        "measured_input": {
            "isomer_half_life_central_s": ISOMER_HALF_LIFE_S,
            "isomer_half_life_lower_s": ISOMER_HALF_LIFE_LOWER_S,
            "isomer_half_life_upper_s": ISOMER_HALF_LIFE_UPPER_S,
            "source": "Yamaguchi et al., Nature 629 (2024), DOI 10.1038/s41586-024-07296-1",
        },
        "derived_T1_s": {
            "central": t1_central,
            "lower": t1_from_half_life(ISOMER_HALF_LIFE_LOWER_S),
            "upper": t1_from_half_life(ISOMER_HALF_LIFE_UPPER_S),
            "equation": "T1 = t_half / ln(2)",
        },
        "equations": {
            "population": "P_1(t) = 0.5*exp(-t/T1) for initial |+>",
            "coherence": "C(t) = exp(-t/T2), normalized to C(0)=1",
            "relation": "1/T2 = 1/(2*T1) + 1/Tphi",
            "ideal_no_pure_dephasing_limit": "T2 = 2*T1",
        },
        "pure_dephasing_scenarios": scenarios,
        "limitations": [
            "Finite Tphi values are illustrative assumptions, not measured Th-229 values.",
            "No specific hyperfine (F,mF) pair has been selected.",
            "No Zeeman, magnetic-field, electric-field, laser, motional or transport noise is included.",
            "This is not a gate-fidelity or QCCD-performance result.",
            "The measured isomer half-life is a population-decay input, not a direct measurement of T2.",
        ],
    }


def main() -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    out_dir = Path("results/EXP-003")
    out_dir.mkdir(parents=True, exist_ok=True)
    summary = calculate_summary()
    (out_dir / "coherence_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )

    all_rows = []
    fig, ax = plt.subplots(figsize=(8, 5))
    for tphi_s in T_PHI_SCENARIOS_S:
        sim = simulate_qutip_scenario(tphi_s)
        label = (
            "No pure dephasing (ideal limit)"
            if tphi_s is None else f"Tphi = {tphi_s:g} s (assumed)"
        )
        ax.plot(sim["times_s"], sim["coherence"], label=label)
        for t, coh, pop in zip(
            sim["times_s"], sim["coherence"], sim["excited_population"]
        ):
            all_rows.append({
                "Tphi_s": "infinity" if tphi_s is None else tphi_s,
                "time_s": float(t),
                "normalized_coherence": float(coh),
                "isomer_population": float(pop),
                "T1_s": sim["T1_s"],
                "T2_s": sim["T2_s"],
                "scenario_status": (
                    "illustrative_assumption" if tphi_s is not None
                    else "ideal_no_pure_dephasing_limit"
                ),
            })

    ax.set_xlabel("Free-evolution time (s)")
    ax.set_ylabel("Normalized coherence")
    ax.set_title("EXP-003: effective Th-229 nuclear-qubit coherence envelopes")
    ax.set_ylim(0, 1.02)
    ax.grid(True, alpha=0.25)
    ax.legend()
    fig.tight_layout()
    fig.savefig(out_dir / "coherence_envelopes.png", dpi=160)
    plt.close(fig)

    with (out_dir / "coherence_traces.csv").open(
        "w", newline="", encoding="utf-8"
    ) as f:
        writer = csv.DictWriter(f, fieldnames=list(all_rows[0].keys()))
        writer.writeheader()
        writer.writerows(all_rows)

    print("EXP-003: effective nuclear clock-transition coherence model")
    print("Simulation engine: QuTiP mesolve")
    print("Amplitude damping: |1> (isomer) -> |0> (nuclear ground)")
    print("Initial state: |+> = (|0> + |1>)/sqrt(2); initial isomer population = 0.5")
    print(f"Measured isomer half-life (central): {ISOMER_HALF_LIFE_S:.1f} s")
    print(f"Derived T1 (central): {summary['derived_T1_s']['central']:.3f} s")
    print(
        "T1 range from half-life bounds: "
        f"{summary['derived_T1_s']['lower']:.3f} to "
        f"{summary['derived_T1_s']['upper']:.3f} s"
    )
    print("\nPure-dephasing sensitivity cases:")
    for scenario in summary["pure_dephasing_scenarios"]:
        label = (
            "infinity (ideal limit)"
            if scenario["Tphi_s"] is None
            else f"{scenario['Tphi_s']:.0f} s (assumed)"
        )
        print(
            f"Tphi={label}: T2={scenario['T2_s']:.3f} s; "
            f"C(1000 s)={scenario['coherence_at_1000s']:.6f}; "
            f"P1(1000 s)={scenario['isomer_population_at_1000s_from_initial_plus']:.6f}"
        )
    print("\nSaved results/EXP-003/coherence_summary.json")
    print("Saved results/EXP-003/coherence_traces.csv")
    print("Saved results/EXP-003/coherence_envelopes.png")
    print("\nWARNING: finite Tphi values are sensitivity assumptions, not measurements.")


if __name__ == "__main__":
    main()
