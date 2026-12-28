"""EXP-001: derive basic 229Th nuclear-transition quantities."""
from __future__ import annotations
import json
import math
from pathlib import Path

# Exact SI constants (NIST definitions)
H_J_S = 6.62607015e-34
C_M_S = 299792458.0
EV_J = 1.602176634e-19

# Literature input: Zhang et al., Nature 2024 value quoted in DPG 2025 abstract.
ENERGY_EV = 8.355733554021
ENERGY_UNCERTAINTY_EV = 0.000000000008

# Yamaguchi et al., Nature 2024 reported isomer half-life:
# central value 1400 s, asymmetric uncertainty -300/+600 s.
HALF_LIFE_S = 1400.0
HALF_LIFE_LOWER_UNCERTAINTY_S = 300.0
HALF_LIFE_UPPER_UNCERTAINTY_S = 600.0

def calculate():
    energy_j = ENERGY_EV * EV_J
    frequency_hz = energy_j / H_J_S
    angular_frequency_rad_s = 2.0 * math.pi * frequency_hz
    wavelength_m = C_M_S / frequency_hz
    gamma_s_inv = math.log(2.0) / HALF_LIFE_S
    mean_lifetime_s = 1.0 / gamma_s_inv
    return {
        "experiment": "EXP-001",
        "transition_energy_eV": ENERGY_EV,
        "transition_energy_uncertainty_eV": ENERGY_UNCERTAINTY_EV,
        "frequency_Hz": frequency_hz,
        "angular_frequency_rad_s": angular_frequency_rad_s,
        "wavelength_m": wavelength_m,
        "wavelength_nm": wavelength_m * 1e9,
        "isomer_half_life_s_central": HALF_LIFE_S,
        "isomer_half_life_uncertainty_s": {
            "lower": HALF_LIFE_LOWER_UNCERTAINTY_S,
            "upper": HALF_LIFE_UPPER_UNCERTAINTY_S
        },
        "population_decay_rate_s_inv_central": gamma_s_inv,
        "mean_population_lifetime_s_central": mean_lifetime_s,
        "interpretation_warning": (
            "Isomer population half-life is not automatically qubit T1 or T2. "
            "Hyperfine-state selection and a full decoherence model are required."
        )
    }

def main():
    result = calculate()
    output = Path("results/EXP-001/derived_parameters.json")
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result, indent=2))
    print(f"\nSaved: {output}")

if __name__ == "__main__":
    main()
