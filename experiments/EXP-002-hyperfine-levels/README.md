# EXP-002 — Hyperfine structure of 229Th3+ in 5f 2F5/2

## Objective
Calculate the hyperfine level shifts in the electronic 5f 2F5/2 level for the 229gTh3+ nuclear ground-state manifold and the 229mTh3+ isomer manifold.

## Model
The magnetic-dipole plus electric-quadrupole hyperfine energy shift is

\[
\Delta E_{\mathrm{hfs}}/h =
\frac{A K}{2} +
B\frac{\frac{3}{4}K(K+1)-I(I+1)J(J+1)}
{2I(2I-1)J(2J-1)},
\]

where

\[
K=F(F+1)-I(I+1)-J(J+1).
\]

The allowed total angular momenta are `F = |I-J|, ..., I+J`.

## Inputs and provenance

### Ground nuclear state, 5f 2F5/2
- `I_g = 5/2`, `J = 5/2`
- `A_g = 82.0(2) MHz`
- `B_g = 2270.3(1.8) MHz`
- Source: Zitzer et al., Phys. Rev. A 111, L050802 (2025).

### Isomer nuclear state
The 2024 Nature paper directly measured in the `6d 2D3/2` electronic level:
- `A_m(6d) = -267(3) MHz`
- `B_m(6d) = 1288(10) MHz`

For the corresponding ground-state `6d 2D3/2` reference, the 2011 measurements give:
- `A_g(6d) = 155.3(1.2) MHz`
- `B_g(6d) = 2265(9) MHz`

Because the 2024 paper explains that `A_m/A_g` and `B_m/B_g` are independent of electronic state and charge state, EXP-002 transfers these ratios to the `5f 2F5/2` level.

Therefore `A_m(5f)` and `B_m(5f)` are **derived estimates**, not direct measurements in the 5f level. Uncertainties use first-order independent-error propagation. Unreported covariance and additional atomic-structure systematic uncertainties are not included.

## Run

From the project root:

```powershell
..\.venv\Scripts\python.exe -m th229_qccd.exp002_hyperfine
..\.venv\Scripts\python.exe -m pytest -q
```

## Expected structure
- Ground manifold: six `F` levels (`0` through `5`).
- Isomer manifold: four `F` levels (`1` through `4`).

The program writes:
- `results/EXP-002/hyperfine_summary.json`
- `results/EXP-002/hyperfine_levels.csv`

## Interpretation limits
This is a hyperfine level-structure calculation. It does not establish a qubit pair, nuclear transition Rabi rate, coherence time, gate fidelity, or QCCD transport performance. A later experiment must choose and justify the two computational states and model their Zeeman structure and couplings.
