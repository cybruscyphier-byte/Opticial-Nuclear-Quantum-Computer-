# EXP-003 — Effective nuclear-qubit coherence model

## Research question
Given the measured nuclear-isomer population half-life of 229mTh3+, how does an effective ground/isomer two-level coherence envelope depend on an additional pure-dephasing channel?

## Effective basis
- `|0>`: a selected 229gTh3+ nuclear-ground-state component.
- `|1>`: a selected 229mTh3+ nuclear-isomer component.
- The particular hyperfine/Zeeman pair is not selected yet. This is an effective two-level model, not a hyperfine-resolved clock-transition calculation.

## Literature input
Yamaguchi et al., Nature 629 (2024), reported the nuclear decay half-life of isolated 229mTh3+ as `1400 (+600/-300) s`, equivalent to a nuclear decay rate of approximately `5.1(1.5)e-4 s^-1`.

Convert half-life to the exponential population 1/e time:
\[
T_1 = \frac{t_{1/2}}{\ln 2}.
\]

Central value: about 2019.77 s. Bounds propagated from the asymmetric half-life interval are about 1587.5 s to 2885.4 s.

## Lindblad model
The rotating-frame Hamiltonian is set to zero in this first model:
\[
H=0.
\]

Collapse operators:
\[
C_1=\sqrt{1/T_1}\,\sigma_-,
\qquad
C_\phi=\sqrt{1/(2T_\phi)}\,\sigma_z.
\]

The resulting envelopes are:
\[
P_1(t)=e^{-t/T_1},
\qquad
C(t)=e^{-t/T_2},
\]
\[
\frac{1}{T_2}=\frac{1}{2T_1}+\frac{1}{T_\phi}.
\]

The ideal no-pure-dephasing limit is `T2 = 2*T1`.

## Critical distinction
The isomer half-life is a measured population-decay input. It is **not** a direct measurement of the qubit coherence time `T2`. No measured `Tphi` for the proposed two-level pair is inserted here.

Finite `Tphi` cases of 100, 1,000 and 10,000 seconds are illustrative sensitivity values only. They are not claims about measured Th-229 performance.

## Run
From the repository root:
```powershell
..\.venv\Scripts\python.exe -m th229_qccd.exp003_coherence
..\.venv\Scripts\python.exe -m pytest -q
```

## Output
- `results/EXP-003/coherence_summary.json`
- `results/EXP-003/coherence_traces.csv`
- `results/EXP-003/coherence_envelopes.png`

## Not included yet
Hyperfine/Zeeman state selection, detuning, magnetic/electric-field noise spectra, laser noise, motional coupling, shuttling, split/merge events, readout, and gate errors require additional sourced parameters and later experiments.
