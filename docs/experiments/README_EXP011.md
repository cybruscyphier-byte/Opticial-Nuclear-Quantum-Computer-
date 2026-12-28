# EXP-011 — Electron-bridge Rabi-frequency matching

> **Archive note** · Use the [current installation guide](../../README.md#quick-start) for this combined repository. The original add-on commands and verification counts below are historical.

## Purpose

EXP-011 extends the selected \(^{229}\mathrm{Th}^{3+}\) electron-bridge pathway by quantifying the published laser-intensity ratios required to match the two transition Rabi frequencies.

It uses Table VIII and the electron-bridge matrix element reported by:

S.-C. Yu, C.-B. Li, and L. She, “Prediction of \(I_g,6d_{3/2}\rightarrow I_g,7p_{1/2}\), \(I_g,7s_{1/2}\rightarrow I_g,7p_{1/2}\) and \(I_g,7p_{1/2}\rightarrow I_m,7s_{1/2}\) transition frequencies in \(^{229}\mathrm{Th}^{3+}\) ion,” *Chinese Physics B* **35**, 023701 (2026), DOI: https://doi.org/10.1088/1674-1056/ae0016.

## Selected 269 nm + 330 nm electron-bridge route

The paper's 269 nm laser drives the ordinary transition

\[
{}^{229g}\mathrm{Th}^{3+}(7s_{1/2})\rightarrow
{}^{229g}\mathrm{Th}^{3+}(7p_{1/2}),
\]

and the approximately 330 nm electron-bridge transition connects the intermediate \(^{229g}\mathrm{Th}^{3+}(7p_{1/2})\) state to the isomeric \(^{229m}\mathrm{Th}^{3+}(7s_{1/2})\) state.

The recommended hyperfine sublevel sequence is

\[
|I_g,7s_{1/2},F=3,M_F=\pm2\rangle
\rightarrow
|I_g,7p_{1/2},F=3,M_F=\pm3\rangle
\rightarrow
|I_m,7s_{1/2},F=2,M_F=\pm2\rangle.
\]

The article also discusses the separate \(6d_{3/2}\rightarrow7p_{1/2}\) line in its frequency predictions and the earlier preparation of metastable \(7s_{1/2}\). That 6d line is not substituted for the 269 nm \(7s\rightarrow7p\) first leg in this EXP-011 intensity-balance model.

## Published Table VIII intensity ratios

The paper states that equal Rabi frequencies for the ordinary 269 nm transition and the EB 330 nm transition give the maximum excitation-efficiency condition referenced in its discussion. For a Gaussian beam it uses \(\Omega\propto\sqrt{I}\,D\), so the intensity ratio is inversely proportional to the square of the relevant transition-matrix-element ratio.

The table entries are:

| Initial hyperfine state | \(I_{330}/I_{269}\) |
|---|---:|
| \(F=2,\ M_F=\pm2\) | \(2.88(83)\times10^{11}\) |
| \(F=3,\ M_F=\pm3\) | \(1.73(50)\times10^{11}\) |
| \(F=3,\ M_F=\pm2\) | \(5.76(166)\times10^{10}\) |

Parenthetical uncertainties are interpreted in the paper's conventional notation as:
- \(2.88(83)\times10^{11}=(2.88\pm0.83)\times10^{11}\)
- \(1.73(50)\times10^{11}=(1.73\pm0.50)\times10^{11}\)
- \(5.76(166)\times10^{10}=(5.76\pm1.66)\times10^{10}\)

The recommended \(F=3,M_F=\pm2\) choice has the smallest tabulated equal-Rabi intensity ratio among the three listed choices.

## Calculations

For a selected hyperfine state, let \(R_{\mathrm{match}}\) be the Table VIII value and \(R_{\mathrm{actual}}=I_{330}/I_{269}\) be a hypothetical dimensionless comparison ratio. The module calculates

\[
\frac{\Omega_{330}}{\Omega_{269}}
=\sqrt{\frac{R_{\mathrm{actual}}}{R_{\mathrm{match}}}}.
\]

It also:
1. Calculates the 330 nm relative intensity required for equal Rabi frequencies when a normalized 269 nm intensity is supplied.
2. Compares the three listed hyperfine choices.
3. Propagates the Table VIII matching-ratio uncertainty to the relative Rabi ratio to first order.
4. Reports the effective matrix-element ratio implied by the equal-Rabi condition.

The recommended pathway's EB matrix element is reported as \(2.39(34)\times10^{-6}\) atomic units. The ordinary \(7s_{1/2}\rightarrow7p_{1/2}\) reduced E1 matrix element is \(2.4375\) atomic units. These are source values; the code does not independently recalculate atomic structure.

The 27.9% maximum excitation-efficiency value is a literature benchmark cited by the 2026 article. EXP-011 does not reproduce the full multilevel decay calculation that generated it.

## Scope and limitations

This is a relative Rabi-balance calculation, not a practical power plan. The enormous intensity ratios are retained as the paper reports them; this package does not infer actual optical powers, spot sizes, beam delivery, or safe operating settings. The ratios are theoretical and inherit the transition-matrix-element uncertainties. A real experiment would also require the relevant polarization, geometry, laser detuning, linewidth, decay and state-preparation details.

The calculation does not demonstrate nuclear excitation, a QCCD gate, or an operating quantum computer.

## Run from the existing project root

Extract the ZIP into the root of `thorium229-qccd-nuclear-qubit`, preserving `src` and `tests`.

```powershell
..\.venv\Scripts\python.exe -m th229_qccd.exp011_rabi_balance
..\.venv\Scripts\python.exe -m pytest tests\test_exp011_rabi_balance.py -v
```

Or run the helper script:

```powershell
.\run_exp011.ps1
```

After the individual tests pass, run the complete project test suite:

```powershell
..\.venv\Scripts\python.exe -m pytest -v
```

## Reference

Yu, S.-C., Li, C.-B., and She, L. (2026). “Prediction of \(I_g,6d_{3/2}\rightarrow I_g,7p_{1/2}\), \(I_g,7s_{1/2}\rightarrow I_g,7p_{1/2}\) and \(I_g,7p_{1/2}\rightarrow I_m,7s_{1/2}\) transition frequencies in \(^{229}\mathrm{Th}^{3+}\) ion.” *Chinese Physics B* **35**, 023701. https://doi.org/10.1088/1674-1056/ae0016
