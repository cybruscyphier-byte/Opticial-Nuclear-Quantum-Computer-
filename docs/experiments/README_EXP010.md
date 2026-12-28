# EXP-010 — Hyperfine-resolved two-photon resonance and laser calibration

> **Archive note** · Use the [current installation guide](../../README.md#quick-start) for this combined repository. The original add-on commands and verification counts below are historical.

## Purpose

EXP-010 replaces rounded wavelength-only bookkeeping with state-resolved frequency calibration for the proposed \(^{229}\mathrm{Th}^{3+}\) electron-bridge pathway. It uses the transition-frequency predictions published by Yu, Li and She in *Chinese Physics B* **35**, 023701 (2026), DOI: https://doi.org/10.1088/1674-1056/ae0016.

## Physical sequence

\[
|{}^{g}7S_{1/2},F_i\rangle
\rightarrow
|{}^{g}7P_{1/2},F_p\rangle
\rightarrow
|{}^{m}7S_{1/2},F_f\rangle .
\]

The first and second optical transitions must share the same intermediate hyperfine quantum number \(F_p\). The module therefore only pairs entries that have the same intermediate \(F_p\).

The 2026 paper recommends the sublevel pathway

\[
|{}^{g}7S_{1/2},F=3,M_F=\pm2\rangle
\rightarrow
|{}^{g}7P_{1/2},F=3,M_F=\pm3\rangle
\rightarrow
|{}^{m}7S_{1/2},F=2,M_F=\pm2\rangle.
\]

## Source values encoded

From the paper's Tables VI and VII (frequencies expressed here in GHz):

First leg, \({}^{229g}\mathrm{Th}^{3+}(7s_{1/2},F_i)\to{}^{229g}\mathrm{Th}^{3+}(7p_{1/2},F_p)\):
- \(F_i=2\to F_p=2:\ 1,112,510.0\) GHz
- \(F_i=2\to F_p=3:\ 1,112,514.0\) GHz
- \(F_i=3\to F_p=2:\ 1,112,492.0\) GHz
- \(F_i=3\to F_p=3:\ 1,112,496.0\) GHz

Second leg, \({}^{229g}\mathrm{Th}^{3+}(7p_{1/2},F_p)\to{}^{229m}\mathrm{Th}^{3+}(7s_{1/2},F_f)\):
- \(F_p=2\to F_f=1:\ 907,922.1\) GHz
- \(F_p=2\to F_f=2:\ 907,901.4\) GHz
- \(F_p=3\to F_f=2:\ 907,897.1\) GHz

The paper assigns approximately \(\pm12\) GHz uncertainty to these predicted optical frequencies. It traces the uncertainty mainly to the underlying \(^{232}\mathrm{Th}^{3+}\) spectroscopy. These are theoretical frequency predictions, not measured \(^{229}\mathrm{Th}^{3+}\) laser setpoints.

## Hyperfine-resolved two-photon target

The central nuclear transition frequency in the \(7s_{1/2}\) electronic configuration is reported as \(2,020,408.351(120)\) GHz. The paper predicts the \(7s_{1/2}\) magnetic-dipole hyperfine constants:
- Ground nuclear state: \(A_g=6,111(878)\) MHz.
- Isomer nuclear state: \(A_m=-10,349(1,308)\) MHz.

For \(J=1/2\), the electric-quadrupole contribution vanishes and the hyperfine shift is \(W_F=AK/2\), where \(K=F(F+1)-I(I+1)-J(J+1)\).

The state-specific nuclear resonance target is calculated as

\[
\nu_{2\gamma}(F_i,F_f)=\nu_{N,\mathrm{center}}+W_m(F_f)-W_g(F_i).
\]

The optical frequency sum is compared against this state-resolved target. The frequency residuals should be interpreted alongside the \(\pm12\) GHz uncertainty on each predicted optical line.

## Laser calibration convention

For a selected pathway, let \(\nu_{1,\mathrm{res}}\) be the tabulated first-leg frequency and \(\nu_{2\gamma,\mathrm{target}}\) be the hyperfine-resolved nuclear target. The helper applies a chosen one-photon detuning \(\Delta_1\) and two-photon detuning \(\delta_{2\gamma}\) using

\[
\nu_1=\nu_{1,\mathrm{res}}+\Delta_1,\qquad
\nu_2=\nu_{2\gamma,\mathrm{target}}+\delta_{2\gamma}-\nu_1.
\]

This makes the calibrated sum equal to the state-specific hyperfine target plus the requested two-photon detuning. It explicitly removes the small central-value residual between the rounded tabulated optical-frequency sum and the hyperfine target. For the recommended pathway, the tabulated pair is 0.1495 GHz above the central hyperfine target, so the second laser is adjusted by this residual as well as the counter-offset.

The default 10 GHz one-photon offset is an illustrative setting carried over from EXP-009, not a precision recommendation from the 2026 frequency paper. It is comparable to the source's \(\pm12\) GHz line uncertainty, so actual spectroscopy would be required to locate the line centers.

The module converts each frequency to its corresponding vacuum wavelength. All frequencies are ordinary frequencies, not angular frequencies.

## Run from the existing project root

Extract the ZIP into the root of `thorium229-qccd-nuclear-qubit`, preserving `src` and `tests`.

```powershell
..\.venv\Scripts\python.exe -m th229_qccd.exp010_resonance
..\.venv\Scripts\python.exe -m pytest tests\test_exp010_resonance.py -v
```

Or use:

```powershell
.\run_exp010.ps1
```

Then run the complete project suite:

```powershell
..\.venv\Scripts\python.exe -m pytest -v
```

## Limitations

This is a transparent frequency-budget and calibration model. It does not perform a new relativistic atomic-structure calculation, infer unreported matrix elements, model laser noise, or demonstrate nuclear excitation or a quantum gate. The hyperfine constants and optical line frequencies in the 2026 source are predictions with substantial uncertainties. Correlations between optical-line uncertainties are not specified; the reported quadrature uncertainty for a two-line sum is explicitly only an independent-error illustration.

## Reference

S.-C. Yu, C.-B. Li and L. She, “Prediction of \(I_g,6d_{3/2}\to I_g,7p_{1/2}\), \(I_g,7s_{1/2}\to I_g,7p_{1/2}\) and \(I_g,7p_{1/2}\to I_m,7s_{1/2}\) transition frequencies in \(^{229}\mathrm{Th}^{3+}\) ion,” *Chinese Physics B* **35**, 023701 (2026). https://doi.org/10.1088/1674-1056/ae0016


## Calibration residual correction

The calibrated laser pair is referenced to the hyperfine-resolved two-photon target, not merely to the sum of the rounded optical table entries. For the recommended \(F_i=3\rightarrow F_p=3\rightarrow F_f=2\) route, the tabulated first- plus second-leg frequencies are 0.1495 GHz above the central hyperfine target. The calibration function therefore sets

\[
\nu_1=\nu_{1,\mathrm{res}}+\Delta_1,\qquad
\nu_2=\nu_{2\gamma,\mathrm{target}}+\delta_{2\gamma}-\nu_1.
\]

This removes the nominal residual while applying the requested two-photon detuning. The second laser consequently differs from its rounded tabulated line by the counter-offset plus the baseline residual. This is a central-value frequency-budget correction, not experimental laser calibration; the predicted line uncertainties remain about ±12 GHz.
