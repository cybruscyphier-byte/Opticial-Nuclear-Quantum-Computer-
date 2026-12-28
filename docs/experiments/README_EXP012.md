# EXP-012 — Polarization selection rules and hyperfine angular factors

> **Archive note** · Use the [current installation guide](../../README.md#quick-start) for this combined repository. The original add-on commands and verification counts below are historical.

## Purpose

EXP-012 adds angular-momentum selection rules and magnetic-sublevel factors to the selected two-colour electron-bridge model. It uses the Wigner-Eckart theorem and Wigner 3-j symbols to identify which spherical polarization components can couple the selected hyperfine states.

## Selected pathway

\[
|{}^{g}7S_{1/2},F=3,M_F=\pm2\rangle
\rightarrow
|{}^{g}7P_{1/2},F=3,M_F=\pm3\rangle
\rightarrow
|{}^{m}7S_{1/2},F=2,M_F=\pm2\rangle.
\]

The 269 nm leg is the ordinary \(7s_{1/2}\rightarrow7p_{1/2}\) E1 transition. The approximately 330 nm EB leg is modelled by its effective rank-1, E1-like operator in hyperfine \(F\)-space, as used in the 2026 article's Wigner-Eckart treatment of the EB matrix element.

**Scope note:** The 2026 article's abstract also describes a separate \(6d_{3/2}\rightarrow7p_{1/2}\rightarrow m7s_{1/2}\) route. This experiment specifically addresses the 269 nm \(7s_{1/2}\rightarrow7p_{1/2}\) plus 330 nm EB pair and Table VIII matching pathway used by EXP-011; it does not substitute the separate 6d optical line.

## Rank-1 selection rules

For a rank-1 dipole-like operator:
- \(\Delta F=0,\pm1\), except \(F=0\leftrightarrow F'=0\).
- \(\Delta M_F=q\), where \(q=-1,0,+1\).
- \(q=+1\) is \(\sigma^+\), \(q=0\) is \(\pi\), and \(q=-1\) is \(\sigma^-\), relative to the chosen quantization axis.
- The ordinary E1 leg changes parity. The effective EB leg is treated as E1-like between the odd-parity \(7p\) and even-parity \(7s\) manifolds.

The Wigner-Eckart form used for the angular dependence is

\[
\langle F_f M_f|T^{(1)}_q|F_i M_i\rangle
=(-1)^{F_f-M_f}
\begin{pmatrix}
F_f&1&F_i\\
-M_f&q&M_i
\end{pmatrix}
\langle F_f\|T^{(1)}\|F_i\rangle.
\]

The code returns the Wigner 3-j coefficient and its square. The squared 3-j coefficient is only the magnetic-sublevel angular factor; a complete line strength also requires the squared reduced hyperfine matrix element. EXP-012 does not recalculate the reduced E1 or EB matrix elements from EXP-011.

## Selected branch results

For the positive-\(M_F\) branch:
- 269 nm: \(F=3,M_F=+2\rightarrow F'=3,M_F=+3\), so \(q=+1\) (\(\sigma^+\)); \(|3j|^2=1/28\).
- 330 nm EB: \(F'=3,M_F=+3\rightarrow F_m=2,M_F=+2\), so \(q=-1\) (\(\sigma^-\)); \(|3j|^2=1/7\).

For the negative-\(M_F\) branch, the polarizations reverse:
- 269 nm uses \(q=-1\) (\(\sigma^-\)).
- 330 nm EB uses \(q=+1\) (\(\sigma^+\)).

In both branches the absorbed-photon spherical components sum to \(q_{\mathrm{total}}=0\). The two legs therefore require opposite circular polarization components for the selected branch in the ideal quantization-axis description.

For the positive branch, other 269 nm polarization components from \(F=3,M_F=+2\) to the \(F'=3\) manifold are also allowed:
- \(q=-1\) to \(M_F'=+1\): \(|3j|^2=5/84\).
- \(q=0\) to \(M_F'=+2\): \(|3j|^2=1/21\).
- \(q=+1\) to \(M_F'=+3\): \(|3j|^2=1/28\).

The selected EB step starts from the stretched intermediate state \(F'=3,M_F'=+3\). Only \(q=-1\) reaches \(F_m=2\), because the other \(q\) values would require final \(M_F\) outside the \(F_m=2\) manifold.

## Implementation

The module implements the integer-angular-momentum Wigner 3-j factorial sum directly with Python's standard library. Since all total \(F\) values in the selected half-integer \(I\), \(J\) manifolds are integers, no additional angular-momentum package is needed.

The model does not include:
- laser-beam propagation vectors or projection of laboratory polarization vectors onto the quantization axis;
- magnetic-field-induced state mixing or polarization impurity;
- reduced hyperfine matrix elements or absolute Rabi frequencies;
- off-resonant coupling to other hyperfine levels;
- intermediate-state decay or a full multilevel Lindblad model.

The EB angular treatment is a rank-1 effective-operator approximation consistent with the source's use of E1 and the Wigner-Eckart theorem. A full EB matrix element still depends on the nuclear M1 coupling and electronic-state mixing described in the source paper.

## Run from the existing project root

Extract this ZIP into the root folder `thorium229-qccd-nuclear-qubit`, preserving the `src` and `tests` paths.

```powershell
..\.venv\Scripts\python.exe -m th229_qccd.exp012_polarization
..\.venv\Scripts\python.exe -m pytest tests\test_exp012_polarization.py -v
```

Or run the helper:

```powershell
.\run_exp012.ps1
```

Then run the full project suite:

```powershell
..\.venv\Scripts\python.exe -m pytest -v
```

## References

1. S.-C. Yu, C.-B. Li, and L. She, “Prediction of \(I_g,6d_{3/2}\rightarrow I_g,7p_{1/2}\), \(I_g,7s_{1/2}\rightarrow I_g,7p_{1/2}\), and \(I_g,7p_{1/2}\rightarrow I_m,7s_{1/2}\) transition frequencies in \(^{229}\mathrm{Th}^{3+}\) ion,” *Chinese Physics B* **35**, 023701 (2026). https://doi.org/10.1088/1674-1056/ae0016
2. C. Foot, *Atomic Physics*, Oxford University Press, sections on angular momentum and the Wigner-Eckart theorem.
