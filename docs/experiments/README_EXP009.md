# EXP-009 — Off-resonant two-photon electron-bridge dynamics

> **Archive note** · Use the [current installation guide](../../README.md#quick-start) for this combined repository. The original add-on commands and verification counts below are historical.

This add-on extends EXP-008 by modelling effective two-photon nuclear excitation in \(^{229}\mathrm{Th}^{3+}\).

## Proposed pathway

\[
|{}^{g}7S_{1/2}\rangle
\longrightarrow
|{}^{g}7P_{1/2}\rangle
\longrightarrow
|{}^{m}7S_{1/2}\rangle .
\]

The 2025 proposal describes a far-detuned \(7P_{1/2}\) intermediate state, which is not appreciably populated at sufficiently low Rabi frequencies. The second step is enhanced because the isomeric \(7S_{1/2}\) state contains a small \(8S_{1/2}\) admixture (estimated amplitude about \(10^{-5}\)). This package does not calculate that mixing or derive electronic dipole matrix elements.

## Published proposal benchmarks

Zaheer et al., *Physical Review A* **111**, 012601 (2025), DOI https://doi.org/10.1103/PhysRevA.111.012601, gives:
- UV wavelengths around 270 nm and 330 nm.
- One-photon detuning from the intermediate state around 10 GHz.
- Minimum \(\pi\)-pulse duration around 4 ms.
- Coherence-time limit from the metastable electronic \(7S_{1/2}\) state around 0.6 s.
- Spontaneous-emission probability per pulse around 0.02.

The 269.66 nm and 329.91 nm values are carried forward from EXP-008 and the paper's level diagram. They are rounded diagram values, not exact laser setpoints. The program reports their nominal energy-sum mismatch against the EXP-001 reference; it does not claim exact resonance.

The \(7P_{1/2}\) lifetime is of order 1 ns in the spectroscopy literature. The package uses 1 ns only as an explicitly approximate scale to infer an equivalent time-averaged virtual-state population from the published scattering benchmark.

## Model

The logical nuclear pair is represented by

\[
H_{\mathrm{eff}}/\hbar =
\frac{\Omega_{\mathrm{eff}}}{2}\sigma_x+
\frac{\delta}{2}\sigma_z,\qquad
\delta=2\pi\Delta f_{2\gamma}.
\]

The effective Rabi frequency is calibrated from the approximately 4 ms resonant \(\pi\)-pulse benchmark, not derived from unprovided transition matrix elements.

The code:
1. Computes nominal single-photon energies and the two-photon sum mismatch.
2. Converts the 4 ms \(\pi\)-pulse benchmark into an effective angular Rabi frequency.
3. Calculates ideal excitation probability versus two-photon detuning.
4. Inverts the published scattering benchmark to estimate the average virtual \(7P\) population using \(P_{\mathrm{sc}}=1-\exp(-P_{\mathrm{virt}}t/\tau_{7P})\).
5. Runs a QuTiP model with a phenomenological loss channel representing the 0.6 s electronic coherence-time limit.

**Important:** The virtual-state population is inferred from the published scattering benchmark; it is not an independent prediction. The 0.6 s value is an electronic-state limit, not a measured nuclear-qubit \(T_1\) or \(T_2\).

## Run from the existing project root

Extract the ZIP into `thorium229-qccd-nuclear-qubit`, preserving the `src` and `tests` paths.

```powershell
..\.venv\Scripts\python.exe -m th229_qccd.exp009_electron_bridge
..\.venv\Scripts\python.exe -m pytest tests\test_exp009_electron_bridge.py -v
```

Or run the helper:

```powershell
.\run_exp009.ps1
```

Then run the full test suite:

```powershell
..\.venv\Scripts\python.exe -m pytest -v
```

## Scope and limitations

This is a reduced theoretical model, not an experimental result. It is not a full multilevel atomic calculation, a first-principles electron-bridge matrix-element calculation, or a demonstration of nuclear-qubit gates. Future work should include hyperfine-resolved levels, source-verified transition matrix elements, polarization and beam geometry, laser phase/intensity noise, and detailed decay channels.

## References

1. M. H. Zaheer et al., “Quantum metrology algorithms for dark matter searches with clocks,” *Phys. Rev. A* **111**, 012601 (2025). https://doi.org/10.1103/PhysRevA.111.012601
2. A. G. Radnaev, C. J. Campbell, and A. Kuzmich, “Observation of the 717-nm electric quadrupole transition in triply charged thorium,” *Phys. Rev. A* **86**, 060501(R) (2012). https://doi.org/10.1103/PhysRevA.86.060501
3. S.-C. Yu, C.-B. Li, and L. She, “Prediction of transition frequencies in \(^{229}\mathrm{Th}^{3+}\) ion,” *Chinese Physics B* (online 2026). https://doi.org/10.1088/1674-1056/ae0016
