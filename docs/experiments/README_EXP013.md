# EXP-013 — Three-level electron-bridge dynamics

> **Archive note** · Use the [current installation guide](../../README.md#quick-start) for this combined repository. The original add-on commands and verification counts below are historical.

## Purpose

EXP-013 moves beyond the effective two-level approximation and explicitly retains the intermediate electronic state in the proposed two-colour thorium-229 electron-bridge pathway.

The three coherent states are:

\[
|g\rangle=|{}^{229g}\mathrm{Th}^{3+},7S_{1/2}\rangle,\quad
|e\rangle=|{}^{229g}\mathrm{Th}^{3+},7P_{1/2}\rangle,\quad
|m\rangle=|{}^{229m}\mathrm{Th}^{3+},7S_{1/2}\rangle.
\]

This is the pathway described in the electron-bridge two-photon spectroscopy proposal by Zaheer et al. (2025): start in the metastable electronic \(7S_{1/2}\) state with the nuclear ground state, use \(7P_{1/2}\) as the intermediate, and reach the nuclear-isomer \(7S_{1/2}\) state. The proposal estimates a \(\sim10\) GHz one-photon detuning, a minimum \(\pi\)-pulse duration around 4 ms, and a 0.6 s electronic-state coherence/lifetime limit.

## Rotating-frame Hamiltonian

The basis order is \((|g\rangle,|e\rangle,|m\rangle)\). The rotating-frame Hamiltonian divided by \(\hbar\) is

\[
H/\hbar=
\begin{pmatrix}
0 & \Omega_{269}/2 & 0\\
\Omega_{269}/2 & -\Delta & \Omega_{330}/2\\
0 & \Omega_{330}/2 & -\delta
\end{pmatrix},
\]

where \(\Delta=2\pi\Delta_1\) is the one-photon angular detuning and \(\delta=2\pi\delta_{2\gamma}\) is the two-photon angular detuning. All Hamiltonian entries are angular frequencies (rad/s).

The effective far-detuned coupling is calibrated using the leading-order relation

\[
\Omega_{\mathrm{eff}}\simeq
\frac{\Omega_{269}\Omega_{330}}{2\Delta}.
\]

The 4 ms benchmark gives \(\Omega_{\mathrm{eff}}=\pi/(4\,\mathrm{ms})\). The equal-Rabi matching condition from EXP-011 sets \(\Omega_{269}=\Omega_{330}\), yielding a single-photon drive scale of approximately \(9.93\times10^6\) rad/s at a 10 GHz one-photon detuning. This is an inferred model drive scale, not an independent laser-intensity or dipole-matrix calculation.

## Dissipation and numerical method

The coherent three-state amplitudes are propagated with a non-Hermitian no-jump generator,

\[
\frac{d|\psi\rangle}{dt}
=
\left[-iH/\hbar-\frac12
\operatorname{diag}(\gamma_{7S},\Gamma_{7P},\gamma_{7S})
\right]|\psi\rangle .
\]

Here:
- \(\Gamma_{7P}\) is the model intermediate-state spontaneous-emission rate.
- \(\gamma_{7S}=1/(0.6\,\mathrm{s})\) represents leakage from the two logical \(7S\) electronic states.

The code computes the exact constant-Hamiltonian evolution via eigendecomposition and analytically integrates the no-jump populations. It therefore avoids numerically stepping through the 10 GHz optical detuning over a millisecond-scale pulse.

The cumulative first-event probabilities are

\[
P_{\mathrm{sc}}(t)=\Gamma_{7P}\int_0^t |c_e(t')|^2\,dt',
\]

\[
P_{7S}(t)=\gamma_{7S}\int_0^t
\left(|c_g(t')|^2+|c_m(t')|^2\right)dt'.
\]

Together with the three unnormalized no-jump populations, these event probabilities sum to one.

## Decay-rate scenarios

The nominal intermediate lifetime scale is 1 ns, corresponding to \(\Gamma_{7P}=10^9\,\mathrm{s}^{-1}\). This is an approximate electronic-state lifetime scale cited in the 2023 \(^{229}\mathrm{Th}^{3+}\) electron-bridge preparation proposal. The package also evaluates a lower \(3\times10^8\,\mathrm{s}^{-1}\) comparison scenario. The latter is a sensitivity case, not a claim that the complete \(7P_{1/2}\) total decay rate is known to that value.

The 2025 proposal reports a spontaneous-emission probability around 2% per \(\pi\) pulse in its parameter comparison. EXP-013 compares the calculated first-event probability with that benchmark; it does not claim an exact reproduction because the sources, linewidth assumptions, and simplified decay model are not identical.

## Important modelling limitations

This is a reduced three-state coherent model with absorbing first-event channels, not a branching-resolved Lindblad simulation of every electronic decay path.

In particular:
- spontaneous emission is treated as removal from the coherent no-photon trajectory;
- post-emission return to \(7S\) and subsequent re-excitation are not modelled;
- branching fractions into other electronic states are not resolved;
- the 1 ns intermediate lifetime is approximate;
- the 0.6 s \(7S\) lifetime is a phenomenological leakage limit;
- hyperfine and polarization factors are inherited as motivation from EXP-010 to EXP-012, but the full magnetic-sublevel manifold is not included in this Hamiltonian;
- laser ramps, intensity noise, phase noise, and motional sidebands are not included.

The model is not experimental evidence and does not demonstrate a nuclear-qubit gate.

## Run from the existing project root

Extract the ZIP into the root of `thorium229-qccd-nuclear-qubit`, preserving `src` and `tests`.

```powershell
..\.venv\Scripts\python.exe -m th229_qccd.exp013_three_level
..\.venv\Scripts\python.exe -m pytest tests\test_exp013_three_level.py -v
```

Or use the helper script:

```powershell
.\run_exp013.ps1
```

Then run the full project suite:

```powershell
..\.venv\Scripts\python.exe -m pytest -v
```

## References

1. M. H. Zaheer et al., “Quantum metrology algorithms for dark matter searches with clocks,” *Phys. Rev. A* **111**, 012601 (2025). DOI: https://doi.org/10.1103/PhysRevA.111.012601. Relevant discussion: Sec. IV, Fig. 4 and Table I.
2. “Scheme for the excitation of thorium-229 nuclei based on electronic bridge excitation,” *Nuclear Science and Techniques* (2023). DOI: https://doi.org/10.1007/s41365-023-01169-4. Used only for an approximate 1 ns \(7P_{1/2}\) lifetime scale; it discusses a different preparation/excitation protocol.
3. S.-C. Yu, C.-B. Li, and L. She, *Chinese Physics B* **35**, 023701 (2026). DOI: https://doi.org/10.1088/1674-1056/ae0016.
