# EXP-006 — Single-ion motional dynamics for 229Th3+

## Objective
Quantify the single-ion harmonic-mode length scale, Lamb–Dicke parameter, sideband coupling scale, and a phenomenological motional-heating response for 229Th3+.

## Scope
This is a **single ion / single mode** baseline. It is not yet a multi-ion QCCD normal-mode calculation and does not simulate ion transport.

## Physical inputs
- Neutral 229Th atomic mass: `229.031793027 u` (evaluated nuclide data listing).
- Approximate ion mass: neutral atomic mass minus 3 electron masses. Small ionization binding-energy/c² correction is omitted.
- Nuclear transition energy: `8.355733554021 eV`, reused from EXP-001.
- Single-photon-equivalent wavelength: approximately `148.38218 nm`.

**Important optical geometry caveat:** the 148.382 nm wavelength gives a single-photon wavevector baseline. A two-photon scheme using separate 269.66 nm and 329.91 nm fields has a geometry-dependent effective wavevector `Delta k = k1 ± k2`. Its Lamb–Dicke parameter must be recomputed from the actual beam directions and mode projection. Do not use the single-photon eta as that two-photon value.

## Equations

### Harmonic oscillator
\[
H_m=\hbar\omega_m(a^\dagger a+1/2)
\]

\[
x_{\rm zpf}=\sqrt{\frac{\hbar}{2m\omega_m}}
\]

### Lamb–Dicke parameter
For a single ion and a mode direction unit vector `e_m`:
\[
\eta=|\Delta\mathbf{k}\cdot\mathbf{e}_m|x_{\rm zpf}.
\]
In the single-photon baseline, `|k|=2*pi/lambda`. In a multi-ion mode, multiply by the appropriate mode participation factor.

The small-excursion diagnostic is:
\[
\eta\sqrt{2\bar n+1}\ll1.
\]
The project reports this value without claiming a universal pass threshold.

### Sideband coupling in the first-order Lamb–Dicke approximation
\[
\frac{\Omega_{\rm red}}{\Omega_{\rm carrier}}\approx\eta\sqrt n,\qquad
\frac{\Omega_{\rm blue}}{\Omega_{\rm carrier}}\approx\eta\sqrt{n+1}.
\]

### Mean motional energy
\[
\langle E\rangle=\hbar\omega_m(\bar n+1/2).
\]

## Sensitivity assumptions
The trap frequencies (0.1, 0.5, 1, 3 MHz), mode angles (0, 45, 90 degrees), initial occupations (0, 0.5, 5, 20), and heating slopes (0, 1, 10 quanta/s) are **analyst-selected sweep values**, not measurements of a Th-229 trap.

## QuTiP heating model
A thermal-reservoir Lindblad model uses:
\[
C_-=\sqrt{\gamma(\bar n_{\rm bath}+1)}a,\qquad
C_+=\sqrt{\gamma\bar n_{\rm bath}}a^\dagger.
\]
The bath parameter is phenomenological. Gamma is chosen so the initial `d<n>/dt` equals the selected sensitivity-sweep heating rate. This is not a measured anomalous electric-field noise spectrum.

## Run
From the repository root:
```powershell
..\.venv\Scripts\python.exe -m th229_qccd.exp006_motional
..\.venv\Scripts\python.exe -m pytest -q
```

## Outputs
- `results/EXP-006/motional_summary.json`
- `results/EXP-006/lamb_dicke_sweep.csv`
- `results/EXP-006/lamb_dicke_vs_frequency.png`
- `results/EXP-006/heating_dynamics.csv`
- `results/EXP-006/motional_heating.png`

## QCCD follow-on
A QCCD chain needs a mass-weighted normal-mode matrix, mode participation factors for each ion, and time-dependent electrode-potential transport model. The ideal architectural separation is that transport primarily changes motion while preserving the internal state; actual transport errors must be measured or modelled from a specific trap waveform and field environment.
