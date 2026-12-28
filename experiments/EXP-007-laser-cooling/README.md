# EXP-007 — Laser Cooling and Motional-State Preparation

## Objective
Study how reducing the mean phonon occupation of one trapped-ion harmonic
mode changes the Lamb–Dicke RMS parameter and first-order sideband coupling
estimates.

## Model
The mean occupation follows

\[
\frac{d\bar n}{dt}=-\gamma_c(\bar n-\bar n_{\rm target}),
\qquad
\bar n(t)=\bar n_{\rm target}
+(\bar n_0-\bar n_{\rm target})e^{-\gamma_c t}.
\]

A QuTiP Lindblad simulation represents coupling to a phenomenological
thermal reservoir with target occupation `n_target`. This is a generic
damping model, not a detailed laser-ion interaction calculation.

The thermal RMS Lamb–Dicke parameter is

\[
\eta_{\rm RMS}=\eta\sqrt{2\bar n+1}.
\]

The first-order thermal sideband estimates are
`Omega_red/Omega_carrier ≈ eta*sqrt(nbar)` and
`Omega_blue/Omega_carrier ≈ eta*sqrt(nbar+1)`.

## Run
From the project root in PowerShell:

```powershell
..\\.venv\\Scripts\\python.exe -m th229_qccd.exp007_cooling
```

## Outputs
- `results/EXP-007/cooling_summary.json`
- `results/EXP-007/cooling_dynamics.csv`
- `results/EXP-007/cooling_dynamics.png`
- `results/EXP-007/cooling_sideband_metrics.csv`

## Assumptions and limitations
The 1 MHz trap frequency, initial occupation 20, target occupation 0.05,
cooling rates 0.5–5 s⁻¹, and reference eta are illustrative sensitivity
inputs. They are not measurements from a thorium QCCD device. This model
does not establish a real laser-cooling transition or include detuning,
saturation, recoil, branching ratios, multiple modes, or transport.
The EXP-006 single-photon-equivalent wavelength simplification is retained
only as a reference eta; a real two-photon geometry needs its own effective
wave-vector calculation.
