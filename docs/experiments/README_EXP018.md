# EXP-018 — Ramsey, Hahn echo and idle coherence

> **Archive note** · Use the [current installation guide](../../README.md#quick-start) for this combined repository. The original add-on commands and verification counts below are historical.

## Scope

The 229Th3+ nuclear-qubit QCCD project must distinguish nuclear
population lifetime, electronic-manifold loss, phase coherence, and
apparent coherence after conditioning on survival. This experiment
extends EXP-014 through EXP-017 without replacing older files.
Requires corrected EXP-013 through EXP-017, NumPy, SciPy and pytest.
No additional packages or laboratory data required.

## Inherited and assumed parameters

- Nuclear relaxation m -> g: gamma_n = ln(2)/1400 s, inherited
  nuclear half-life reference. T1 = 2019.773 s.
- Equal electronic loss of g and m out of selected 7S control
  manifold: gamma_s = 1/0.6 s^-1, inherited sensitivity limit.
  Not the nuclear T1; loss means outside the modeled manifold.
- Idle residual intermediate e decays to g and L with inherited
  1e9/s rate and assumed 50:50 branching.
- Ideal nuclear-only storage case sets gamma_s=0; hypothetical,
  with no mapping or experimental storage claim.
- Mean detuning for finite Ramsey fringes: +5 Hz (illustrative).
- Magnetic proxy: assumed linear coefficient 1e6 Hz/T, RMS 1e-6 T,
  yielding 1 Hz static frequency offset RMS.
- Electric proxy: assumed 0.2 Hz/(V/m), RMS 1 V/m, correlation time
  0.05 s, yielding 0.2 Hz RMS frequency noise.
- Laser reference proxy: 0.6 Hz RMS, 0.2 s correlation time.
- Additional Markov pure dephasing scenario: 0.5/s during free idle.

Those field coefficients, noise spectra, magnitudes and correlation
times are assumptions for sensitivity analysis. They are NOT measured
or calculated Th-229 hyperfine/Zeeman/Stark coefficients. The electric
proxy refers to possible internal frequency variation, not motional
heating. The laser reference term models relative phase evolution in
the rotating reference even when light is off, not laser-induced
population relaxation in the dark. Nuclear relaxation is modeled as
return to g, a simplified branch assumption; it is applied only in
the dark intervals, not in the inherited finite-pulse channels.

## Ideal Ramsey and echo theory

For independent zero-mean Gaussian frequency processes x(t) in
ordinary Hz, phase phi = 2*pi * integral x(t) dt.

Static Gaussian offset: V_R(T) = (2*pi*sigma*T)^2 and V_E(T) = 0.

For stationary Ornstein-Uhlenbeck process, covariance is
sigma^2 exp(-|t-t'|/tau). Its integrated Ramsey phase variance is

V_R(T) = 2 (2*pi*sigma)^2 tau^2 [T/tau - 1 + exp(-T/tau)].

At equal halves h=T/2, half variance v=V_R(h), covariance
c=(2*pi*sigma*tau)^2 [1-exp(-h/tau)]^2.
Echo variance V_E(T)=2(v-c). Variances from independent sources add.
Numerically stable series are used for nearly static noise.

Ideal-pulse coherence envelope, normalized to initial coherence:

C(T) = exp[-(gamma_s + gamma_n/2 + gamma_phi) T - V(T)/2].

With equal electronic loss, survival conditioning removes gamma_s
from the ideal envelope, but not other dephasing or nuclear decay.
This is a mathematical conditional quantity, not a demonstrated
heralded-erasure protocol. For nonexponential decay T2* and echo T2
are defined here as the first 1/e crossing, not fit parameters from
experimental measurements. No finite crossing within the specified
horizon is represented as None. Echo does not reverse loss, nuclear
relaxation or Markov dephasing.

## Finite pulse sequence

Start with perfect logical g (state preparation uncertainty is not
included). Use inherited EXP-017 Ry(pi/2), idle time T, and Ry(-pi/2)
analyzer for Ramsey. Echo additionally inserts Rx(pi) between equal
free intervals. Pulse times 4 ms total for Ramsey and 8 ms for echo
exclude readout; T is free-evolution time only. All pulses inherit
EXP-014/015 square-pulse benchmark, radiative branching and electronic
loss. The idle Markov noise scenario applies only to free evolution.
Drive noise in the pulses is not newly sampled here; finite pulse
noise can be investigated using EXP-015/017 separately.

The idle four-state Lindblad channel is solved exactly for populations
and coherences. Independent phase-noise rotations multiply each
Liouville matrix element with Gaussian factors. For the correlated
echo, let q label the difference of m occupation between row and
column, and A the deterministic half-idle channel. Since phase rotations
commute with A, the averaged channel is (A X A)[q2,q1] multiplied by
exp[-(c*(q1+q2)^2 + (v-c)*(q1^2+q2^2))/2], summing c and v-c across
sources. This is valid for an arbitrary fixed pi-pulse channel X,
including leakage. The two dark intervals are treated as adjacent in
the noise correlation process; pulse dead time and noise during the
pulses are not included. In particular this approximation need not
hold if tau is comparable to or shorter than the pulse duration.
Ideal-pulse envelopes and finite-pulse results are reported separately.

The EXP-016 photon count model is applied after the analyzer. Actual
ground population, reported zero probability, survival, Bloch vector,
purity and plus-state fidelity are distinguished. We report coherence
2*|rho_gm| before analysis, not a fitted fringe contrast, and do not
renormalize the main metric. The conditional coherence is divided by
logical survival. Mean detuning gives Ramsey fringes; echo refocuses
static phase in the ideal limit.

Hypothetical storage cases are envelope-only, not finite gate or
transport simulations. A suitable storage/control transfer and
lifetime validation remain necessary in EXP-019 and later work.

## Run (Windows PowerShell, existing project root)

    ..\.venv\Scripts\python.exe -m pytest tests\test_exp018_coherence.py -v
    ..\.venv\Scripts\python.exe -m th229_qccd.exp018_coherence
    ..\.venv\Scripts\python.exe -m pytest -q

Or use .\run_exp018.ps1 for focused tests and simulation.

Outputs in results/EXP-018:
- coherence_summary.json (parameters, 1/e times, finite-pulse samples)
- coherence_envelopes.csv (ideal envelopes, 0 to 6000 s)
- ramsey_echo_traces.csv (finite-pulse traces, 0 to 1.2 s free idle)

Use --output-dir to choose a different destination. Matching output
filenames are overwritten within the chosen directory.

## Verification

62 focused tests. Expected Windows total: 465 (403 + 62).
Tests cover exact Lindblad comparison, independent OU integration,
correlated Gaussian quadrature, static-refocusing and fast-noise
limits, 1/e times, phase signs, population and trace preservation,
Choi positivity, finite pulses and output files. Local integration
covers EXP-013 through EXP-018; the user's full suite must still run.
These tests verify code under assumptions, not physical device data.

## Remaining work

EXP-019 investigates storage and coherent electronic-state transfer;
subsequent experiments address RB, actual nuclear reset/readout
backaction, sidebands, entangling coupling, recooling without loss of
nuclear coherence, transport, scalability and error correction. Actual
magnetic and electric sensitivities, nonstationary or non-Gaussian
noise, cross-correlated sources, finite-pulse noise and matched
reference-ion comparisons remain open. No fixed terminal experiment
number is imposed.
