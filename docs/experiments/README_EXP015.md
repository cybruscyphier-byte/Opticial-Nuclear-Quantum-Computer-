# EXP-015 — Laser noise and nuclear-qubit gate robustness

> **Archive note** · Use the [current installation guide](../../README.md#quick-start) for this combined repository. The original add-on commands and verification counts below are historical.

## Purpose

Extend the EXP-014 four-state electron-bridge Lindblad model for the
229Th3+ QCCD nuclear-qubit project. This experiment tests how uncertain
laser intensities, optical phases, and residual two-photon detuning
affect single-qubit X-gate performance. It does not establish a measured
laser-noise spectrum, actual gate fidelity or experimental feasibility.

Requires EXP-013 and EXP-014, NumPy, SciPy, Python 3.10+ and pytest.
No changes to existing modules or earlier README files. Uses the same
default 4 ms pulse, 10 GHz intermediate detuning, 50% ground-return
branching assumption and electronic decay rates as EXP-014.

## Noise model

All noise settings are hypothetical sensitivity inputs.

- Slow intensity noise: one positive, unit-mean lognormal multiplicative
  factor per laser per shot. Given fractional RMS coefficient of variation
  c, set s=sqrt(log(1+c^2)), I/I0=exp(s*z-s^2/2), z standard normal.
  The optical Rabi angular frequency is multiplied by sqrt(I/I0).
  An optional correlation coefficient applies to the underlying Gaussian
  log-intensity variables, not directly to the intensity factors.
- Slow optical phase uncertainty: independent by default, zero-mean
  Gaussian offsets (radians) on both absorbed-photon legs, relative to
  the ideal gate phase reference. Optional correlation is supported.
  H_eg and H_me acquire positive complex phase factors and their
  Hermitian conjugates the opposite phase. The effective transition
  phase is the **sum** of those two phases.
- Slow residual two-photon detuning: Gaussian offset in ordinary Hz,
  converted to angular units in H_mm. Intermediate detuning is held
  fixed; this represents a residual sum-frequency offset (e.g. on
  the second laser alone). It is not a model of two full correlated
  laser frequency spectra.
- A separate fast-dephasing sensitivity case uses EXP-014's phenomenological
  pure logical dephasing collapse operator. Its rate is not inferred
  from an optical linewidth, and this case is not a simulation of
  a time-resolved laser phase trajectory.

The nominal pulse duration and optical drive calibration are fixed across
shots. The model does not recalibrate the pulse to hide the noise.
The full intermediate-state Hamiltonian retains differential light shifts
from unequal drive strengths. Each shot uses the same decay branching and
leakage model. The complete four-state density-matrix channel is computed
using a constant-generator matrix exponential; the ensemble is an average
of those channels, including the absorbing reservoir.

## Metrics and uncertainty

The code averages the target-state overlaps over the six logical Pauli
eigenstates using the ideal fixed-phase X gate. This equals the uniform
pure-qubit-input average, with zero overlap for leakage. This quantity
is not postselected and not the same as population transfer from |g>.
The plus-input coherence and purity are calculated on the ensemble
density matrix, not from averages of conditional magnitudes.

The default 256 Monte Carlo shots use seed 229. Common random numbers
are reused across scenarios to aid comparisons. The output gives the
standard error of the mean per-shot fidelity and the 5th/95th percentiles
of that fidelity distribution. It does not include uncertainty in the
physical model. Noise-free cases are deterministic; sampling error is
zero up to numerical roundoff. Use --samples and --seed to explore
sampling convergence. A fixed reference X without shot-specific phase
correction is used. Phase-only errors may leave population transfer
unchanged while degrading this gate metric.

Cases: baseline, 1%/5% intensity CV on each laser, 0.10/0.30 rad
phase RMS on each laser, 10/50 Hz residual frequency RMS, combined
5% intensity + 0.10 rad phase + 10 Hz residual detuning, and separate
10/s extra pure-dephasing proxy.

## Run on Windows from the existing project root

    ..\.venv\Scripts\python.exe -m pytest tests\test_exp015_laser_noise.py -v
    ..\.venv\Scripts\python.exe -m th229_qccd.exp015_laser_noise
    ..\.venv\Scripts\python.exe -m pytest -q

Or use .\run_exp015.ps1. Output is written to results/EXP-015:
- laser_noise_summary.json (parameters, numerical metrics)
- laser_noise_sweep.csv (scenario comparisons)

Optional command for a larger ensemble:

    ..\.venv\Scripts\python.exe -m th229_qccd.exp015_laser_noise --samples 2048 --seed 229

Use --output-dir to write elsewhere. Existing outputs in that directory
with matching names will be overwritten.

## Verification and limitations

36 EXP-015 tests (including ideal phase-angle analytic checks,
noiseless EXP-014 comparison, channel positivity/trace conservation,
ensemble linearity, variance, correlation, and output file checks).
116 tests passed locally when combined with EXP-013 and EXP-014.
Expected full Windows integration total: 303, assuming the previous
267-test baseline is unchanged.

The model does not resolve intra-pulse colored noise, a measured
laser power spectral density, polarization drift, pulse shaping,
off-resonant hyperfine spectator levels, motional coupling, or
electronic storage/control mapping. The decay inputs and selected
branching rates remain uncertain. No experimental quantum-gate
demonstration is claimed.

## References

- EXP-013 and EXP-014 project documentation, inherited Hamiltonian,
  decay model and literature benchmarks.
- General trapped-ion control context: see
  Compact Ion-Trap Quantum Computing Demonstrator, PRX Quantum 2,
  020343 (2021), https://doi.org/10.1103/PRXQuantum.2.020343
  (general phase-noise discussion, not Th-229 noise data).
