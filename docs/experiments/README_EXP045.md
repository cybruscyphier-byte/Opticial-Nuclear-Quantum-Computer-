# EXP-045 — Matched reference-ion performance comparison

> **Archive note** · Use the [current installation guide](../../README.md#quick-start) for this combined repository. The original add-on commands and verification counts below are historical.

The computing candidate remains a **229Th3+ nuclear ground/isomer qubit in a QCCD**.
The reference is a **40Ca+ optical electronic qubit**, not a replacement for thorium
or the separate EPC networking memory. This milestone separates a measured
intrinsic lifetime advantage from simulated active-control and architecture
performance. No prior experiment is modified.

## Windows / PowerShell (project root)

```powershell
Expand-Archive -LiteralPath "$HOME\Downloads\EXP-045-add-on.zip" -DestinationPath . -Force
..\.venv\Scripts\python.exe -m pytest tests/test_exp045_reference_comparison.py -v
..\.venv\Scripts\python.exe -m th229_qccd.exp045_reference_comparison
```

Alternatively run `run_exp045.ps1` from the project root. No new packages.
Requires EXP-018, 021, 022, 037, 039 and their existing transitive dependencies.
CLI: `--samples 32 --seed 229 --output-dir results/EXP-045`.
Writes reference_comparison_summary.json (including complete parameter records
and RB fits), comparison_metrics.csv and matched_rb.csv. All floats use SI
unless a field name indicates another unit. Repeated invocation reproduces
the deterministic sequence sampling for a given seed.

## Provenance and uncertainty

| Input | 229Th3+ | 40Ca+ |
|---|---|---|
| Encoding | Nuclear ground/isomer, active 7S electronic control manifold | Optical electronic S1/2–D5/2 |
| Mass | EXP-006 approximation 3.803135075e-25 kg | Approximation 40 atomic mass units |
| Charge | +3e | +e |
| Wavelength for coupling | 148.382183 nm single-photon-equivalent co-propagating k, EXP-006/008 | Approximate 729 nm optical transition |
| Intrinsic T1 | 1400 s half-life / ln(2) = 2019.773 s | Measured excited-level lifetime 1.168 s |
| Input lower/upper T1 values | 1100/ln(2), 2000/ln(2) s (asymmetric reported bounds) | 1.161, 1.175 s (reported +/-0.007 s) |
| Active idle electronic leakage | 1/0.6 s^-1, EXP-013–018 sensitivity assumption | zero additional leakage, favorable model assumption |
| Driven single-ion erasure | 1/0.6 - ln(0.98)/0.004 s^-1 (EXP-009/013 first-event benchmark proxy) | zero additional leakage assumption |
| Driven MS erasure per ion | 1/0.6 + 10.10 s^-1, EXP-022 two-tone sensitivity model | zero additional leakage assumption |
| Native proxy carrier pi duration | 4 ms benchmark from EXP-009–017, not measured | 20 us illustrative reference speed, not extracted from source |

Published intrinsic lifetime anchors (not measured together):
* “Laser spectroscopy of triply charged 229Th isomer for a nuclear clock”,
  Nature (2024), DOI 10.1038/s41586-024-07296-1:
  https://www.nature.com/articles/s41586-024-07296-1
* P. A. Barton et al., “Precision Measurement of the Lifetime of the
  3d D5/2 state in 40Ca+” (2000), https://arxiv.org/abs/physics/0002026

Their quoted lifetime uncertainties are propagated as endpoint sensitivity
cases, NOT common confidence intervals or device-to-device standard errors.
Calcium T1 relaxation is modelled as return to the chosen logical ground
state; sublevel/decay branching and optical pumping are omitted. All other
parameters are assumptions or earlier theoretical estimates. No claim of
absolute experimental fidelity, measured T2, superiority, or hardware
readiness. A favorable reference loss model is explicitly used; measured
calcium SPAM/control loss is not known here. Measurements of isolated Th
isomer lifetime do not establish nuclear coherence or active control lifetime.

## Comparable protocols

* Same trap secular frequency (1 MHz), initial phonon occupation (.05),
  common electric-field spectrum, shuttle distance/time/path, dwell, cooling
  schedule, preparation and readout assignment error, pulse-area error,
  and common frequency-noise descriptors. Same environmental spectrum
  does NOT imply same heating: use q^2 S_E/(4 m hbar omega). The reference
  field spectrum is selected to give Th 10 quanta/s; both heating rates
  computed independently. Trap frequency held fixed (not identical electrode
  voltage). Symmetric SPAM flips are synthetic; erasures are not assigned
  to logical outcomes.
* Equal-carrier-duration comparison: both pi times 4 ms; entangling durations
  remain species-specific because eta differs. Native-speed sensitivity:
  4 ms versus illustrative 20 us. Equal-fractional-frequency-noise case
  scales RMS frequency noise by the carrier frequency rather than equating
  Hz. Low/stress noise sweeps vary the same inputs for both ions. This is
  not a measured calibration of common magnetic/electric field susceptibility.
* Model uses exact ideal-pulse Ramsey/echo free-idle envelopes with independent
  static Gaussian and OU frequency contributions (EXP-018). Echo is ideal
  and instantaneous; active electronic erasure is present throughout idle.
  Both unconditional and conditional 1/e times are reported. Hypothetical
  Th storage idle omits active 7S loss but has the same noise, no assumed
  write/read access or gates in that storage encoding.
* X/H pulse-area error then amplitude damping, Gaussian phase noise and
  erasure; virtual S is free/ideal. During drive, idle phase/damping is
  approximated as a post-gate channel; no full microscopic EB or calcium
  optical Hamiltonian comparison.
* MS uses selected COM mode for equal-mass chains and phase-space closed
  loop from EXP-022 (g=eta*Omega/2, delta=4g, t=2pi/delta). Different
  projected optical coupling and mass enter eta. Diffusion, residual
  displacement and loop-phase errors enter the Gaussian Schur multiplier;
  per-ion post-gate damping, phase noise and erasure applied. Initial and
  heated eta RMS and conservative 0.3 screening threshold are reported.
  The threshold is a heuristic, not a sharp validity criterion. Other modes,
  off-resonant effects, optical power, micromotion and full driven
  simultaneous Lindblad evolution omitted. Bell fidelity weighted attempt
  rate is a proxy, excludes reset/readout/transport; not heralded Bell rate.
* Transport uses the same prescribed quintic path, mass-dependent oscillator
  displacement and common heating spectrum. Recooling is a phenomenological
  reservoir with matched internal loss/contrast (not a proposed microscopic
  calcium/thorium laser sequence). Phase-corrected and raw fidelity and
  time are reported. Recooling does not erase an unknown nuclear state.
* Average gate fidelity includes survival; conditional fidelity normalizes
  by logical survival (state-independent erasure in this model).
* Full 24 and 11520 Clifford groups and their compiled inverses reuse
  EXP-039. Uniform sampled gate IDs are identical across species within
  each dimension and mode; compiler is identical (H, S, MS). Dependent
  duration and loss follow species; virtual S ideal. 32 random sequences
  per length by default, sequence lengths 0,1,2,4,8,16,32. A single
  transport/recooling operation can be inserted halfway (at m=0 before
  inversion). Independent pre-gate preparation and final classification
  error are matched, expected readout probabilities are computed without
  shot sampling. Per-sequence noises are averaged as independent gate
  channels (NOT a persistent correlated drift trace); spectators idle for
  addressed single gates. Two-ion transport is an independent local
  channel approximation, not a chain transport simulation. Standard errors
  reflect finite sampled sequences only, not experimental uncertainty.
  Conditional fit r=(d-1)(1-p)/d is only a descriptive RB proxy (leakage
  biases survival-weighted curves; no claim of depolarizing-only errors).
  Direct mean Clifford fidelity and survival are included for comparison.
  Identity/no-decay fits may be unidentifiable and are stored as null.

## Remaining checklist work

Matched experimental T2, gates, SPAM, heating, transport and uncertainty are
not available; Ca/reference values other than lifetime are illustrative.
Logical error rate is explicitly null (EXP-047 needs comparable codes and
physical faults). No conclusion about which hardware is better overall.
EXP-046 will add correlated environmental uncertainty and robustness;
EXP-047 logical compatibility; EXP-048 scalable zoning/scheduling;
EXP-049 integrate workflows, cooling and reset; EXP-050 consolidate
simulation evidence and outstanding physical validation.
