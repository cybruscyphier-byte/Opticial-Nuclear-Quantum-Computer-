# EXP-029 — Correlated phase-noise mitigation

> **Archive note** · Use the [current installation guide](../../README.md#quick-start) for this combined repository. The original add-on commands and verification counts below are historical.

## Purpose

Extend EXP-027/028's 229Th3+ nuclear-qubit QCCD/EPC register handoff
research with an explicit correlated phase-noise model, classical
reference phase tracking and echo/dynamical decoupling sensitivity.
Compare Ramsey (no refocusing), Hahn echo, CPMG and Uhrig-style (UDD)
pulse timings. Test how pulse count, imperfect pulses, timing error,
reference latency, reference noise and shared optical phase affect
Bell and larger GHZ registers.

The numerical parameters are illustrative, not calibrated nuclear
device measurements. A physical pilot that senses the same optical
phase without observing or disturbing the unknown nuclear state is
an assumed resource. No experimental feedback hardware, pulse-level
closed-loop controller, dynamical-decoupling gate calibration, physical
cavity herald or experimental entanglement witness is established.
Requires EXP-018, EXP-027/028 and their dependencies. Earlier modules
and project README are not modified.

## Frequency and phase model

For n qubits, each longitudinal frequency offset is a common Gaussian
component plus an independent per-qubit Gaussian component. For each
ordinary-Hz process, use EXP-018's FrequencyNoise model:
C(t,t')=sigma_Hz^2 exp(-|t-t'|/tau) (stationary Ornstein-Uhlenbeck)
or a constant random offset per run when tau=None. Convert from Hz
to angular frequency with 2*pi. Default common rms=0.5 Hz, tau=0.5 s;
independent rms=0.2 Hz, tau=0.1 s. Separate shared optical endpoint
phase is zero-mean Gaussian, rms 0.12 rad; it is not refocused by
pulses before the endpoint. These numbers are sensitivity assumptions.
A background amplitude damping and Markov dephasing channel uses
EXP-025 Memory default T1=2019.773 s and Tphi=10 s; the latter is
assumed, not measured. This background describes additional uncancelled
noise rather than fitting the same OU terms.

Define toggling y(t)=+1 initially and alternate sign after ideal
pi pulses. CPMG pulse centers in fractional free evolution are
(j-1/2)/m; UDD centers sin^2(pi*j/(2m+2)). One CPMG pulse is Hahn echo.
An optional common shift of pulse positions models timing error.
Known odd pulse parity is removed in an ideal Pauli frame; no extra
physical correction pulse is charged. Neither pulse axes nor
systematic coherent underrotation are simulated microscopically.

The active free-sensitive duration defaults to 0.1 s. Insert each
pulse as a physical interval of 4 ms with zero longitudinal sensitivity
(i.e. a simplified blind window, not a finite-pulse Hamiltonian).
The OU clock continues over these gaps so correlations across gaps
are included. Pulse windows contribute background decoherence and
effective independent depolarizing errors. A nonzero per-pulse
depolarizing probability d combines as d_total=1-(1-d)^m. Default
d=0.001 per qubit per pulse; sensitivity 0.02. This is probability of
mixing with maximally mixed state, not a measured Pauli error rate.
Assume no pulse-induced erasure. Real control may have correlated
errors, recoil, leakage, detuning response and noise inside pulses;
those are not modeled. Free-duration comparisons report actual wall
duration including pulses; the separate pulse-budget sweep fixes wall
duration at 132 ms and shortens free duration as pulse count increases.

## Exact covariance evaluation

For two signed phase filters y1 and y2, use

    Cov(phi1,phi2) = (2*pi)^2 integral integral y1(t)y2(s) C(t,s) dt ds.

Split the union of filter boundaries into adjacent disjoint cells.
The exact same-cell integrated variance uses EXP-018 phase_variance.
For nonoverlapping cells with durations a,b and gap g:

    Cov = (2*pi*sigma_Hz)^2 tau^2 (1-exp(-a/tau))
          * (1-exp(-b/tau)) * exp(-g/tau).

Signed sums give the covariance for arbitrary overlapping filters.
For static offsets use the product of signed areas directly. The
implementation uses stable expm1 and weighted sums. This evaluates
integrated Gaussian variables without stochastic time stepping.
Focused tests compare with EXP-018 Ramsey and zero-pulse-width Hahn
echo for static, fast and slow OU noise; and independently with
quadrature for overlapping delayed filters.

## Classical phase tracking

Data common phase S = integrated common frequency + shared endpoint
optical phase. A classical reference pilot P integrates nominal
toggling filter over the same duration ending latency_s earlier
than the data endpoint, plus a reference optical phase with the same
rms and correlation rho with the data optical phase, plus independent
Gaussian readout error. Default latency 5 ms, readout rms 0.025 rad,
optical correlation 0.995 (optimistic sensitivity assumption, not a
measured correlation). Pilot is assumed available by the final
correction boundary, with zero extra feedback processing time.
Its filter is nominal even in a shifted-pulse sensitivity case.
The optical correlation is explicit and independent of latency in
this model, not a derived optical path transfer function.

Apply correction -g*P to every destination qubit. Three modes:
off (g=0), unity (g=1) and optimal linear gain g=Cov(S,P)/Var(P)
(or zero if pilot variance zero). No use of future pilot information,
hidden source truth or quantum-state measurement. The optimal gain
uses the exact assumed covariance, not learned calibration.
Residual common phase variance is

    V_res = Var(S)+g^2 Var(P)-2g Cov(S,P).

Independent per-qubit frequency noise is not corrected by a common
pilot. For ideal pure GHZ phase-only noise,

    normalized_coherence = exp[-(n^2 V_res + n V_independent)/2].

This makes the n^2 collective-phase sensitivity explicit, compared
with n scaling of independent phase noise. Gaussian sampling of
the integrated joint phase and summed independent phase verifies
this analytical result (20,000 samples per case, seed 2901).
This sampling is not time-domain feedback simulation. Monte Carlo
standard errors quantify numerical sampling, not hardware uncertainty.

## Handoff integration

Use EXP-028 SchedulerModel's prior-conditioned resource mixture from
the actual EXP-024 link Gram channel, then local teleportation errors
and data waiting, for a representative age=1 slot (55 ms) and wait=1
slot. Same representative ages and wait for every qubit. The input
handoff model has no previous common endpoint phase; add it here only
once. This standardized conditional handoff is NOT a new repeat of
EXP-028's full scheduling workload or 32-qubit scaling result.
A protection/noise block follows the modeled handoff. The local
channel composes existing teleportation noise with the extra
amplitude damping, background and independent OU dephasing,
and effective depolarization. The common residual phase is applied
using EXP-027's analytic GHZ and register reference-channel formulas.
Metrics for ideal GHZ input (without handoff errors) are also reported.
Full-delivery probability is unchanged by the modeled protection
block (no additional erasures assumed), and uses EXP-028's prior
independent outcome probability for the already available resources.
It does not include an inventory availability probability, timeout or
the complete scheduler workflow. Unconditional handoff overlap is
that probability times conditional GHZ overlap.

Report GHZ fidelity, normalized coherence, reference entanglement
fidelity against the identity register channel, average register
fidelity, independent/common variances, residual sigma, gain, actual
elapsed time and pulse count/error. 16- and 32-qubit results use
analytical tensor-product channels and common Gaussian phase, not a
full trapped-ion many-body or error-correcting simulation. A GHZ
overlap above 0.5 is a modeled witness of nonbiseparability for a
normalized target-aligned state, not experimental verification.

## Representative simulation outcomes

Default four-qubit conditional handoff GHZ overlap without this
additional noise block is 94.59%. With the 0.1 s free phase window:

| Policy | Residual common rms phase | Conditional GHZ overlap |
|---|---:|---:|
| Ramsey | 0.326853 rad | 67.45% |
| Hahn echo | 0.133455 rad | 86.58% |
| CPMG 4 | 0.121260 rad | 86.72% |
| Tracking only | 0.029184 rad | 91.52% |
| Hahn echo + tracking | 0.028879 rad | 92.01% |
| CPMG 4 + tracking | 0.028696 rad | 91.15% |
| CPMG 4 + tracking, 2% pulse depolarization | 0.028696 rad | 73.18% |

Nominal echo plus tracking provides the best nominal four-qubit
handoff GHZ overlap among the tested policies with a fixed 0.1 s
free window. More pulses suppress some phase error but also add
depolarization and wall time. In the fixed 132 ms pulse-budget
sweep, one-pulse echo + tracking outperforms the higher pulse counts.
This does not establish a universally optimal pulse count;
different spectra or actual control errors change the result.

| Register size | Ramsey | Hahn echo + tracking |
|---:|---:|---:|
| 2 | 86.89% | 95.94% |
| 4 | 67.45% | 92.01% |
| 8 | 50.00% | 84.60% |
| 16 | 47.67% | 71.83% |
| 32 | 45.46% | 54.46% |

Values above are conditional GHZ overlap in the representative
handoff, not deterministic register transfer. Echo+tracking at 32
qubits reduces, but does not eliminate, correlated phase errors.
The extra noise block lowers overlap relative to bare handoff.
The 32-qubit result must not be compared directly to EXP-028's
random scheduler workload. Pilot correlation, phase noise and pulse
errors remain uncertain. Real pilot sensing/control may not achieve
the modeled gain. No statistical uncertainty of the physical model
parameters is claimed, beyond explicit sensitivity scenarios.

## Run from project root, Windows PowerShell

    Expand-Archive -LiteralPath "$HOME\Downloads\EXP-029-add-on.zip" -DestinationPath . -Force
    ..\.venv\Scripts\python.exe -m pytest tests\test_exp029_phase_mitigation.py -v
    ..\.venv\Scripts\python.exe -m th229_qccd.exp029_phase_mitigation

Or run run_exp029.ps1 (focused tests then simulation). 103 focused
tests and 1193 locally available integration tests passed.
Expected cumulative Windows total 1380 if prior expected 1277 tests
remain installed. Full Windows project not run here. An installed
anyio pytest plugin emitted an unrelated deprecation warning.

Outputs in results/EXP-029 (override --output-dir):
- phase_summary.json
- phase_cases.csv
- phase_size_sweep.csv
- pulse_budget_sweep.csv
- pilot_latency_sweep.csv

17 noise/control cases, 35 size/policy rows, 10 fixed-budget pulse
cases, and 8 pilot latency cases. Use --samples and --seed for the
Gaussian sampling comparison. Re-running replaces matching outputs
only, not earlier results.

## Research context and roadmap

General dynamical decoupling and noise filtering are established
research, for example Uys, Biercuk and Bollinger,
"Optimized Noise Filtration through Dynamical Decoupling,"
https://arxiv.org/abs/0904.0036 (2009), model-qubit ion experiments
not performed on thorium. The present calculations do not reproduce
that experiment or establish hardware parameters.

EXP-030: Bell-resource purification and quality-versus-yield tradeoffs,
including imperfect local operations, acceptance and resource cost.
Later: fault-tolerant handoff, physical herald/readout/reset, pulse
engineering, QCCD transport/split/merge/junction/reorder, nuclear-data
preserving recooling, two-qubit benchmarking, QEC and architecture
scaling, and distinct gate-based, annealing, analog and networking
research branches. No fixed stopping number.
