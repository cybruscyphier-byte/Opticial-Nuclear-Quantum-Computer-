# EXP-024 — Photon-to-nuclear-qubit receiver and inter-ion transfer

> **Archive note** · Use the [current installation guide](../../README.md#quick-start) for this combined repository. The original add-on commands and verification counts below are historical.

## Goal

Continue EXP-023 in the 229Th3+ nuclear-qubit QCCD/EPC research project.
The desired coherent mapping transfers an unknown qubit (including its
entanglement with other qubits) from a source ion to an initially prepared
receiver ion, via one photon in two logical optical rails. The source
must end in a common state independent of the input logical value.
No copying, no second independent copy, and no experimentally established
thorium-specific optical interface is assumed.

This add-on imports EXP-023's Branch, amplitude_generator, branch_integrals
and channel metrics, so EXP-023 and its dependencies must already be present.
Requires NumPy, SciPy, pytest. Extract at project root. No prior module,
test, project configuration, or README is overwritten.

## Model

For either rail, use the EXP-023 effective three-state chain at both ends:
S (internal target/source), E (effective auxiliary), C (cavity photon).
H/hbar is in rad/s. The no-jump amplitude generator M = -i H/hbar - D/2
uses rates in inverse seconds and D = diag(source_loss, excited_loss,
kappa_external + kappa_internal). The standard defaults are carried
over from EXP-023: 125 Hz drive, 1 kHz cavity coupling, 1 ms effective
auxiliary lifetime, 0.6 s source-state leakage scale, and external/internal
cavity energy linewidths of 2*pi*3600/400 inverse seconds. All remain
illustrative parameters, not measured Th3+ couplings or lifetimes for
such a receiver. A 1 ns auxiliary stress case is included.

The receiver starts in a prepared common ion state with no cavity excitation.
For each rail in the single-excitation sector, write source and receiver
amplitudes x_s and x_r. In a unidirectional, reflection-free transmission
line with receiver-frame carrier offset delta = 2*pi*(nu_s-nu_r):

    dx_s/dt = (M_s - i delta I) x_s
    dx_r/dt = M_r x_r - K |C><C| x_s
    K = exp(i phase) sqrt(kappa_s,ext kappa_r,ext eta_s eta_r T)

Here eta_s and eta_r are source collection and receiver input-mode
coupling power efficiencies, and T is the line power transmission.
The receiver may re-emit/refuse a photon into an outgoing channel;
there is no feedback from the receiver to the source. The cascade assumes
a dispersionless Markov reservoir and noiseless passive optical attenuation.
The equations are solved with exact small matrix exponentials, including
separate arrival-window and capture-window segments. The outgoing source
photon is cut off after the chosen emission window (any remaining source
excitation is outside the desired protocol). Receiver drive is rectangular
and capture ends at the specified time. Only its stored S amplitude counts.
Remaining receiver E/C excitations are failures. Rates include loss
during the capture; no storage loss after the capture is calculated.

Arrival time zero is the arrival of the start of the source pulse.
The receiver may open before or after that time, so synchronization error
is measured separately from propagation delay. A synchronized flight time
adds latency, not attenuation or phase automatically. Any extra attenuation
and optical phase must be set separately. The reported attempt-rate upper
bound includes the optical and prealignment windows, excludes preparation,
reset, heralding, and processing overhead. Flight is not fiber dispersion,
phase noise, or a microscopic delay-feedback simulation.

## Mode matching and temporal control

Let f(t) be the incoming photon amplitude, including propagation
attenuation. The receiver storage amplitude at its end time t_f is

    a = integral K_r(t) f(t) dt
    K_r(t) = -sqrt(kappa_r,ext eta_r) [exp(M_r (t_f-t))]_(S,C)

inside the capture window, zero elsewhere. Thus a matched normalized
input photon has mode K_r*(t)/||K_r||. The optimal conditional capture
probability for a photon in that mode is ||K_r||^2, obtained by EXP-023
emission integrals for the transposed receiver generator, equivalent to
reversing its drive phase. This is a finite-window Cauchy-Schwarz bound,
including receiver loss. Multiplying by incident probability bounds
the achievable end-to-end transfer with those controls. It is NOT the
efficiency of a physical pulse-shaping device and may be unattainable with
the actual rectangular source. We do not implement a time-reversal
device, a calibrated variable laser envelope, STIRAP optimization,
lossless filtering, quantum memory or heralded resource.

The experiment computes the actual overlap and surveys 91 capture timing
and drive-strength combinations, rather than assuming that every
collected photon is absorbed. The wavepacket CSV compares the actual
incident temporal mode with the normalized receiver acceptance mode.
Waveforms are sampled only for diagnosis; integrated amplitudes and
probabilities are computed independently of sampling resolution.

## Quantum channel and fidelity

The two branches use orthogonal logical rails and coherent retrieval to
the nuclear-qubit subspace. With amplitudes a0, a1, residual environmental
overlap v (inherited from EXP-023), and a local phase correction phi,

    G00 = |a0|^2, G11 = |a1|^2
    G01 = a0 a1* v exp(-i phi), G10 = G01*

The output channel maps the input density matrix to its elementwise
product with G in the computational subspace, and the missing trace to
an orthogonal failure flag. This flag is mathematical, NOT a measurement
of successful capture, detection of a non-destructive herald, or proof
that failures preserve the original state. The output success Gram
matrix is positive semidefinite. The reference-assisted Bell state
is propagated explicitly using EXP-023's channel, not by assuming
the reference state is untouched in all branches.

Report mean success, leakage-inclusive average state fidelity,
success-weighted conditional average fidelity, conditional reference
Bell fidelity, reference negativity and branch imbalance. Conditional
fidelity is undefined when success is zero or numerically negligible.
Identical branches may have perfect conditional fidelity even with
extreme loss; this is not a deterministic high-fidelity gate or network.
No recovery of the source qubit is established following a failed attempt.
Rail-dependent capture and residual source information reduce coherence
and conditional fidelity; phase errors are correctable only if known.

## Illustrative results

- Nominal rectangular emission and reception: P_transfer approximately
  0.224374, with perfect conditional fidelity for matched rails.
- Nominal collected emission probability ~0.737069; matched input
  receiver bound ~0.737069; combined bound ~0.543271.
- Loss-free rectangular model: P_transfer ~0.313721; shape bound ~0.961104.
- 50% transmission: P_transfer ~0.112187.
- Receiver opens 10 ms early: ~0.298699; 10 ms late: ~0.0543673.
- Best of the specified 91-point grid: P_transfer ~0.318162 at receiver
  offset -15 ms and nominal receiver drive. Not a global optimum.
- A common 50 Hz residual carrier mismatch strongly suppresses capture.
  A one-rail mismatch can also damage conditional transfer fidelity.
- Distinguishable final ions destroy reference entanglement even for
  nonzero successful population. Short-lived auxiliary suppresses capture.
- These are model outputs under explicit assumptions, not demonstrated
  hardware figures.

## Run from Windows PowerShell (project root)

    Expand-Archive -LiteralPath "$HOME\Downloads\EXP-024-add-on.zip" -DestinationPath . -Force
    ..\.venv\Scripts\python.exe -m pytest tests\test_exp024_receiver.py -v
    ..\.venv\Scripts\python.exe -m th229_qccd.exp024_receiver

Or execute run_exp024.ps1 using PowerShell. It aborts on a failed test.
79 focused tests; 706 locally available integration tests (EXP-013 onward)
passed during packaging. Expected accumulated Windows total is 893 if all
814 prior expected tests remain installed; the full Windows suite was
not run here. An unrelated installed anyio pytest plugin deprecation
warning was observed during local testing.

Outputs in results/EXP-024:
- receiver_summary.json
- receiver_metrics.csv
- timing_drive_sweep.csv
- receiver_wavepackets.csv

Optional --output-dir overrides the directory. Existing files with the
same output names there are replaced, not previous experiment results.

## Research anchor and roadmap

Cirac, Zoller, Kimble and Mabuchi, Phys. Rev. Lett. 78, 3221 (1997),
https://doi.org/10.1103/PhysRevLett.78.3221, proposes optical cavity
state transmission using shaped pulses. EXP-024 is a simplified
effective constant-drive cascade and is not a reproduction of that
protocol or proof of a thorium implementation.

Next: EXP-025 precommit heralded entanglement resource generation and
local teleportation, Pauli-frame correction, false-herald and loss
classification, distinguish precommit retries from failures after an
unknown state has been consumed. This is critical before relying on
EPC rolling handoff. Later: quantum-memory waiting, physical pulse
optimization, motional recoil, readout/reset, repeated QCCD shuttling,
splitting/merging/junction/reordering, recooling while preserving
nuclear data, two-qubit benchmarking, correlated noise, resource bank,
error correction and scaling. Maintain separate gate-based, annealing,
analog and networking branches. No fixed stopping experiment number.
