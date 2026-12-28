# EXP-037 — Nuclear-state-preserving QCCD shuttling (229Th3+)

> **Archive note** · Use the [current installation guide](../../README.md#quick-start) for this combined repository. The original add-on commands and verification counts below are historical.

Extends motional EXP-006/007/021, nuclear coherence EXP-018 and
entangling-gate EXP-022 to a prescribed one-ion, one-mode shuttle
between storage and compute zones. Refer to CHECKLIST_AUDIT_EXP037.md
for the attached checklist audit and updated EXP-050 release roadmap.

## Run (PowerShell, existing project root)

```powershell
Expand-Archive -LiteralPath "$HOME\Downloads\EXP-037-add-on.zip" -DestinationPath . -Force
..\.venv\Scripts\python.exe -m pytest tests/test_exp037_transport.py -v
..\.venv\Scripts\python.exe -m th229_qccd.exp037_transport
```

Or `powershell -ExecutionPolicy Bypass -File .\run_exp037.ps1`.
No new dependencies or overwrite of previous modules.

## Model and provenance

The ion is triply charged thorium-229, mass 3.803135075e-25 kg
from EXP-021, charge +3e, nuclear ground/isomer encoding. Nuclear T1
anchor 2019.773 s, 7S electronic lifetime benchmark 0.6 s. The
example uses 1 MHz axial frequency, 200 micrometer travel, 20.3
microsecond shuttle, 100 microsecond dwell, ten alternating trips,
initial thermal nbar 0.05; each is a hypothesis not measured trap data.

A moving 1D harmonic well has fixed angular frequency omega. Center
trajectory is x0(t)=d f(t/T), f from linear, cubic or quintic
(minimum-jerk polynomial) profiles. Exact final complex displacement
relative to the final trap center:
alpha = exp(-i omega T)*(alpha_initial - d/(2 x_zpf) *
integral_0^1 f'(u) exp(i omega T u) du).
x_zpf=sqrt(hbar/(2 m omega)). Coherent excess occupation |alpha|^2
is distinguished from thermal occupation. The velocity Fourier
integral is evaluated by endpoint-derivative expansion or Taylor
series, and verified against numerical quadrature and independent
classical oscillator integration. Linear profile entails abrupt
velocity at boundaries, useful as a deliberately poor comparison.
Repeated displacement is phase-sensitive; do not add excitation
quanta incoherently. Opposite direction and free oscillator phase
during shuttle/dwell/cooling are retained. Constant trap frequency
within each trial, no RF micromotion, electrode constraints, voltage
waveforms, moving normal modes, anharmonicity or axial/radial coupling.

Heating rate default 10 quanta/s; varied independently and translated
from single-sided electric-field-noise spectral density
dot(n)=Q^2 S_E(omega)/(4 m hbar omega), secular limit with variance
=(1/2pi) integral_0^infty S_E(omega)domega. No micromotion sidebands.
This is a sensitivity sweep, not measured electric-field noise.
Recooling is a thermal damping channel with gamma=2000/s, duration
1 ms, target nbar=.05; alpha damps as exp(-gamma*t/2), thermal
n approaches target. Bath effect is lumped during cooling; drive
heating is applied during shuttle and dwell, no extra diffusion
during cooling. Optional internal effects per recooling shot:
coherence factor .999 and loss probability .001, illustrative only.
No sympathetic-coolant species or microscopic cooling process
is implemented, and no physical nuclear-state-preserving recooling
claim.

Internal channel: nuclear amplitude damping and Markov pure
dephasing, deterministic path phase from assumed linear spatial
transition-frequency gradient (0 to 100 Hz offset), common Gaussian
frequency offset (10 Hz RMS constant over complete trial), independent
10 Hz RMS offset per trip including dwell and cooling. Integrated
phase variance = (2pi)^2 [sigma_common^2 total_time^2 +
sigma_independent^2 sum(trip_time^2)]. These are not measured
magnetic/electric/temperature coefficients. Electronic loss is
assumed state-independent, zero for ideal candidate storage default;
control sensitivity uses 1/0.6 s. No added shelf transfer pulses.
Report conditional average fidelity, plus-state purity, coherence,
raw and ideal known-phase-corrected fidelity and survival-weighted
unconditional values. Phase correction is an ideal frame update
that cannot recover random phase, relaxation or lost qubits.
Same-time stationary no-cooling comparator has the same noise
cadence, starting nbar and candidate electronic exposure. Neither
benchmark includes a qubit-readout or gate workload.

Later-gate sensitivity links total final occupation to EXP-022's
thermal selected-mode MS model (with +1 Hz detuning proxy). This is
a thermal-equivalent occupation proxy, not exact mapping of single-ion
coherent displacement into a collective mode or composition of
transport and gate channels. Suppress fidelity if eta_rms>0.3
(an explicitly assumed conservative indicator threshold), as the
Lamb-Dicke model may be invalid. The harmonic displacement prediction
itself may be unrealistic for large excursions outside a real trap.

## Default simulation

Nominal one-trip coherent excess ~1.0594 quanta; ten trips with
cooling end at ~0.2081 total quanta and unconditional ideal phase-
corrected transport fidelity ~90.8542%. With no cooling the nominal
timing happens to cancel displacement over ten trips (~0.0620 total),
but a quarter-period dwell shift yields ~43.35 quanta. Do not infer
that recooling is unnecessary; cancellation is sensitive to timing.
A 100.3 us quintic shuttle gives ~0.0000691 single-trip excess and
~0.0503 final occupation. Very hot linear/fast cases exceed the gate
proxy indicator; report N/A instead of interpreting invalid results.
All are theoretical model outputs under explicitly assumed
parameters.

Files: results/EXP-037/transport_summary.json, transport_traces.csv,
trajectory_sweep.csv, electric_field_spectrum.csv. CLI --output-dir.
12 cases; 45 profile/duration/frequency sensitivity points.

References for general physical method (not thorium-specific values):
- Fast and robust particle shuttling for quantum science and technology,
  EPL 134 (2021), DOI 10.1209/0295-5075/134/23001.
- Brownnutt et al., Ion-trap measurements of electric-field noise
  near surfaces, Rev. Mod. Phys. 87, 1419 (2015),
  DOI 10.1103/RevModPhys.87.1419 (secular heating spectrum convention).

Next: EXP-038 chain splitting, merging, reordering, junction trajectories
and motional-mode changes; not yet implemented by this one-mode shuttle.
