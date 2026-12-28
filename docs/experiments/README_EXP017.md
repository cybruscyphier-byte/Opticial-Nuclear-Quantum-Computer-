# EXP-017 — Universal single nuclear-qubit gates for 229Th3+ QCCD

> **Archive note** · Use the [current installation guide](../../README.md#quick-start) for this combined repository. The original add-on commands and verification counts below are historical.

## Purpose and dependency

Adds arbitrary logical rotations and repeated-gate validation to the
existing EXP-013–016 electron-bridge nuclear-qubit model. This is a
simulation of a proposed nuclear qubit, not a nuclear clock project.
Requires corrected EXP-013 and EXP-014, EXP-015, EXP-016, plus the
existing NumPy/SciPy/pytest environment. No existing module or README
is replaced.

## Model and conventions

The inherited basis is (g,e,m,L), with g and m the nuclear ground and
isomeric states in the selected electronic control manifold, e the
virtual electronic intermediate and L the outside-state reservoir.
The simulated control manifold is not a demonstrated long-lived
storage manifold. We retain the EXP-014 decay branches, including
re-excitation following return to g, and independent 7S loss channels.
The default gamma_p, gamma_s and branching ratios are model inputs,
not measured values for a working gate.

The drive strength is fixed by the inherited 4 ms pi-pulse benchmark
and 10 GHz one-photon detuning. The model uses the full four-state
Lindblad generator and propagates density matrices with SciPy matrix
exponentials, not a time-step ODE resolving the 10 GHz oscillation.
For an equatorial rotation, nominal duration = |angle|/pi times the
reference pi duration. The phase of the second absorbed photon is
adjusted to implement the desired axis (plus pi for negative angles
or negative intermediate detuning). There is no drive recalibration
when pulse length is varied. This is an idealized square-envelope
control using the benchmark equal-Rabi assumption, not an assessment
of feasible absolute optical powers or polarization purity.

Rxy(theta,phi) = exp[-i theta (cos(phi) X + sin(phi) Y)/2].
X and Y use pi pulses; Rx(pi/2) and Ry(pi/2) use 2 ms pulses.
The computational basis Pauli Z is diag(1,-1). Z rotations are
implemented as ideal instantaneous virtual phase-reference updates:
multiply m by exp(i theta) relative to g, leaving e and L unchanged.
This is equivalent to logical Rz(theta) up to a global phase on the
logical subspace. The extension to e and L is an assumed convention,
not a physical light-shift pulse or a verified controller.
Hadamard uses chronological Z(pi), Ry(pi/2), equivalent to H up to
a global phase. Arbitrary SU(2) operations use chronological
Rz(alpha), Ry(beta), Rz(gamma); the reported example angles are
0.31, 1.17 and -0.71 radians.

## Verification metrics

The six Pauli eigenstates form an exact qubit state 2-design.
Average fidelity is the mean ideal-target overlap of the full
four-state output, with intermediate and outside population counted
as failure. No state renormalization or postselection in the main
metric. Average survival and leakage are reported separately.
The conditional fidelity ratio is survival-weighted, not an
equally-weighted average over individually postselected inputs.

Bloch components are calculated from the unnormalized logical block;
conditional components and purity are separately provided when survival
is nonzero. Full-state purity includes the outside reservoir.
Repeating X applies the same physical channel repeatedly, without
reset, preserving accumulated coherent errors and leakage. This is
NOT randomized benchmarking. Pulse phases and offsets are fixed
across a repeated sequence, not freshly sampled.

The EXP-016 photon count POVM is used after physical basis-changing
pulses: Ry(-pi/2) for X readout and Rx(pi/2) for Y readout. The
positive eigenstate input is ideal; the basis gates and readout are
noisy. This reports assignment probabilities only, not conditional
postmeasurement states or QND readout.

Scenarios:
- Coherent limit (decay channels disabled; finite virtual intermediate).
- Inherited nominal decay and branching.
- +/-5 percent pulse-duration error.
- +5 percent first-leg intensity error.
- +0.1 rad second-leg optical phase offset.
- +25 Hz two-photon detuning.
- Additional 10/s logical dephasing.
These fixed offsets are sensitivity scenarios, not experimentally
characterized noise processes. No transport or hardware fidelity
claim follows from the results.

## Windows PowerShell (project root)

    ..\.venv\Scripts\python.exe -m pytest tests\test_exp017_single_qubit.py -v
    ..\.venv\Scripts\python.exe -m th229_qccd.exp017_single_qubit
    ..\.venv\Scripts\python.exe -m pytest -q

Or use .\run_exp017.ps1 for the focused tests and simulation.

Outputs:
- results/EXP-017/single_qubit_summary.json
- results/EXP-017/gate_sweep.csv
- results/EXP-017/bloch_trace.csv

Use --output-dir to choose an alternative directory. Existing files
with those output names are overwritten only in the chosen directory.

58 focused tests; expected Windows total is 403 (345 + 58).
Tests check mathematical target matrices independently, ideal and
noisy dynamics, signed rotations, trace preservation, Choi positivity,
EXP-014/015 compatibility, Haar-average formula, leakage, virtual
phase convention, Bloch vector, repetitions, basis readout and outputs.
The local integration run includes EXP-013 through EXP-017; the
full earlier Windows suite must still be run on the installed project.

## Research gaps retained (not artificially limited to EXP-020)

Separate experiments should address Ramsey and spin echo with realistic
noise spectra, storage coherence and electronic-manifold transfer,
single/two-qubit randomized benchmarking, actual nuclear reset and
measurement backaction, physical state-dependent motional coupling,
entanglement and crosstalk, QCCD shuttling/splitting/merging/junctions,
coherence-preserving recooling, scaling and scheduling, error
correction, matched reference comparison, and a complete traceable
requirements audit. Do not mark an item verified merely because
software tests passed. Experimental spectroscopy, calibration,
device data and laboratory verification are ultimately needed.
