# EXP-031 — Leakage-aware encoded handoff and logical error correction

> **Archive note** · Use the [current installation guide](../../README.md#quick-start) for this combined repository. The original add-on commands and verification counts below are historical.

Continuation of the 229Th3+ nuclear-qubit QCCD/EPC project after EXP-030
(purification and finite pair banks). This is a theoretical one-cycle code
and channel simulation, not an experimental or fault-tolerant device result.

## Install and run (PowerShell, from the existing project root)

```powershell
Expand-Archive -LiteralPath "$HOME\Downloads\EXP-031-add-on.zip" -DestinationPath . -Force
..\.venv\Scripts\python.exe -m pytest tests/test_exp031_encoded_handoff.py -q
..\.venv\Scripts\python.exe -m th229_qccd.exp031_encoded_handoff
```

Or use `powershell -ExecutionPolicy Bypass -File .\run_exp031.ps1` to run the
focused tests and simulation together. Requires previous EXP-021, 024, 025,
030 modules and their dependencies as already installed. No older files
are overwritten. All text files are UTF-8.

## Model

Logical information is encoded across physical nuclear-qubit channels.
Compare unencoded (1 qubit), bit and phase repetition (3 qubits each),
and the [[5,1,3]] perfect stabilizer code (5 qubits). Repetition codes
have quantum distance one: they suppress only their matching error type.
The five-qubit code uses the standard stabilizer generators XZZXI,
IXZZX, XIXZZ, ZXIXZ and logical XXXXX, ZZZZZ. See Laflamme et al.,
"Perfect Quantum Error Correcting Code", Phys. Rev. Lett. 77, 198 (1996),
https://doi.org/10.1103/PhysRevLett.77.198.

The exact enumeration uses independent Pauli errors, indexed I,X,Z,Y.
A true erasure is represented by hypothetical replacement with a maximally
mixed qubit. Detected erasures and false flags are replaced and their
locations supplied to the decoder; missed erasures are replaced but
unflagged. The replacement operation itself is assumed, not demonstrated
for thorium. Each syndrome bit is independently misreported with a
specified probability. Aggregate data and decoded-output depolarization
represent local operation overhead; they are not a syndrome-extraction
circuit.

For a Pauli error E, compute stabilizer syndrome s (commutation with
generators) and logical class l (commutation with logical Z and X).
For every observed flag mask and syndrome, exact posterior enumeration
chooses the recovery logical class by maximum likelihood. Recovery uses
the observed syndrome; a wrong readout may leave a residual syndrome.
The reported logical channel follows an ideal final decoding transformation
whose logical axes are the stated logical Pauli operators. For the
correction strategy, accept at most distance-1 flags by default.
Detection-only rejects any flag or nonzero observed syndrome. This
compares postselection versus correction without silently discarding
failed trials.

Conditional entanglement fidelity is the logical identity probability
given acceptance. Conditional average fidelity is (1+2 F_e)/3.
Unconditional fidelity counts aborts as zero; strict success also demands
zero residual syndrome. These are distinct metrics. A residual syndrome
can coexist with a correct decoded logical state. The Monte Carlo
cross-check samples the same modeled physical distribution independently
and evaluates the exact decoder table; it is not independent hardware
validation.

Default sensitivity assumptions: 3% total Pauli error, 2% erasure,
98% flag efficiency, 0.1% false flags, 0.2% syndrome-bit error,
0.2% data depolarization and 0.1% decoded-output depolarization.
Unencoded skips syndrome and logical-operation overhead.

## Link to EXP-030

At each modeled purification depth, take the resource Bell weights,
apply classical bit and local gate errors plus commit-time data memory,
and Pauli-twirl the resulting channel. Twirling neglects non-Pauli
structure and nonunital bias. The resulting weights are used as the
independent physical handoff channel. Reserve all n usable resource
pairs from the finite bank before commit. A precommit shortage is a
timeout, not a destructive postcommit abort. The total success and
fidelity count both kinds of failure. Pair independence, simultaneous
availability and no additional encoded waiting/transport overhead are
assumed. This is not a scheduling or correlated-noise model.

## Results

Default run saves results/EXP-031/encoded_summary.json and four CSVs:
logical_cases.csv, physical_error_sweep.csv, erasure_sweep.csv,
purified_encoded_handoff.csv. 88 code/strategy scenarios and parameter
sweeps cover pure X/Z, mixed errors, imperfect flags, syndrome errors,
local overhead and purification depths. Optional CLI flags:
--runs, --seed, --output-dir.

Nominal correction case: unencoded logical error given acceptance
3.0294%, five-qubit 2.5372%. Unconditional average fidelity is 95.9640%
and 98.3002%, respectively. In the default EXP-030 integrated case,
five-qubit unconditional average fidelity peaks among sampled depths
at depth 2 (~98.3348%); depth 3 falls to ~43.3249% because five-pair
availability falls, and depth 4 has no five-pair availability.
These are simulation sensitivity results, not measured performance.

Next gap: repeated rounds, temporal syndrome decoding and circuit-level
fault propagation; then logical operations, recovery and QCCD scheduling
under correlated noise. Physical erasure measurement, replacement,
nuclear-state-preserving readout and encoded gates require validation.
