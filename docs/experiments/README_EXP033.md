# EXP-033 — 229Th3+ ancilla-based syndrome extraction and fault propagation

> **Archive note** · Use the [current installation guide](../../README.md#quick-start) for this combined repository. The original add-on commands and verification counts below are historical.

Extends EXP-031/032 from phenomenological syndrome error models to an
explicit serial Clifford stabilizer extraction circuit. This is a
circuit-level **Pauli fault sensitivity model**, not a full optical
pulse simulation or a demonstration of fault-tolerant operation.

## Install and run from existing PowerShell project root

```powershell
Expand-Archive -LiteralPath "$HOME\Downloads\EXP-033-add-on.zip" -DestinationPath . -Force
..\.venv\Scripts\python.exe -m pytest tests/test_exp033_syndrome_circuit.py -v
..\.venv\Scripts\python.exe -m th229_qccd.exp033_syndrome_circuit
```

Alternatively `powershell -ExecutionPolicy Bypass -File .\run_exp033.ps1`.
No previous files replaced; no new packages required. Uses existing
EXP-013/018/021/022/024/031/032 modules and transitive dependencies.

## Physical provenance and schedule

Data qubits remain the nuclear ground and isomer states of 229Th3+.
The reusable ancilla is also an assumed nuclear qubit; ideal preparation
and measurement primitives are required, not yet demonstrated by this
simulation. An alternate electronic ancilla and state mapping are
future research, not silently substituted here. Inherited project
anchors: T1 = 1400/ln(2) s, 7S electronic lifetime 0.6 s,
electron-bridge pi benchmark 4 ms. The EXP-022 theoretical one-mode
two-ion MS interaction gives a modeled 28.438 ms gate time via its
actual gate_parameters function. This is not a measured CNOT time.

For each existing stabilizer in EXP-031, reset one ancilla to |0>,
apply H, use ancilla-controlled X or Z on each nonidentity data factor,
apply H, and measure ancilla in Z. Since the controlled product equals
the stabilizer, the two outcomes project onto its +1/-1 eigenspaces.
The five-qubit code needs 16 abstract two-ion Clifford primitives,
8 H gates and 4 preparation/readout pairs. Each abstract CX/CZ gets one
MS duration plus 8 ms local-rotation scheduling allowance (not a
calibrated compilation or pulse-level error model); H is allocated 2 ms,
prep and readout 1 ms each. The serial total is ~607 ms, unlike the
assumed 20 ms phenomenological round in EXP-032. A physical synthesis
may require more or fewer operations. Spectator modes, shuttling, ancilla
reset time variation, optical selection constraints and parallelism are
not simulated. The schedule is a resource/time sensitivity calculation.

Control exposure layouts:
- active_only: participating ions in the short-lived control manifold,
  others assumed in candidate storage, with ideal instantaneous
  lossless shelving and retrieval.
- all_control: all data and ancilla remain in 7S during the round.
- ideal_storage: optimistic bounding scenario in which every operation
  achieves the storage loss rate, not evidence of feasible gates there.

Control loss exp(-control ion-seconds/0.6 s), storage loss exp(-storage
rate * storage ion-seconds), and optional independent two-ion gate
loss factor are multiplied. Loss is assumed perfectly detected and the
entire block aborted. This is deliberately neither persistent leakage
propagation nor a demonstrated loss herald; no replacement modeled.
All remaining fidelity metrics are conditional on this assumed survival,
and unconditional versions assign zero credit to abort.

## Fault channel and decoding

Default **assumptions** (not thorium device data): 0.2% reset X error,
0.2% single primitive total nonidentity Pauli error, 0.5% two-ion
primitive total nonidentity Pauli error, 1% classical readout flip,
0.1/s pure dephasing. Two-qubit faults are uniform over the 15 nonidentity
Pauli products. Each timing slot includes memory amplitude damping
and pure dephasing represented by a Pauli twirl, using inherited nuclear
T1. This discards nonunital bias and coherent noise. Per-operation gate
loss and memory damping are separate hypotheses; the full EXP-022
optical/motional fidelity is not imported as a gate error probability.

Binary symplectic Clifford propagation gives the final data Pauli and
recorded syndrome for every individual fault; propagated signatures XOR
for independent Pauli faults. Exact convolution provides the normalized
joint distribution P(final true syndrome, residual logical axis class,
recorded syndrome). All primitive fault types (excluding idle errors
from this particular audit) are enumerated. Multi-data faults include
some stabilizer-equivalent/correctable errors; the uncorrectable count
separately compares with a perfect-final-syndrome minimum-weight
decoder. Fault-type counts are not probabilities and are not equally
weighted under the default noise assumptions.

Compare a minimum-weight correction based only on the measured syndrome
with a circuit-aware joint maximum-posterior syndrome/logical recovery
that maximizes strict success. Both are virtual frame corrections and
assume ideal final decoding. Strict success requires zero residual
syndrome AND identity logical class. Conditional logical fidelity alone
does not require a clean residual syndrome. The perfect-final-syndrome
minimum-weight comparator is a diagnostic oracle, not a free physical
measurement. Independent Monte Carlo samples each fault location and
checks the exact distribution metrics. This experiment starts with an
ideal encoded input, no previous handoff faults, and simulates one round;
integrating the circuit-derived correlated transition kernel with
EXP-032's temporal decoder is a subsequent task.

## Default reference results

Five-qubit, serial circuit, 16 two-ion primitives and one reusable
ancilla (six ions peak):

| Metric | Nominal |
|---|---:|
| Round duration | 0.607014 s |
| Active-only assumed survival | 13.7603% |
| All-control assumed survival | 0.2311% |
| Ideal-storage survival bound | 100% |
| Minimum-weight strict success given survival | 77.2656% |
| Circuit-aware strict success given survival | 81.8981% |
| Circuit-aware average fidelity given survival | 88.8387% |
| Circuit-aware average fidelity including aborts, active-only | 12.2245% |
| Single-fault types producing >=2 data errors | 96 |
| Single-fault types uncorrectable by perfect-syndrome minimum weight | 48 |

The bare-ancilla circuit is not fault tolerant. The poor unconditional
performance is an important warning from the assumed timing/exposure
model, not proof that physical thorium QEC is impossible. Need improved
storage-preserving operations, shorter gate times, better loss handling,
and flag/cat/verified ancillas to detect dangerous propagated faults.
None of these is guaranteed by this experiment.

Outputs in results/EXP-033: syndrome_circuit_summary.json,
circuit_comparison.csv, single_fault_audit.csv and schedule.csv.
CLI options --runs, --seed, --output-dir. Eleven sensitivity cases.

Next: flag-ancilla protection with explicit fault audit and correlated
syndrome records; then integrate circuit-level decoder across rounds,
state-preserving ancilla reset/readout, transport and architecture timing.
