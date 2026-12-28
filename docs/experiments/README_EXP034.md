# EXP-034 — 229Th3+ flag-ancilla protection and propagated-fault analysis

> **Archive note** · Use the [current installation guide](../../README.md#quick-start) for this combined repository. The original add-on commands and verification counts below are historical.

Extends EXP-033's explicit bare-ancilla circuit to one reusable syndrome
ancilla plus one reusable flag ancilla. Retains the five-qubit nuclear
ground/isomer stabilizer code. This is an exact discrete Pauli-model
simulation, not a physical demonstration of fault tolerance.

## Install and run (PowerShell, project root)

```powershell
Expand-Archive -LiteralPath "$HOME\Downloads\EXP-034-add-on.zip" -DestinationPath . -Force
..\.venv\Scripts\python.exe -m pytest tests/test_exp034_flag_ancilla.py -v
..\.venv\Scripts\python.exe -m th229_qccd.exp034_flag_ancilla
```

Or run `powershell -ExecutionPolicy Bypass -File .\run_exp034.ps1`.
No new dependencies or replacements of prior modules. Uses the previous
EXP-013,018,021,024,031,032,033 and transitive dependencies.

## Physical inputs and assumptions

All data and ancillas are modeled as 229Th3+ nuclear ground/isomer
qubits. Reuses EXP-033's actual imported MS timing from EXP-022:
28.438 ms theoretical effective MS duration, 8 ms hypothesized
local rotation allowance per two-ion primitive; 2 ms H, 1 ms
prep/readout. Nuclear T1 anchor 1400/ln(2) = 2019.773 s; 0.6 s
7S electronic lifetime benchmark; 4 ms electron-bridge pi benchmark.
These are inherited model parameters, not experimental device values.
The data and flag/syndrome ancillas assume valid nuclear-state
preparation, readout and storage access. The timing is a serial
Clifford-level estimate, not calibrated optical pulse synthesis.

Default errors from EXP-033: 0.2% prep X, 0.2% single-gate total
nonidentity Pauli, 0.5% two-gate total nonidentity Pauli distributed
uniformly over 15 products, 1% reported syndrome bit flip, 0.1/s
pure dephasing, state-independent loss. Added flag readout error
1%, varied independently. Memory is the inherited Pauli twirl
of nuclear relaxation and pure dephasing. Coherent error, correlated
environmental fluctuations, persistent leakage and shared-mode
gate faults are omitted. Correlated data faults here arise from
two-qubit Pauli products and their propagation through the circuit,
not a general cross-ion environmental noise model.

For survival, active-only assumes perfect instantaneous control/storage
switching and uses participating-ion control exposure. All-control
uses all live physical ions in the 7S manifold during the entire
round; ideal-storage uses the optimistic storage rate everywhere.
A loss anywhere is assumed perfectly detected and aborts the block;
no leakage recovery. In reality such loss heralding, shelf operations,
storage-compatible gates and state-preserving flag readout need
validation.

## Circuit

For each weight-four generator of the five-qubit code, prepare syndrome
ancilla a in |+> and flag f in |0>. Controlled-P gates from a to the
four selected data ions implement the generator. The two extra
CX(a,f) gates ideally cancel. Interior placement puts one after
the first data interaction and the second before the last. Outer
placement places them around all four interactions as a comparison.
Measure a in X (H then Z), f in Z. Both ideally measure the intended
stabilizer and leave flag 0, independently verified using state-vector
projectors in tests. Reuse ancillas after reset. An X component on a
between flag gates flips the flag and can spread to multiple data ions.
A single fault at a flag gate can also affect the data, so all its
nonidentity Pauli products are audited as well.

No postselected rejection is hidden. Compare:
- bare circuit with no flag
- flag circuit, minimum-weight decoder on reported syndrome
- flag circuit, circuit-aware MAP ignoring flag record
- same circuit, MAP using reported syndrome and all flag bits
- flag-postselection: reject any flag, count rejected trials as zero
  in unconditional fidelity.
- oracle diagnostic with true final syndrome perfectly known, with and
  without flag record. This is NOT a physical free extra measurement.

## Exact model and audit

For one initially clean encoded block, propagate each fault through
serial Clifford operations using binary symplectic arithmetic. Record
the final data syndrome, logical class, reported syndrome and flag mask.
All four labels combine by XOR, so independent fault-location
distributions can be exactly convolved over 16384 states. Monte Carlo
samples each location independently as a cross-check. The bare result
is checked against EXP-033. MAP chooses joint syndrome/logical recovery
for maximum strict success; strict requires zero residual syndrome
and identity logical class. Recovery and final decode are ideal
virtual frame operations, not extra physical gates.

A separate all-single-fault audit includes the no-fault case in the
ambiguity groups. Report minimum-weight failure types (given true
final syndrome), unflagged failure types, and whether two possible
single-fault events with the same oracle true syndrome and flag pattern
can have distinct logical classes. Also report actual-record ambiguity:
whether the same measured syndrome and flag pattern can have different
final syndrome/logical class. The physical circuit does not acquire a
perfect final syndrome. Unweighted fault-type counts are NOT
probabilities; audit enumerates even zero-probability alternatives.
The CSV audits include memory fault types; summary includes both
primitive-only and memory-inclusive audit counts.

## Reference results (default)

| Metric | Bare | Interior flag |
| --- | ---: | ---: |
| Peak ions | 6 | 7 |
| Two-ion primitives | 16 | 24 |
| Round duration | 0.6070 s | 0.9065 s |
| Primitive fault types defeating true-syndrome minimum weight | 48 | 48 |
| Of those, unflagged | 48 | 0 |
| Oracle ambiguous primitive fault types | 186 | 0 |
| Actual-record ambiguous primitive fault types | 268 | 379 |
| MAP strict success given survival | 81.8981% | 75.6354% |
| Active-only assumed electronic survival | 13.7603% | 5.1385% |
| Overall unconditional average fidelity | 12.2245% | 4.3767% |

All 48 identified dangerous primitive failure types raise a flag in
the interior circuit; all 56 in the memory-inclusive audit do too.
The interior audit has no logical ambiguity for a single fault given
true final syndrome plus flag, but noisy measured syndrome and flags
alone remain ambiguous. Outer placement leaves 32 oracle-ambiguous
primitive fault types. This shows why both circuit placement and
additional verified syndrome information matter.

Flag circuit costs extra gates and time and worsens end-to-end
performance in this default model, despite flag information helping
decode its own noisy records. The 4x faster two-ion duration sensitivity
case gives ~0.2506 s length, ~45.7444% survival and ~42.2786% overall
average fidelity, but assumes faster coupling and local operations
without recalibrating their errors; it is not a demonstrated speedup.

Outputs: results/EXP-034/flag_ancilla_summary.json, flag_comparison.csv,
bare_single_fault_audit.csv, interior_single_fault_audit.csv,
outer_single_fault_audit.csv, flag_schedule.csv. Optional CLI flags:
--runs, --seed, --output-dir. Ten modeled cases.

## Next gap

Use repeated noisy syndrome and flag records from the circuit-derived
joint error kernel with a temporal decoder. Include actual repeated
readout cost; do not substitute the oracle as a free operation.
Eventually address persistent leakage, physical shelving, motional
correlations, QCCD transport, flag/ancilla measurement implementation
and logical gate fault propagation.
