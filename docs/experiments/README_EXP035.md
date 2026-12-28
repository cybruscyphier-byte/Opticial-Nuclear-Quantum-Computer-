# EXP-035 — Circuit-level temporal decoding of 229Th3+ syndrome and flag records

> **Archive note** · Use the [current installation guide](../../README.md#quick-start) for this combined repository. The original add-on commands and verification counts below are historical.

This extends EXP-032's phenomenological temporal filter using the actual
joint Pauli circuit distributions from EXP-034 (and its EXP-033 bare
circuit baseline). It is a theoretical circuit sensitivity experiment,
not evidence of demonstrated nuclear error correction.

## Run (PowerShell, from the existing project root)

```powershell
Expand-Archive -LiteralPath "$HOME\Downloads\EXP-035-add-on.zip" -DestinationPath . -Force
..\.venv\Scripts\python.exe -m pytest tests/test_exp035_circuit_temporal.py -v
..\.venv\Scripts\python.exe -m th229_qccd.exp035_circuit_temporal
```

Or `powershell -ExecutionPolicy Bypass -File .\run_exp035.ps1`.
No previous modules overwritten; no new packages required. Uses
EXP-021,032,034 and earlier dependencies already installed.

## Physical provenance

Data and ancillas: nuclear ground/isomer states of 229Th3+, five-qubit
distance-three data block. Bare circuit has one reusable syndrome
ancilla, flagged circuit adds one reusable flag ancilla. Imports
the same EXP-034/033 circuit, memory and lifetime parameters and
EXP-022 theoretical effective MS timing. Inherited nuclear T1 anchor
1400/ln(2) = 2019.773 s, 7S electronic lifetime benchmark 0.6 s,
electron-bridge pi pulse benchmark 4 ms, effective MS gate duration
28.438 ms plus assumed 8 ms local overhead per two-ion operation.
No gate fidelity or timing from a different ion species is substituted.

Default gate, prep, readout and memory noise is exactly the EXP-034
configuration: 0.2% prep and single gate errors, 0.5% two-ion primitive
total nonidentity Pauli, 1% each syndrome and flag readout error,
0.1/s dephasing, nuclear relaxation Pauli twirl, assumed independent
electronic loss. Correlations between data errors and reported bits
are retained from actual Clifford fault propagation within each round.
External time-correlated fluctuations and coherent errors are not
modeled. Across rounds fault locations are independent, ancillas
are reset, and the data remain encoded with accumulated Pauli error.
No physical correction pulses between rounds, no initial handoff,
no state-preparation circuit or final optical decoding/readout faults.

## Filtering

The exact EXP-034 kernel K[d_s,d_l,o,f] is the joint probability of
one clean-input round's final syndrome increment d_s, logical class
increment d_l, observed syndrome o and observed flag mask f.
With previous hidden class x=(s,l), next hidden class y=x XOR d,
the observed syndrome is observed_clean XOR s. Existing data errors
do not flip flag records in this ideal circuit; tests verify this
for every data Pauli. Build one transition matrix per record:

M[o,f][x,y] = K[s(x XOR y),l(x XOR y),o XOR s(x),f].

Rows summed over all records and next states equal one. This retains
the statistical dependence between circuit faults and the readout;
independent data and measurement-error probabilities are not
substituted. The exact posterior update is p_new = normalize(p_old M).
At each stopping point choose joint MAP syndrome/logical class for
a virtual recovery, maximizing strict success (zero residual syndrome
and logical identity). The model does not use an oracle or a free
perfect syndrome measurement. Conditional logical fidelity is reported
separately; strict success is a more demanding metric.

Compare three decoders on identical sampled records:
- full_history: all measured syndrome and flag records;
- syndrome_history: all measured syndrome records, marginalizing flags;
- latest_record: only latest syndrome and flag, predictive prior
  averages over earlier records using the same known circuit kernel.
Their posterior estimators are exact; observed strict and logical error
metrics are Monte Carlo estimates. Default 8000 histories, seed 3501.
The expected one-round strict success is computed independently from
the exact joint distribution; agrees with EXP-034. Paired error bars
are sample standard errors, not experimental confidence intervals.

## Electronic lifetime cost

All time per round uses the actual modeled serial schedule, not
EXP-032's assumed 20 ms round. Active-only uses participating ions
in 7S with optimistic instantaneous perfect storage switching.
All-control uses every ion in 7S throughout; ideal-storage is
an optimistic bound with storage loss rate everywhere. Electronic
loss is assumed state-independent, independent of Pauli faults, and
perfectly detected, with all trials having any loss aborted, no
replacement. For r rounds exact survival is S_round^r. Sample
conditional Pauli histories even when survival is very rare;
multiply fidelity and strict success by exact survival to count
abort as zero. A hypothetical loss-free conditional metric can still
be calculated at zero survival, but is not an achievable success rate.
No elapsed time for abort detection/retry or prior resource preparation
is added. Losses and timing are sensitivity parameters, not measured
thorium behavior. Shelving access, heralding and storage-preserving
readout are not demonstrated.

## Reference results, five rounds (default seed 3501, 8000 histories)

| Case | Elapsed s | Survival probability | Strict history | Strict latest | Overall F_avg history |
| --- | ---: | ---: | ---: | ---: | ---: |
| Bare | 3.0351 | 4.93337e-5 | 67.975% | 62.300% | 3.99644e-5 |
| Interior flag | 4.5326 | 3.58255e-7 | 59.4875% | 52.0000% | 2.74423e-7 |
| Ideal-storage flag | 4.5326 | 1 | 59.4875% | 52.0000% | 0.766 |
| Fast flagged sensitivity | 1.2532 | 0.0200304 | 79.2375% | 69.9625% | 0.0174915 |

Strict history/latest values are conditional on the no-loss branch.
Interior flag syndrome-history-alone = 57.5125%. Full record improves
strict success by 7.4875 percentage points compared to latest record
and 1.975 points compared to syndrome-history-only. Paired standard
errors ~0.420 and ~0.277 percentage points respectively. The extra
flagged operations and additional rounds impose severe survival costs.
Fast case assumes fourfold shorter MS and local overhead at unchanged
noise, an uncalibrated sensitivity scenario rather than physically
demonstrated improvement. Storage operation is similarly a bound, not
proof of a working device. More rounds do not ensure greater overall
fidelity.

Outputs: results/EXP-035/circuit_temporal_summary.json and
temporal_circuit_comparison.csv. Ten cases, five stopping times each,
three decoders. CLI --runs, --seed, --output-dir. Earlier experiments
remain unchanged.

## Next gap

Explore lifetime-aware scheduling and adaptive stopping, quantitatively
compare cost of another extraction round against confidence gain, and
include candidate storage/control duty cycles, reset and retrieval
overhead. Then persistent leakage, shared-mode correlated fault models,
QCCD transport and physical ancilla operations. A calibrated
fault-tolerance threshold requires actual physical channels and
logical-gate circuits, not simply an ideal decoder.
