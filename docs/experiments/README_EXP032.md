# EXP-032 — Repeated syndrome cycles and temporal decoding

> **Archive note** · Use the [current installation guide](../../README.md#quick-start) for this combined repository. The original add-on commands and verification counts below are historical.

For the 229Th3+ nuclear ground/isomer qubit QCCD/EPC computer. Extends
EXP-031's stabilizer labels, erasure instrument and EXP-030 purification
handoff. This is a phenomenological simulation, not a hardware result.

## Run from your existing Windows project root

```powershell
Expand-Archive -LiteralPath "$HOME\Downloads\EXP-032-add-on.zip" -DestinationPath . -Force
..\.venv\Scripts\python.exe -m pytest tests/test_exp032_temporal_qec.py -v
..\.venv\Scripts\python.exe -m th229_qccd.exp032_temporal_qec
```

Alternatively run `powershell -ExecutionPolicy Bypass -File .\run_exp032.ps1`
to run focused tests and simulation. Uses already installed NumPy/SciPy and
previous EXP-013,018,019,021,024,025,030,031 modules; no new dependencies
and no earlier files overwritten.

## Thorium-specific inputs and provenance

- |0> = nuclear ground state of 229Th3+, |1> = nuclear isomer of 229Th3+.
  The electronic manifold is an auxiliary control/storage degree of freedom,
  not a different isotope or an electronic-state qubit.
- EXP-018 uses the project's 1400 s nuclear half-life anchor, converted to
  T1 = 1400/ln(2) = 2019.773 s. This is not a measured coherence time.
- EXP-013's candidate 7S control lifetime benchmark is 0.6 s and the
  electron-bridge pi-pulse benchmark is 4 ms. A 20 ms syndrome cycle is
  **an assumption**, not a circuit derived from five 4 ms pulses.
- EXP-019's candidate 5F5/2 storage manifold with zero additional loss as
  a baseline is optimistic; a nonzero loss sensitivity case is included.
  No shelving/retrieval pulses are simulated here. Ideal syndrome access
  in the storage scenario must still be demonstrated. No actual
  electronic-manifold switching or ancilla readout sequence is modeled.
- Reuse EXP-030/031 computed handoff Pauli weights, erasure and finite
  bank distribution at depths 2 and 3; no performance parameter is
  taken from a different ion species.

Default unknown parameters: pure dephasing 0.1 s^-1, extra erasure 0.1%
per round, flag efficiency 98%, false flag 0.1%, syndrome bit error
4%, aggregate data depolarization 0.2% per round, aggregate final logical
depolarization 0.1%. All are sensitivity assumptions, not calibrated
thorium rates. Control electronic leakage is 1-exp(-t/0.6 s); candidate
storage leakage is 1-exp(-storage_loss_rate*t). Union with extra loss
uses independent-event multiplication. Nuclear relaxation and pure
dephasing give b=exp(-t/T1), c=exp[-t(1/(2T1)+gamma_phi)].
The I,X,Z,Y memory Pauli probabilities are (1+2c+b,1-b,1-2c+b,1-b)/4,
the Pauli twirl of amplitude damping and dephasing, not the actual
untwirled, nonunital channel. Thus state-dependent relaxation and
coherent/correlated effects are intentionally lost.

## Method

Code blocks: unencoded, three-qubit bit and phase repetition, and
five-qubit distance-three stabilizer code as in EXP-031.
One logical qubit is encoded; error classes are syndrome and logical
Pauli label (binary XOR group). The simulator samples independent
incremental Pauli errors and masks each round, including assumed erasure
replacement by a maximally mixed qubit and imperfect flags. If the flag
threshold is exceeded (distance-1 by default), the trial is permanently
aborted. No correction pulses are propagated; all intermediate operations
are represented by a deferred Pauli frame and ideal stabilizer
measurement with classical readout errors. Dynamics of ancilla extraction,
leakage persistence without replacement, correlated and propagated gate
faults are omitted.

The exact Bayesian filter for a recorded history updates
P_t(x) proportional to P(obs_t|syndrome(x)) times
sum_y P_(t-1)(y) P(mask_t, x XOR y).
The snapshot comparator uses the same known noise model and observed
latest mask/syndrome, but averages over previous records conditional
on earlier survival. It is not a naive decoder with a mismatched prior.
Both choose the most probable marginal logical class and then the most
probable syndrome conditional on that class. One hypothetical final
decoding/output overhead is applied at each reported stopping point;
this overhead is not repeatedly accumulated. A residual syndrome is
reported separately. For uncoded there is no syndrome and no extraction
or final decoding overhead.

The decoder uses exact probabilities; the performance curves are Monte
Carlo estimates from matched physical histories, default 8,000 trials
per case, seed 3201. Paired improvement is snapshot error minus temporal
error, with a sample standard error; finite-sample zero estimates do not
prove zero physical errors. For aborts fidelity is zero rather than
silently postselected. Precommit resource shortfall is a timeout;
overall fidelity multiplies conditional-on-ready outcomes by exact
finite-bank readiness. Initial handoff applies only before round 1,
not at every round. Handoff latency prior to round 1 is not counted in
reported cycle elapsed time. Pair and round independence assumed.

## Outputs

`results/EXP-032/temporal_qec_summary.json` and
`results/EXP-032/cycle_comparison.csv`. Optional CLI flags:
--runs, --seed, --output-dir. Eleven cases with ten stopping times each.

Reference run (seed 3201, 8000 trials, ten 20 ms cycles; conditional
logical error among accepted, then unconditional average fidelity):

| Case | Temporal error | Snapshot error | Overall temporal Favg |
| --- | ---: | ---: | ---: |
| Storage five | 2.275% | 7.725% | 98.483% |
| Storage uncoded | 0.9055% | 0.9055% | 97.421% |
| Control five | 5.6706% | 38.8032% | 95.871% |
| Depth-2 handoff then storage five | 3.800% | 14.725% | 97.358% |
| Depth-3 handoff then storage five | 2.8625% | 12.1625% | 42.876% |

The unencoded comparator has lower conditional error in the baseline
but lower acceptance and unconditional fidelity. Do not interpret this
as general QEC advantage or experimentally verified performance.

## Roadmap

Next: explicit syndrome-extraction circuits with ancilla initialization,
measurement, gate scheduling and propagation of physical errors through
the 229Th3+ code block. Later: correlated noise, leakage persistence,
physical recooling and transport, logical gates and fault-tolerant
threshold analysis, integration into QCCD and networking architectures.
