# EXP-020 — Single-qubit randomized benchmarking

> **Archive note** · Use the [current installation guide](../../README.md#quick-start) for this combined repository. The original add-on commands and verification counts below are historical.

## Purpose

Benchmark universal single-qubit control of the proposed 229Th3+
nuclear qubit in the QCCD architecture. Build on EXP-017 physical
channels, EXP-016 readout, EXP-018 idle and EXP-019 storage. No earlier
source files are overwritten. Requires EXP-013 through EXP-019,
NumPy, SciPy and pytest, already in the project environment.

## Protocol and compiler

Generate all 24 single-qubit Clifford elements modulo global phase
using signed Pauli permutations and breadth-first search over
Rx(+/-pi/2), Ry(+/-pi/2), Rz(+/-pi/2). Shortest primitive-count
compilation is deterministic; virtual Z is an ideal phase-update
assumption, not a physical pulse. The identity has an empty
decomposition. The nominal physical pi time of 4 ms follows the
inherited electron-bridge benchmark. Different Cliffords have
different durations and noise; this compiler is not time optimized.
Construct an exact group multiplication and inverse table.

For each m in 0,1,2,4,8,16,32,64,128, independently sample 64
uniform random Clifford sequences (default seed 229). Start from
ideal logical |0>. Apply the noisy physical channels for each
random Clifford and the compiled inverse of their ideal product
(including noise on recovery). m excludes the recovery. For
interleaved RB insert the compiled X Clifford after each random
Clifford, including the X in the ideal product before inversion.
The same random sequences are used across comparable scenarios.
The reported direct X fidelity is for that compiled X, not a
separately optimized primitive.

Track all four EXP-014 states throughout (G,E,M,L); no
renormalization or resetting between gates. Report actual target
population P0, P1, logical survival P0+P1, signed contrast P0-P1,
outside and intermediate population. Conditional zero = ratio of
ensemble means P0/(P0+P1) is survival-weighted, not heralded
classification. The inherited EXP-016 count assignment model
produces reported zero probability (may misclassify leakage).
Optional simulated multinomial count draws (200 per sequence by
default) yield empirical reported-zero probabilities; sequence
standard errors are descriptive simulation statistics, not
confidence intervals on actual hardware. No additional preparation
noise is introduced here. Seed and shot count are configurable.

## Scenarios

- Ideal lifted Clifford matrices: mathematical recovery control
  (not physical EXP-017 pulse channels).
- Synthetic depolarizing (p=.98) with no leakage.
- Synthetic depolarizing (p=.98) plus survival s=.99 per gate.
  An error channel is deliberately applied even on the identity and
  inverse for these analytic verification cases. With n=m+1,
  P0=s^n(1+p^n)/2, survival=s^n; with interleaving n=2m+1.
- Inherited physical Clifford channels, including electronic loss,
  intermediate population, branching, re-excitation and no reset.
- Interleaved X.
- Fixed +5% pulse-duration error (systematic across each circuit).
- Physical Clifford sequence with one EXP-019 same-ion storage
  roundtrip at midpoint (10 ms hold, two 1 ms hypothetical pulses).
- Same storage with .99 environmental visibility per transfer.
- Equal-total-duration direct EXP-018 idle at midpoint (12 ms).

The storage adapter maps logical inputs into the EXP-019 control
code and retrieves the projected output; residual E at entry and
unreturned storage or outside states at exit are mapped to LOSS.
Cross-coherences with unresolved states are discarded. This is a
CPTP conservative interface convention, not a heralded transfer.
Direct idle uses the inherited physical four-state idle map, which
can retain or decay residual E. Storage is same-ion electronic
manifold transfer, not yet EPC inter-ion handoff. No remote
entanglement, optical resource preparation, or QCCD ion transport
is modeled by this insertion. Both insertion scenarios use the
same total nominal elapsed time; no switching overhead included.

## Metrics and cautions

Calculate the uniform direct mean Clifford fidelity over all six
Pauli eigenstates for each gate, with leakage counted as failure.
Report average leakage from logical inputs, survival-weighted
conditional fidelity, and return/seepage probabilities from E
and LOSS (and their uniform average). Those direct simulated
metrics are not extracted solely from randomized measurement.

Fit A p^m+B to both true and reported zero probabilities; fit
A p^m to signed contrast and A s^m+B to survival. The fits are
unweighted descriptive least squares; flat traces marked
nonidentifiable; no uncertainty estimate for the fit parameters.
P0 can include loss-related decay as well as depolarization.
The conventional single-qubit formula r=(1-p)/2 and
interleaved proxy (1-p_int/p_ref)/2 are printed only as model
diagnostics; an out-of-range ratio is flagged, not clamped.
Gate-dependent control errors, leakage, return/seepage and
SPAM can alter decay shape. The fit proxies do not rigorously
estimate actual physical average infidelity or individual gate
error under these conditions. The direct known-channel fidelity
and logical survival are the primary metrics here. This experiment
is a leakage-aware simulation, not a full experimental leakage-RB
inference with formal error bounds, and does not establish
fault tolerance. More sophisticated leakage RB, coherent noise
models, simultaneous RB and two-qubit benchmarking remain future work.

References:
- Magesan et al., Phys. Rev. Lett. 106, 180504 (2011).
  https://doi.org/10.1103/PhysRevLett.106.180504
- Magesan et al., Phys. Rev. Lett. 109, 080505 (2012).
  https://arxiv.org/abs/1203.4550
- Wood and Gambetta, Quantification and characterization of leakage
  errors, Phys. Rev. A 97, 032306 (2018).
  https://arxiv.org/abs/1704.03081

## EPC V3.0 architecture integration (Paul Nwekpa's proposal)

Retain the existing QCCD foundation and extend the roadmap with the
new user-supplied EPC V3.0 specification. The core computing principle
is rolling handoff of the arbitrary latest nuclear state, including
entanglement with other computational qubits, to prepared fresh
physical memories; the previous ion may be reset/recycled, not cloned.
A provisional 29-minute active T2 is only a design assumption.
Handoff does not undo accumulated quantum-information errors.
Compare stationary vs rotating under identical exponential and
independent quasi-static noise, including latency, transfer failure,
correlation and resource overhead. Optimize handoffs adaptively.

After foundation benchmarking, investigate physical sidebands,
two-ion entanglement and phonon SWAP as local reference, then detailed
nuclear-photonic interface Hamiltonians, cavity emission/absorption,
heralded resource preparation before data commitment, local
teleportation/Pauli tracking, coherence-preserving routing,
multi-qubit handoffs, reset and resource scheduling, and error
detection/correction. Gate-based, annealing and analog computing
must each preserve their relevant dynamics; verify separately.
EXP-019 and EXP-020 storage benchmarks are inputs to these studies,
not proof of rolling handoffs. QCCD shuttling, junction transport,
splitting/merging, recooling, device-level scaling and comparison
with established ions remain mandatory.

Keep the networking architecture separate: local migration of
existing remote entanglement without continuous emissions; candidate
Yb-171 DFS memories and Ba-138 sympathetic cooling, Th alternative.
EQCP (six logical memories) prepares, purifies, statistically
verifies and manages resources; EQP (three logical memories)
performs operations; EQCMP authenticates classical coordination.
No half-photons, no cloning or free entanglement generation.
Heralded connection resources, bilateral parity purification
consuming independent pairs, sacrificial XX/YY/ZZ Bell witnesses,
resource-bank inventory, adaptive purification, routing/multiplexing,
protected memory/interface separation and physical replenishment
must be independently modeled. Classical traffic cannot create
remote entanglement or enable superluminal communication.
The original V3.0 specification remains the detailed design record;
this summary integrates it without claiming novelty or laboratory
success. No arbitrary final experiment count.

## Run in PowerShell

    ..\.venv\Scripts\python.exe -m pytest tests\test_exp020_benchmarking.py -v
    ..\.venv\Scripts\python.exe -m th229_qccd.exp020_benchmarking
    ..\.venv\Scripts\python.exe -m pytest -q

Or .\run_exp020.ps1 for focused tests and simulation.
Optional --samples 128 --shots 1000 --seed 229 --output-dir PATH.
Outputs: results/EXP-020/rb_summary.json and rb_traces.csv.
Matching output files are overwritten in the selected directory.

66 focused tests, covering group completeness/inverses, compilation,
ideal circuits, exact synthetic decay, fit validity, CPTP,
storage adapter, readout sampling reproducibility, and file output.
Expected full Windows suite: 596 (530 + 66). Local integration
covers EXP-013 through EXP-020.
