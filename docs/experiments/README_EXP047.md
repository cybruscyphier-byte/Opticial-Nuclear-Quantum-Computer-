# EXP-047 — Steane logical gates and circuit-level QEC with persistent leakage

> **Archive note** · Use the [current installation guide](../../README.md#quick-start) for this combined repository. The original add-on commands and verification counts below are historical.

Computing species: **229Th3+** nuclear ground/isomer qubits in the
active electronic control manifold. This milestone adds a seven-qubit
CSS code with transversal logical H, S and CNOT, noisy syndrome
extraction, persistent leakage and realistic accounting of syndrome
gate overhead. It extends the earlier five-qubit handoff/flag and
temporal-correction experiments rather than overwriting them.

## Run (Windows PowerShell from the project root)

```powershell
Expand-Archive -LiteralPath "$HOME\Downloads\EXP-047-add-on.zip" -DestinationPath . -Force
..\.venv\Scripts\python.exe -m pytest tests/test_exp047_logical_qec.py -v
..\.venv\Scripts\python.exe -m th229_qccd.exp047_logical_qec
```

Alternate `run_exp047.ps1`. Default `--runs 3000 --rounds 3 --seed 229
--output-dir results/EXP-047`. No new project dependencies.
Requires EXP-031, EXP-045, EXP-046 and existing transitive modules.
The package changes no preceding experiment modules, tests or README.

## Ideal code verification

Steane [[7,1,3]] uses the Hamming parity-check matrix with nonzero
three-bit columns 1 through 7. Its three X and three Z generators
have weight four and commute. Codeword |0_L> is the equal superposition
of the 8 binary row-space codewords; |1_L> is its bitwise complement.
Logical X and Z are transversal X and Z on all seven data ions.
Physical H on all seven implements logical H; physical S-dagger on
all seven implements logical S (up to overall phase). Transversal
CNOT between corresponding ions implements logical CNOT. Tests
verify the actual noiseless codeword transformations as well as
Pauli frame propagation. Phase sign of S vs S-dagger does not affect
the binary symplectic Pauli frame, but is checked by codeword tests.

The CSS decoder chooses for each binary syndrome the minimum weight
outside indicated erasure sites, then minimum total weight, then
a deterministic mask order. Separate X and Z decoding is not a
maximum-likelihood joint X/Z/noisy-syndrome decoder. All 21
single-Pauli errors and every pair of located erasures with every
Pauli assignment are checked under ideal syndrome readout.

Separate exact one-round ideal recovery sweeps:
* Five-qubit distance-three code (EXP-031 lookup) vs Steane 7, under
  the SAME independent total nonidentity depolarizing Pauli
  probability p per physical qubit. Enumerate all 4^5 and 4^7 errors,
  recover with the chosen minimum-weight decoder; compare logical
  nonidentity probability to p. Perfect preparation, checks, correction,
  no leakage or gate cost in this benchmark.
* 3/5/7-qubit repetition majority-code binomial failure against pure
  independent bit flips (or pure phase flips in rotated basis).
  Repetition codes do not correct both error types at once, so these
  curves must not be compared as full quantum depolarizing codes.

## Circuit-level workload and noise

Two logical blocks, 14 data ions and 2 reusable syndrome ancillas
(one per block). Encode is assumed ideal at t=0. A round contains
transversal H on both blocks, ideal virtual logical S on A, paired
transversal CX A->B, then six checks per block. For each generator:
Z check via fresh |0> ancilla and four data-to-ancilla CX; X check
via |+> ancilla, four ancilla-to-data CX, final H and Z measurement.
Ancilla reset, prep bit error and measured bit error explicitly drawn.
Checks for both blocks are parallel, as are corresponding logical
gates. No extra routing, spectator calibration, split/merge or
parallel optical hardware validation assumed. This is bare ancilla
extraction (hook faults can propagate), NOT a fault-tolerant flag
circuit. Previous EXP-034 is a separate flag-ancilla model.
The decoder uses the latest syndrome only, not Bayesian history
from EXP-035. Recovery is an ideal Pauli-frame update.

All live H gates have independent conditional nonidentity Pauli
probability p1 and independent leakage probability leak1; CX has
uniform 15 nonidentity Pauli faults with probability p2 and equal
independent per-ion leakage. During idle, Pauli twirl of nuclear
amplitude damping and Markov phase loss, plus state-independent
electronic erasure. The optional common Z rate samples parity of
Poisson events on waiting live data. It is a correlated-Pauli proxy,
not the continuous Gaussian persistent process of EXP-046. Driven
loss and idle loss are not applied simultaneously to addressed data.
Ancillas are prepared fresh each check, receive gate faults and
measurement-period leakage and readout error. Microscopic reset,
ancilla unwaited evolution, finite state-preparation fidelity beyond
bit flip, ancilla fluorescence crosstalk and exact time-dependent
multilevel channels are omitted. S is ideal zero-time virtual phase
tracking, including frame compatibility with later operations.

### Inherited physical scenario

Recompute EXP-046 nominal X and MS metrics. For an assumed conditional
uniform Pauli channel in dimension d, nonidentity probability is
(d+1)/d times (1-Favg_conditional), clipped to 1. Use d=2 for X
proxy (also H) and d=4 for MS. MS-to-CX conversion is a sensitivity
approximation, one MS and two local-rotation fault proxies:
p2 = 1 - (1-p_MS)*(1-p1)^2. This approximates any nonidentity
fault occurrence, not exact composition (cancellations ignored).
Per-participant leakage = 1 - sqrt(MS_survival)*X_survival, assuming
independent MS/local leakage. Duration CX = MS time + 2 carrier pi
times, H time = carrier pi time. Active idle loss 1/0.6 s^-1,
effective nuclear T1 from EXP-046; .1/s independent and common
dephasing proxy rates each. These values are not measured hardware
calibration and the Pauli twirl removes coherent and nonunital
effects. Do not infer a physical fault-tolerance threshold.

Cases: ideal numerical limit, synthetic low error, same synthetic
low error but no data-leak repair, hypothetical improved control
(1% of inherited gate/leak probabilities and idle electronic rate,
additional favorable noise settings), and nominal EXP-046 proxy.
The latter is a stress case. The improved-control settings are not
an engineering prescription or demonstrated improvement.

### Persistent leakage and replacement

A leaked data site persists across gates and rounds. A subsequent
CX involving an unavailable participant skips its ideal Pauli
propagation, may inject a uniform random Pauli on the surviving
partner, and randomizes a contacting syndrome ancilla readout.
A detected ancilla leak invalidates that block's correction round;
a missed one behaves as random output. This is an explicit reduced
fault model, not a quantum channel for the full leaked multilevel
system; missing entangling operations cannot in general be captured
by Pauli errors. Conditional fidelities are optimistic proxies.
Ancillas are replenished at the next reset. Data are checked before
each correction round with configurable flag efficiency and false
flag probability. Successful detected-site replacement is modelled
as complete local depolarization I/2 (uniform Pauli), and its location
is supplied to the CSS decoder. False flags also replace an ion.
Failed replacement or missed leakage persists. More than two flags
in a block in one round conservatively aborts the joint attempt;
record counts and continue the simulation for accounting. No
physical coherent reset of an unknown state is claimed. A leaked
site present at final measurement is an unconditional failure.
New leakage during extraction may only be repaired at the next round.

## Fair comparisons and reporting

Same two-logical/physical-qubit H, S, CX workload for all three modes:
encoded, uncoded with idle equal to the extraction/repair schedule,
uncoded native without QEC time. Uncoded sites are not repaired
because their arbitrary unknown states cannot be reconstructed from
an erasure; final leakage counts as failure. Encoded mode gets an
ideal terminal CSS decoder for an optimistic logical residual
diagnostic; separately report strict codespace+identity before this
terminal operation. No measurement of the desired application state:
success is joint identity of the residual Pauli relative to the
ideal circuit on arbitrary logical inputs, with modelled lost/aborted
shots counted as failure. For this Pauli+state-independent-erasure
proxy, Favg=(4*identity_success+retention)/5; block error values also
count any joint abort/leak as a failure. Conditional metrics never
replace unconditional metrics. Monte Carlo standard error measures
sampling uncertainty only; zero observed successes/failures does not
prove zero underlying probability. Comparisons use same seed per
case, not shot-paired statistically independent draws, and point
estimates are not claims of statistical significance.

For default schedule, one extraction round occupies 0.912536 s,
assuming full parallelism across two blocks; three rounds use 165
physical CX gates, 78 H gates, 21 virtual S gates and 36 ancilla
resets/measurements each, plus 42 data flag checks. Data-repair wait
is fixed and parallel even if no flagged ions. Encoding, final
decoding, shuttling and hardware reset overhead beyond this proxy
excluded; EXP-048 addresses architecture scheduling. No universal
logical gate set, non-Clifford gadget, surface code, full
fault-tolerance threshold, magic-state factory or experimental
syndrome protocol established.

Output files in results/EXP-047:
* logical_qec_summary.json: complete settings, inherited baseline,
  case/mode trajectories, gate counts, code sweep and comparisons.
* cycle_metrics.csv: per-round retention, logical error and resource
  counters, conditional/unconditional diagnostics.
* logical_physical_comparison.csv: joint failure for same workload,
  matched duration vs native and encoded.
* ideal_code_scaling.csv: ideal decoder code-size sensitivity.

EXP-048 will address parallel multi-zone scheduling and scaling;
EXP-049 integrated workloads, cooling/reset and EPC resources;
EXP-050 consolidated simulator and remaining experimental validation.
