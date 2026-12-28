# EXP-030 — Bell-resource purification and finite-bank yield

> **Archive note** · Use the [current installation guide](../../README.md#quick-start) for this combined repository. The original add-on commands and verification counts below are historical.

## Purpose

Continue the 229Th3+ nuclear-qubit QCCD/EPC project by improving Bell
resources BEFORE a computational nuclear-qubit state is committed.
Study recurrence purification, imperfect local operations, acceptance
probability, memory aging, fidelity versus resource cost, and the
probability that a finite bank can supply an entire entangled register.
This is theoretical, not a calibrated thorium experiment. Local CNOT,
basis rotation, measurement, classical comparison, heralding, presence
screening and independent parallel resource preparation remain physical
research requirements. Earlier modules/project README are not modified.
Requires EXP-025/026/027 and their dependencies (NumPy, SciPy, pytest).

## Raw resource bank and noise

Use EXP-026 ResourceModel's underlying true Bell-resource density
from EXP-024's success Gram matrix, before EXP-025's local
teleportation errors. Apply EXP-025 memory on both halves for
the fixed preparation hold plus chosen age (default 1 slot=55 ms).
Apply ideal bilateral Bell dephasing (random bilateral Pauli twirl),
so the pair is represented by Bell probabilities in order
I, X, Z, XZ on Bob's half of |Phi+>. This is an ensemble density,
not a classification of individual pairs or knowledge of hidden errors.

For a true herald, pair is assumed present. False heralds have a chosen
probability of a present but maximally mixed pair (EXP-025's
false_resource_output_fraction, default 0.5). Assume an ideal
nondestructive presence screen discards absent pairs before purification.
This screen is an additional unverified capability: it is not
demonstrated by EXP-024/025 mathematical failure flags. True/false
present pairs are not distinguished by the screen. If t=P(true herald)
and f=P(false herald), raw usable probability is t+f*present_fraction.
The normalized raw Bell mixture weights are

    (t * true_aged_weights + f*present_fraction * (1/4,1/4,1/4,1/4))
    / (t+f*present_fraction).

Optional extra independent Pauli bit/phase flips and depolarizing
noise act on the raw resource after Bell twirl. Default deliberate
stress case: 2% bit flips and 8% phase flips, zero extra depolarization.
These are assumptions, not measured errors or a change to actual
EXP-026 parameters. Include case without extra noise. No local
teleportation gates have yet been applied. Default usable probability
~0.213543 per optical attempt under previous link/herald assumptions.

The raw pairs are assumed independent and identically distributed, all
at the same chosen age. Correlated generation noise, heterogeneous
memory age, false presence measurements and real scheduling are not
simulated. Use EXP-026/028 for actual bank timing studies. Fixed-age
batch model is not a complete bank implementation or guarantee of
resource availability.

## Bilateral recurrence and acceptance

Two pairs are consumed at each round. Alice performs local CNOT from
pair 1's qubit to pair 2's qubit; Bob does the same independently.
Measure pair 2 in Z and keep pair 1 only when the reported outcomes
agree. No individual Bell label measurement or oracle. Let each pair's
label be x + 2z. Bilateral CNOT maps:

    source: (x1, z1 XOR z2)
    target: (x1 XOR x2, z2).

True equal outcomes mean target x=0. Each classical measurement bit
flips independently with probability e; parity flips with
q=2e(1-e). Accept true equal parity with probability 1-q and true
unequal parity with probability q. Accepted unequal outcomes are
false agreements, counted explicitly; they are not heralded high-fidelity
pairs. Rejected rounds discard both pairs; accepted rounds consume the
target and retain exactly one source. No stored unknown computational
input participates. No cloning or postcommit retry.

For a phase-check round, apply bilateral Hadamard before CNOT and on
the retained source after measurement, interchanging x and z. This
detects phase errors at the cost of possibly propagating bit errors.
Before and after basis changes we apply effective independent single-qubit
depolarization to the operated qubits. Each local CNOT has a
two-qubit depolarizing channel with probability d: replace local two
qubits by maximally mixed state, leaving the other side untouched.
For an ideal bilateral CNOT followed by such noise on either side,
the Bell-diagonal joint label becomes uniform on 16 labels (the
two-pair state has maximally mixed local reductions). Combined
probability is 1-(1-d)^2. Default d=0.005, basis depolarization=0.001,
measurement bit error e=0.005. These are channel conventions, not
measured gate infidelities. No pulse-level Hamiltonian, leakage or
correlated local gate errors are included.

Before each round apply local amplitude damping and dephasing on
both halves of both pairs for round_s (default 20 ms), followed by
ideal Bell dephasing. This is a lumped memory approximation; actual
waiting/communication/feedback errors and noise during gates are not
time-resolved. Twirl operations are assumed ideal with no extra time
or cost and may discard useful error bias. A separate Werner-twirl
strategy starts and finishes each round with weights
(F, (1-F)/3, (1-F)/3, (1-F)/3) and uses bit checks.
For ideal gates, readout and memory the Werner recurrence agrees with
the standard formula:

    a = (1-F)/3
    P_accept = F^2+2 F a+5 a^2
    F_new = (F^2+a^2)/P_accept.

The test suite compares analytic Bell labels against an independent
16-dimensional density matrix simulation of both CNOTs, explicit
measurement outcome projection, phase rotations and modeled gate
noise. This verifies implementation consistency, not real hardware.

Strategies: bit-only, phase-only, alternating phase then bit, Werner
twirl plus bit, and adaptive choose bit or phase with highest predicted
conditional fidelity at each round (tie higher acceptance). Adaptive
uses ensemble weights only, not hidden errors or actual per-pair quality.
This greedy rule does not optimize final global yield or fidelity.
Finite batch experiments evaluate all depths 0..rounds and report
selected depth satisfying target Bell fidelity (default .98) with
nonzero probability enough pairs, maximizing unconditional destination
GHZ overlap among eligible depths. This is a theoretical depth choice
under assumed priors, not an operational fidelity measurement or
guarantee; tiny availability probabilities are explicitly visible.

## Yield, finite bank and register integration

With accepted fraction P_j at round j, consuming two input resources,
asymptotic large-batch yield Y_j=Y_(j-1)*P_j/2, Y_0=1. Expected raw
pairs per output=1/Y_j (in a replenished independent supply);
expected optical attempts per accepted output=1/(Y_j*raw_usable_p).
These exclude fixed-bank truncation and leftover-pair waste.

Finite stock uses exact count distribution, not just expected counts:
start with min(Binomial(raw_attempts, usable_p), bank_capacity).
For count k at a level, next count ~Binomial(floor(k/2),P_accept).
Odd leftovers and rejected inputs are discarded. Map the entire
probability distribution through every round. Default batch:
256 optical attempts, bank capacity 64, 8 generation workers, up
to four purification rounds. A fresh stock of disjoint pairs each
round is assumed. Cap excess pairs; no new raw resource replenishment
between rounds. 10,000 independent binomial sample runs validate
inventory counts and probability of enough pairs, with standard
errors. For very rare events use exact distribution, not zero MC
observations as proof of impossibility.

The batch wall estimate = ceil(attempts/min(workers,capacity)) *
slot_s + rounds*round_s. This assumes enough parallel local
purification stations per round, pays full generation budget,
and omits unmodeled control, twirl overhead, waiting and transport.
It is an optimistic timing proxy, not real-time simulation; raw pairs
do not individually age during batch filling. Report explicit
memory age and round duration sensitivity instead of claiming actual
throughput.

For n-qubit handoff, enough stock means at least n final pairs.
No computational data is committed if insufficient stock. Once
available, apply EXP-025 local teleportation errors only once, plus
effective commit-duration idle memory, then EXP-027 exact GHZ and
reference identity-channel formula. Data assumed available after
resource preparation; earlier data queue or storage is not modeled.
State-independent postcommit erasure reduces delivery probability by
(1-erasure)^n. Complete destination is valid-dimensional, not
necessarily correct. Conditional GHZ fidelity is state overlap for
an n-pair successful handoff. Unconditional GHZ overlap multiplies
this by exact probability enough and postcommit survival; insufficient
resource yields no destination, not failed preservation at source.
This does not include EXP-029 additional correlated phase block or
full system circuit. Scaling sweep varies n without increasing bank
capacity; no claim of scalable fault-tolerance.

## Illustrative numerical results

Default stress case, adaptive phase/bit sequence:

| Depth | Bell fidelity | Asymptotic yield | Raw pairs/output | P(enough 4) | Conditional register GHZ |
|---:|---:|---:|---:|---:|---:|
| 0 | 89.5490% | 100% | 1.00 | ~100% | 66.80% |
| 1 | 94.3426% | 41.45% | 2.41 | ~100% | 78.09% |
| 2 | 96.5686% | 18.688% | 5.35 | 99.987% | 86.13% |
| 3 | 98.4195% | 8.621% | 11.60 | 79.755% | 92.36% |
| 4 | 98.5453% | 4.142% | 24.14 | 0.0019% | 92.93% |

With target .98, depth 3 chosen. Depth 2 actually maximizes unconstrained
unconditional four-qubit GHZ overlap for the default batch (~85.77%,
versus ~73.37% at depth 3), and depth 4 nearly exhausts a 64-pair
bank for four simultaneous outputs. With larger bank 128 and 512
attempts the probability of enough at depth 3 is ~99.9897%.
No extra raw noise case starts at 99.2655% Bell fidelity; no
purification wins under these assumed local error rates. Ideal local
operations reach 99.9380% at depth 4 but still incur low yield.
2% CNOT depolarizing case best fidelity ~96.1258%, below .98 target.
Phase-biased input shows that bit-only checks can worsen fidelity.
These results demonstrate tradeoffs of the mathematical model; no
real device improvement or physical presence screen is established.

## Run in Windows PowerShell

    Expand-Archive -LiteralPath "$HOME\Downloads\EXP-030-add-on.zip" -DestinationPath . -Force
    ..\.venv\Scripts\python.exe -m pytest tests\test_exp030_purification.py -v
    ..\.venv\Scripts\python.exe -m th229_qccd.exp030_purification

Or run run_exp030.ps1, which runs focused tests followed by simulation.
124 focused tests and 1317 locally available integration tests passed.
Expected cumulative Windows total 1504 if earlier expected 1380
tests remain installed. Full Windows project not run here. The installed
anyio pytest plugin emitted a deprecation warning unrelated to experiment
behavior.

Outputs in results/EXP-030 (or --output-dir):
- purification_summary.json
- purification_cases.csv
- werner_sweep.csv
- gate_error_sweep.csv
- register_yield_sweep.csv
- nominal_batch_mc.csv

16 scenarios, 40 Werner rows, 35 gate-error rows and 25 register-size
rows. --runs and --seed set binomial Monte Carlo comparison.
Re-running replaces matching outputs only.

## Research anchor and roadmap

Bennett et al., Phys. Rev. Lett. 76, 722 (1996),
https://doi.org/10.1103/PhysRevLett.76.722
standard recurrence entanglement purification. The present Bell-diagonal
noise and finite-bank analysis uses a simplified bilateral recurrence
with illustrative thorium interface models; it does not establish
physical implementation or reproduce device measurements.

EXP-031: leakage-aware fault handling and encoded handoff / elementary
quantum error detection, distinguishing erasure, Pauli error and
unflagged failures. Later: syndrome cycles, quantum error correction,
physical herald/readout/reset, QCCD transport/split/merge/junction/
reorder, recooling preserving nuclear information, two-qubit
benchmarking, network scheduling and scalability. Continue separate
digital, annealing, analog and networking branches. No fixed
stopping experiment number.
