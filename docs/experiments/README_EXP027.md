# EXP-027 — Multi-qubit coherent register handoff

> **Archive note** · Use the [current installation guide](../../README.md#quick-start) for this combined repository. The original add-on commands and verification counts below are historical.

## Purpose

Extend EXP-026's finite Bell-resource bank to the transfer of an entire
entangled 229Th3+ nuclear-qubit register in the proposed QCCD/EPC
architecture. Test coordinated precommit reservation, Bell/GHZ
coherence, partial commitments, postcommit erasures, resource aging,
and shared optical-phase uncertainty. This is an independent
single-register job simulation with a fresh resource bank for each trial,
not a full continuous circuit or many-register workload. EXP-026
and earlier dependencies are required.

The model assumes herald instruments, parallel source/receiver memories,
local teleportation gates and independent Bell resource preparation
from EXP-025/026. These are not demonstrated hardware for thorium.
No physical rollback, cloning, deterministic remote gate or atomic
quantum transaction is claimed. No earlier project module or README
is overwritten.

## Scheduling and failure handling

The inherited Bank parameters set capacity, generation workers, commit
workers, warm-up slots, deadline slots, age and estimated-quality
threshold, FIFO/freshest selection and proactive/on-demand mode.
The previous Bank.requests and arrival_interval_slots are not used:
each fresh trial has one register arrival after warmup. Default register
has four unknown data qubits, capacity eight Bell pairs, four generation
workers, four parallel commit workers, 10-slot warmup, 10-slot deadline,
20-slot resource expiration and 0.95 estimated quality threshold.
Default slot is 55 ms including resource hold; local commit takes 10 ms.
The request wait starts AFTER warmup; wall duration includes warmup.

Atomic mode means all n eligible resources must be present and reserved
before any input qubit is consumed. All n are consumed at one slot;
requires at least n configured commit workers. If fewer than n bank
slots exist, this policy cannot commit and will time out. This checks
a scheduling prerequisite rather than a physical atomic transaction.
Loss after commitment is still possible and there is no rollback.

Streaming mode consumes resources as they become available, up to
commit_workers per slot, using input qubit order. Every consumed
resource is single-use. If a flagged failure occurs during streaming,
the model continues assigning resources to the other uncommitted
qubits until the deadline, but never retries an already consumed input.
A separate policy that aborts all later commitments is future work.

For each slot: expire old/low-quality resources, attempt commitments
if data has arrived, then launch generation on free bank slots; freshly
heralded pairs become usable next slot. Deadline includes service at
the final boundary. Selection depends only on age and prior modeled
quality, not on hidden true/false herald labels. Resource generation
and postcommit outcome probabilities are from EXP-025/026.

Final outcome categories are mutually exclusive:
- precommit_timeout: no input consumed, source register remains subject
  to memory noise.
- partial_commit_timeout: some but not all inputs consumed; the entire
  destination is incomplete even if some qubits arrived successfully.
- full_delivery: every destination qubit is valid-dimensional, including
  possible unflagged false heralds; not necessarily correct.
- full_commit_partial_delivery: all inputs consumed, some (but not all)
  output qubits lost/flagged.
- full_commit_no_delivery: all inputs consumed, no valid destination.

The model checks herald/resource conservation and unique commitments.
It distinguishes complete output, genuinely true-herald deliveries,
flagged postcommit losses and uncommitted source qubits. It cannot
establish recovery of a distributed or partly erased unknown register.

## Quantum channels and analytical scaling

Input benchmark is |GHZ_n>=(|0...0>+|1...1>)/sqrt(2), n=2 is a Bell state.
The simulator propagates the exact action of each independent local
qubit channel on the four matrix units. True-herald resource weights
come from EXP-026's aged Bell state and EXP-025's local teleportation
noise (including misclassified classical Pauli bits and depolarization).
False unflagged delivery is a maximally mixed qubit. Data memory before
commit acts for the queue wait plus lumped commit duration. If streaming
causes early delivery, that output additionally idles until the final
register-resolution time; data_memory rates are assumed at destination
as well. Uncommitted input remains in source memory until resolution.
Independent amplitude damping and dephasing use EXP-025 parameters.
Time-resolved gates and interactions between memory qubits are omitted.

For each local channel:

    E(|0><0|) = diag(p00,p10)
    E(|1><1|) = diag(p01,p11)
    E(|0><1|) = u|0><1| + v|1><0|
    E(|1><0|) = conjugate transpose of E(|0><1|).

All six coefficients are real under the implemented memory + Pauli
channel. The GHZ overlap with the target is

    F_GHZ = (prod p00 + prod p01 + prod p10 + prod p11)/4
            + (prod u + prod v)*D/2.

D is an additional common phase factor. Model one zero-mean Gaussian
random Z-rotation angle theta, standard deviation sigma, shared by all
k delivered qubits at the resolution boundary. The source qubits do
not see this extra phase. Then D=exp(-k^2*sigma^2/2). Report the
normalized GHZ off-diagonal magnitude |prod u + prod v|*D. This is a
specific sensitivity scenario, not a measured correlated-noise spectrum.

The full register identity-channel entanglement fidelity is calculated
separately (relative to an external maximally entangled reference,
not just preservation of GHZ). Given a fixed common phase angle theta,
local F_e = A+B*cos(theta), A=(p00+p11)/4, B=u/2. Multiply across n
qubits, then average over theta with the exact finite Fourier polynomial
(coefficients convolved; harmonic k weighted by exp(-k^2*sigma^2/2)).
For sigma=0, F_e factors into the product of local entanglement
fidelities. Average register gate fidelity against identity is
(d F_e + 1)/(d+1), d=2^n. This is not the product of individual
average gate fidelities. Process metrics are reported only for full
delivery. They treat known Pauli-frame correction as part of the
channel, and condition on a state-independent modeled delivery event.

These closed-form formulas avoid an exponential-size density matrix
for 16 or 32 qubits. The focused tests verify against dense tensor
density matrices for small n, independent Choi calculations for
single-qubit channels and numerical Gaussian integration for the
shared-phase case. Dense verification is intentionally limited to
small systems. 32-qubit numbers are analytical channel calculations
and stochastic scheduling, NOT a full many-body trapped-ion simulation.

## Fidelity accounting

Complete output is a valid-dimensional destination, not proof of an
error-free register. Conditional GHZ and reference metrics average only
full-delivery trials and include unflagged false-herald output errors.
Unconditional destination GHZ fidelity assigns zero to all incomplete
or timeout trials. For partial timeout with no flagged qubit loss the
model can compute the GHZ overlap of the combined distributed system
(some qubits at source, others at receiver). This is NOT a complete
destination or proof that the state can be recovered using actual
hardware. If any qubit is flagged erased, distributed GHZ fidelity
is undefined, rather than assuming recovery. Precommit timeout
reports source GHZ overlap after memory noise.

A normalized GHZ fidelity above 1/2 is a sufficient entanglement witness
against biseparable states for the target GHZ state under the model;
below 1/2 does not prove absence of all entanglement. No such witness
has been measured on the device. Compare it with actual register
delivery and reference-channel fidelity, not as a standalone
computational benchmark.

## Illustrative results (200 trials/case, seed start 2701)

| Case | Complete destination | Conditional GHZ overlap |
|---|---:|---:|
| Nominal 4-qubit simultaneous bank | 98.50% | 85.83% |
| Freshest 4-qubit resources | 99.00% | 90.40% |
| Strict quality 0.985 | 92.50% | 93.20% |
| 4-qubit, shared phase sigma 0.3 rad | 98.50% | 67.15% |
| 4-qubit postcommit erasure 10% | 66.00% | 85.62% |
| Insufficient atomic bank (2 pairs / 4 inputs) | 0% | undefined |
| 2-pair streaming bank / 4 inputs | 93.00% | 87.73% |

Small-bank streaming also had 6% partial-commit timeouts; atomic
reservation with insufficient capacity instead timed out before touching
data in all trials. This is a scheduling distinction, not a rollback
guarantee. Full destination probabilities and fidelity differ greatly.

Size sweep scales hardware with n: capacity=2n, generation workers=n,
commit workers=n. This is not fixed-hardware scalability. Using FIFO,
atomic allocation, 200 trials per size:

| n | Complete delivery | Conditional GHZ overlap |
|---:|---:|---:|
| 2 | 99.50% | 92.58% |
| 4 | 98.50% | 85.83% |
| 8 | 97.50% | 74.29% |
| 16 | 95.50% | 60.19% |
| 32 | 89.50% | 48.61% |

Thus high delivery fraction does not guarantee coherent register
transfer. The default 32-qubit conditional GHZ overlap falls below
the 1/2 witness threshold; no improvement claim is made.
Wilson 95% intervals are included for complete-delivery proportions;
uncertainty captures only finite Monte Carlo sampling, not uncertainty
of hardware parameters. Individual nominal trials are saved; use
--runs and --seed for further sensitivity. Full-delivery conditional
fidelity is undefined if there were no full deliveries.

## Run from project root (PowerShell)

    Expand-Archive -LiteralPath "$HOME\Downloads\EXP-027-add-on.zip" -DestinationPath . -Force
    ..\.venv\Scripts\python.exe -m pytest tests\test_exp027_register_handoff.py -v
    ..\.venv\Scripts\python.exe -m th229_qccd.exp027_register_handoff

Or run run_exp027.ps1, which stops if the focused tests fail.
76 focused tests and 1006 locally available integration tests passed.
Expected Windows total 1193 if the previously expected 1117 tests
are installed. Full Windows project not tested here. An installed
anyio pytest plugin emitted a deprecation warning unrelated to the
experiment's behavior.

Outputs in results/EXP-027 (or --output-dir):
- register_summary.json
- register_cases.csv
- register_size_sweep.csv
- nominal_trials.csv
- nominal_timeline.csv

Re-running overwrites matching output filenames only.

## Roadmap

EXP-028: adaptive handoff scheduling under coherence deadlines,
including predictive resource-quality selection and latency/fidelity
tradeoffs. Future: correlated phase noise mitigation, entanglement
purification, fault-tolerant handoff and recovery, physical herald and
readout/reset, motion and QCCD transport verification (split, merge,
junction, reorder), recooling without losing nuclear data, two-qubit
benchmarking, error correction and scaling. Continue separate digital,
annealing, analog and networking research tracks; no fixed stopping
experiment number.
