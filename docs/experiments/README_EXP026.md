# EXP-026 — Heralded entanglement resource bank

> **Archive note** · Use the [current installation guide](../../README.md#quick-start) for this combined repository. The original add-on commands and verification counts below are historical.

## Goal

Extend the 229Th3+ nuclear-qubit QCCD/EPC networking branch from sequential
precommit resource attempts (EXP-025) to a finite bank of spare Bell
pairs. Generate resources ahead of data demand using several independent
attempt workers, age them in memory, discard stale/low-quality pairs,
and allocate one resource to each requested handoff. Unknown data stays
on its original qubit until a resource has been allocated.

This is a theoretical scheduling and open-system channel model. It does
not establish physical 229Th3+ heralding, nondestructive resource readout,
independent parallel optical links, QCCD zone connectivity, cross-talk
isolation, actual ancilla capacity or real-time hardware throughput.
All of those remain research requirements. EXP-025 and its dependencies
are required. Earlier files are not overwritten.

## Time slots and resource supply

Each slot duration is the EXP-024 link attempt window (including the
chosen optical delays), plus EXP-025's attempt overhead and a conservative
fixed resource hold allowance for every attempt. With default parameters,
slot length is 55 ms: 40 ms optical window, 10 ms reset/preparation
overhead, 5 ms hold. A heralded resource born at a slot boundary
therefore already experiences 5 ms of modeled memory hold. More memory
time accrues while stored. A commitment uses a separate local operation
of default duration 10 ms; it is required to fit within one slot.
Generation and commit operations are assumed concurrent on different
ancillas; physical zone conflicts and gate scheduling are not included.

A preparation worker attempts an independent copy of the EXP-025
resource-generation instrument on spare ion memories. Resource success
p is inherited from the EXP-024 Gram matrix. True herald probability
t = p * true_herald_efficiency and false herald probability
f = (1-p)*false_herald_probability. A worker reserves a vacant bank slot
for the entire generation slot; true or false accepted resources become
available only at the next slot boundary. Failed attempts release
the reservation. No overflow or copying is permitted. The capacity
is the number of Bell-pair slots (each pair requires two memories;
data and gate ancillas are additional). No fixed ion count is claimed.

Periodic requests arrive at a configurable interval, with FIFO
request queue. Each request is allowed to wait at most deadline_slots;
the attempt limit from EXP-025 is replaced by a time deadline, not
imposed again on the shared bank. At each slot boundary:

1. Expire resources whose age is above max_age_slots or whose estimated
   quality is below minimum_quality.
2. Add incoming requests.
3. Consume available resources for the oldest request(s), limited by
   commit_workers. Allocation selects oldest pair (fifo) or newest pair
   (freshest) based only on creation time. One pair is consumed on every
   commitment, including later failures.
4. Time out unresolved requests at their deadline, after allowing
   service on the deadline boundary. These requests have never committed.
5. Launch at most workers generation attempts into free bank slots.
   In proactive mode, fill available capacity even without queued work.
   In on_demand mode, launch only for outstanding requests and cap
   attempts by queue length. This policy discards nothing solely because
   the queue is empty. Stop launching when all requests have resolved.

Default warmup = 10 slots of advance generation, included in wall
time and resource preparation cost. Demand starts after warmup. On-demand
comparison uses no warmup. Bank size, worker count and warmup affect
performance; this is not an equal-hardware comparison of two algorithms.
The two policies can also be compared with identical capacities/workers
by changing Bank parameters.

## Quantum channel and non-oracular quality filter

EXP-025's resource_from_gram builds the normalized true-resource Bell
density matrix from the actual optical transfer channel (not a perfect
Bell state assumption). That density matrix undergoes independent
amplitude damping and dephasing on each half, using the same
phenomenological rates as EXP-025. Memory age is the fixed hold plus
(age_slots * slot_s). At commit, standard Bell-measurement teleportation
has Pauli weights given by the Bell populations of the aged resource,
then convolution with classical Pauli-bit errors and local depolarization.

Scheduler does not know whether a particular herald was true or false.
It uses the estimated prior conditional delivery fidelity at each
age, before unknown data waiting noise:

    t_h = P(true | herald)
    f_h = P(false | herald) * false_resource_output_fraction
    quality = (t_h * F_true(age) + f_h/2) / (t_h + f_h)

If denominator is zero, quality is zero. This is a model prediction
based on prior calibration and age, NOT a nondestructive fidelity
measurement of individual Bell pairs. It conditions on valid-dimensional
delivery and does not certify success probability. Resources below
threshold are discarded before touching data; there is no purification.
Selection never sees hidden true/false type. Nonmonotonic resource
quality is not searched for later recovery; discard is permanent.

For a committed true resource, unknown data undergoes the EXP-025
idle channel during its queue wait plus effective commit duration.
Let b and c be population and coherence survival factors; Pauli weights
w=(I,X,Z,XZ). The identity-target average fidelity is derived from
the diagonal Bloch transfer factors (c,c,b) multiplied by the Pauli
channel eigenvalues:

    F_avg = (3+c*(wI+wX-wZ-wXZ)
              +c*(wI-wX-wZ+wXZ)
              +b*(wI-wX+wZ-wXZ))/6.

The focused tests compare this formula against the normalized Choi
state calculation from EXP-025. Data phase and relaxation noise are
lumped before teleportation; this is not pulse-resolved commit dynamics.
False-herald outputs follow EXP-025: they may be flagged failures or
valid-dimensional maximally mixed states (fidelity 1/2). A separate
state-independent postcommit erasure probability applies. All these
outcomes consume the input and bank resource, with no retry of the
same unknown data. Timeout before commitment retains source data, but
memory noise acts throughout waiting.

## Metrics and uncertainty

Delivery fraction counts true plus unflagged false outputs; cannot be
identified with probability of a correct computation. Conditional
average fidelity is conditional on delivery; false unflagged outputs
are included. Unconditional destination fidelity divides the sum of
fidelities by all requests, counting timeout and flagged postcommit
failure as no destination. Immediate commit means zero queue wait, not
zero operation time. Mean wait includes all requests and timeouts,
excludes commit duration. End inventory and wasted pairs are counted.
Bank capacity, resource balance and unique completion of each request
are checked at runtime.

Delivery rate includes prefill time and excludes any unmodeled
operations. The maximum raw generation rate is
min(workers,capacity)*P(herald)/slot_duration, not an achieved rate.
The experiment does not assert that the bank eliminates network loss
or enables unlimited continuous transfer.

Default simulation: 100 periodic requests at one arrival every 3 slots,
10-slot timeout, 4 stored pairs, 2 preparation workers, 1 commit worker,
20-slot maximum age, minimum predicted delivery fidelity 0.95,
FIFO resource use, proactive replenishment. 20 seeded replications
per case; summary reports means, sample SD, standard error and number
of defined runs for key metrics. Also reports pooled conditional
fidelity across delivered samples. This Monte Carlo uncertainty is
sampling uncertainty only, not calibrated hardware uncertainty.
No confidence of exactly 100% readiness can be inferred from a finite
run. Explicit seeds ensure repeatability; use --runs, --seed for
sensitivity. 16 operating cases and a 12-point capacity/worker sweep.

## Illustrative numerical results, default seeds

| Scenario | Delivery | Immediate commit | Mean wait | Pooled conditional fidelity |
|---|---:|---:|---:|---:|
| Serial on demand | 61.50% | 0% | 468.10 ms | 98.19% |
| Two-worker FIFO bank | 99.30% | 88.25% | 23.40 ms | 97.47% |
| Two-worker freshest bank | 99.05% | 75.05% | 52.31 ms | 98.79% |
| Four-worker, eight-pair FIFO | 99.75% | 100% sampled | 0 ms sampled | 95.86% |
| Tight quality threshold 0.985 | 99.00% | 59.30% | 82.00 ms | 98.88% |

The nominal faster bank trades resource age for lower queue waiting.
More workers and storage do not guarantee higher fidelity. At high
demand the two-worker bank delivers only 48% of requests in the
sample; saturation, losses and aging remain important. All figures are
theoretical for the specified assumptions, not device measurements.

## Run

From the existing Windows project root:
    
    Expand-Archive -LiteralPath "$HOME\Downloads\EXP-026-add-on.zip" -DestinationPath . -Force
    ..\.venv\Scripts\python.exe -m pytest tests\test_exp026_resource_bank.py -v
    ..\.venv\Scripts\python.exe -m th229_qccd.exp026_resource_bank

Or run run_exp026.ps1. Focused tests then simulation; aborts on failed
test. 91 focused tests and 930 locally available integration tests
passed; expected cumulative Windows total 1117 if prior expected 1026
tests are installed. Full Windows project was not run here. A pytest
plugin (anyio) emitted a deprecation warning unrelated to experiment
behavior.

Results are in results/EXP-026 (or --output-dir):
- bank_summary.json
- bank_cases.csv
- capacity_worker_sweep.csv
- nominal_requests.csv
- nominal_timeline.csv

Existing matching result filenames overwritten on rerun. No earlier
modules, result folders, or main README modified.

## Roadmap

EXP-027: multi-qubit coherent handoff, including Bell/GHZ entangled
register preservation, resource allocation for an entire register,
precommit reservation of required resources and partial-commit failure
classification. Later: adaptive handoff scheduling, physical resource
generation and readout/reset, motional recoil, transport/split/merge/
junction/reordering, sympathetic recooling while preserving nuclear
information, benchmarking after transport, resource networks,
error correction and scalability, plus separate gate-based, annealing
and analog computing branches. No fixed last experiment number.
