# EPC / 229Th3+ QCCD simulation release roadmap

Project: Paul Nwekpa's proposed Entangled Processor Chip, alongside
nuclear-qubit QCCD. Reference design: EPC_Core_Architecture.pdf,
27 December 2026, pp. 2–13; EXP-020 README V3.0 integration summary.
The design intent is preserved, not asserted to be original or
experimentally established.

## Status after EXP-036

- Nuclear-qubit physical foundation (EXP-001–017): constants,
  hyperfine, control, cooling, motion, resonance, electron bridge,
  branching, laser noise, SPAM and single quantum gates. Prior local
  test/simulation reports, not laboratory validation.
- Storage/coherence/benchmarking (018–020): candidate storage transfers,
  frequency noise, repeated operations and benchmarking; 29-minute
  active T2 remains an EPC design assumption, not a measurement.
- Sideband and two-ion digital entangling (021–022): modeled effective
  interaction, motional modes and heating; not a general analog
  simulation or annealing schedule.
- EPC computing handoff (023–031): photonic emission, reception,
  heralded teleportation, pair banks, entangled-register transfer,
  adaptive allocation, phase mitigation, purification and encoded
  handoff. EXP-036 uses an inherited delivered-block prior with
  early stopping and source resource accounting. Still need rolling
  repeated handoff during real quantum workloads, matched stationary
  baseline, reset/recycling and cumulative error budget.
- QEC (031–036): codes, repeated noisy syndromes, explicit fault
  propagation, flag ancilla and temporal decoding, lifetime scheduling.
  No fault-tolerant logical gate or validated threshold yet.
- Networking: 023–030 modeled local interface and networking resources
  including teleportation, banks, purification and handoff. Not yet
  end-to-end EPC two-sided local migration of pre-distributed remote
  entanglement, EQCP/EQP/EQCMP architecture, two-Yb/one-Ba candidate
  network memory, replenishment and inter-encoding interface.
  The separate networking memory option is not a replacement for the
  thorium computing qubit. Local migration does not create new
  shared entanglement; replenishment requires quantum resources.
- Dedicated analog and annealing investigations are planned but not
  yet implemented. Each must preserve the relevant Hamiltonian,
  interaction geometry and evolution through EPC handoff.

## Proposed bounded milestone: EXP-046 first simulation release

The following is a proposed division of remaining work, not a guarantee
that research gaps will be solved in exactly ten experiments. Prioritize
breadth and integration instead of endlessly expanding one branch.

| EXP | Scope |
|---|---|
| 037 | QCCD shuttling, storage-to-compute transport, phase/motional error and recooling with nuclear state preservation. |
| 038 | Chain split, merge, reordering, junction crossing and scheduling overhead. |
| 039 | Logical gates, benchmarking after transport and QEC, leakage and repeated-cycle comparisons. |
| 040 | EPC rolling multi-qubit handoff across a gate-based workload, reset/reuse, same-duration stationary baseline. |
| 041 | Analog Hamiltonian dynamics, interacting-spin observables, motional errors and EPC segment handoffs. |
| 042 | Quantum annealing time-dependent Ising Hamiltonian, ground-state success, schedule and EPC handoffs versus uninterrupted baseline. |
| 043 | EPC networking: two-sided local migration of pre-distributed remote entanglement, separate candidate memory encodings, EQCP/EQP/EQCMP resource roles. |
| 044 | Network replenishment, purification, consumption, repeated tasks, authentication/control metadata, transfer interface and scaling. |
| 045 | Integrated QCCD/EPC resource scheduler, 2/4/8/16/32-qubit resource scaling, baseline comparison and uncertainty. |
| 046 | Consolidated repository, reproducible workflows, regression/validation audit, final results, limitations and physical experiment plan. |

Release gate: all intended simulation workflows run reproducibly;
the prior checklist has a coverage map; digital, analog, annealing
and networking branches have separate benchmarks; state fidelity,
failure probability, resource and time cost are reported on comparable
assumptions; unsupported claims are marked unresolved. Freeze a first
simulation release after EXP-046 even if a modeled architecture fails
a target. Failure is a valid research result, not a reason to fabricate
a solution or endlessly add experiments.

The first simulation release is not a fabricated processor, laboratory
verification, proof of superiority or a universal fault-tolerance
claim. Physical validation and any targeted model refinements become
a separate next phase with explicit research acceptance criteria.
