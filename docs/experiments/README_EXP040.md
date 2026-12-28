# EXP-040 — Integrated rolling EPC entangled-register workload

> **Archive note** · Use the [current installation guide](../../README.md#quick-start) for this combined repository. The original add-on commands and verification counts below are historical.

Paul Nwekpa's 229Th3+ nuclear ground/isomer QCCD/EPC research simulation.
The EPC V3.0 concept rotates quantum data among reusable physical
memories rather than copying it. This experiment tests the actual
logical gate workload continuing across repeated transfers, including
entanglement, phases, finite resource generation, reset/reuse and
matched stationary baselines. The model does not demonstrate a
working thorium optical interface or reset hardware.

## Run in PowerShell from the existing repository root

```powershell
Expand-Archive -LiteralPath "$HOME\Downloads\EXP-040-add-on.zip" -DestinationPath . -Force
..\.venv\Scripts\python.exe -m pytest tests/test_exp040_epc_workload.py -v
..\.venv\Scripts\python.exe -m th229_qccd.exp040_epc_workload
```

Or run run_exp040.ps1. CLI: --trials (default 100), --seed (default 229),
--output-dir (default results/EXP-040). JSON contains cases, exact
configurations, aggregate metrics, a full example event schedule and
resource accounting. CSV contains every sampled schedule and score.
Requires prior EXP-021, EXP-024/025/026, EXP-038/039 and transitive imports.
No changes to earlier modules or dependencies.

## Workload and architecture abstraction

Two logical nuclear qubits start in a Bell state (|00>+i|11>)/sqrt(2).
Four sequential 3-gate blocks include H, native MS, T, X and S.
The logical circuit is identical in every scenario. The default role
ring visits pair A -> pair B -> pair C -> pair A. A memory site is a
pair of logical-data roles; a spare source/receiver Bell-resource bank
has six pair slots by default. After a successful two-qubit handoff,
the vacated role starts one-slot assumed reset/recalibration and can
be reused only once ready. The 2-site comparison alternates A/B.
Each role carries the latest logical state; the old source is
consumed. The simulation does not retain independent state copies.
Bell measurements and feedforward represented by the EXP-025
teleportation channel (full tensor-product linear map on two-qubit
density matrices). Tests on arbitrary complex input states and
full process matrices validate the ideal transfer and gate workload,
including entangled inputs.

Resource requirements: 2*memory_sites logical data roles plus
2*bank.capacity spare Bell-memory slots; default 6+12=18 role slots.
This is a modeled reservation budget, not an actual hardware ion
count or layout; optical generation ancilla, detection, local
receiver routing/state moves between bank slots and logical data
roles, cooling ions and gate ancilla are not constructed or costed.
Bell bank resources are treated as fungible, usable by the next
ready role; actual link routing and swaps into those specific
ion positions need engineering. The already tested EXP-037/038
physical shuttling model is not replayed here: handoff is logical
teleportation, not physical ion movement.

## Finite bank and schedule

Inherited EXP-026 ResourceModel obtains true/false herald probabilities,
55 ms nominal slot, age-dependent Pauli weights and quality estimates
from EXP-024/025. Four workers prepare spare resources in parallel;
capacity six. Fresh resources become eligible at next boundary.
Proactive preparation can overlap computation in separate assumed
zones (no calibrated gate/crosstalk timing); on-demand prepares
only during a wait. Warmup defaults to three slots WITH data already
present and subject to memory noise. Every gate block reserves whole
slots (padding counts as idle); intermediate block preparation parallel
only for proactive mode. Commit only when two eligible pairs and next
role ready, with two commit workers, max 20 wait slots. FIFO or
freshest based only on age, never hidden labels. All resource outcomes
and consumed pair identities counted; no new generation in exclusive
commit slot. Commit uses 10 ms assumed time and idle padding to slot
end. Reset readiness time measured from commit-slot end; can overlap
future gates, no reset-induced disturbance simulated. Expiration and
quality discards counted, successful or failed commit always consumes
its resources, no duplicate or rollback of unknown input. Timeout
ends the workload before consuming the current handoff's source.
Any flagged erasure after commit aborts; no retries on consumed data.
False unflagged output modeled as completely depolarized logical
qubit. No verified physical heralding or error correction.

## Quantum channel and timing

Reuse EXP-039 effective H/S and MS channels with inherited 229Th3+
nuclear relaxation, 0.6 s electronic lifetime scale, 4 ms bridge pi
anchor, MS gate duration and theoretical scattering/loss assumptions.
T is a zero-duration ideal virtual phase; X compiled as H S^2 H.
Each gate includes its existing Markov noise/loss. Idle intervals
use EXP-025 memory factors. State-independent gate losses are
weighted exactly using trace-nonincreasing logical maps; no separate
random gate-loss abort sampled. The event timeline and bank cost
are planned on the no-gate-loss branch; real early loss detection
could reduce cost. Resource timeouts/flagged erasures DO abort the
schedule. Hence schedule completion is distinct from quantum
survival. Erased or unfinished outputs score zero. No readout
assignment model included.

Additional optional common static Gaussian frequency offset per
trial and independent static Gaussian offset per ion per role.
Same fixed offsets follow reused sites across visits, not refreshed
upon reset. During gates, offset is treated as lumped phase after
the gate (not a calibrated driven detuning model). Idle phase is
integrated exactly in the diagonal basis, with Markov damping.
No correlated noise memory between different trials. No state
renewal or free correction at handoff. Gate/transfer noise acts on
the accumulated state and cannot restore already lost coherence.

## Comparators and metrics

- rolling_all: every trial, including aborts and gate leakage.
- rolling_on_completed_schedules and stationary_matched_on_completed_schedules:
  paired comparison for COMPLETE schedules, using precisely the same
  gate blocks and wall-clock timing. Stationary stays at site 0, replaces
  transfer by idle, includes all waiting/padding and uses same site-0
  frequency draw as rolling. Report paired difference and its sample SEM.
  This comparison conditions on feasible resource schedule, not survival.
- stationary_fast_all: identical gate workload with no bank, transfer
  or slot padding. Always attempts complete circuit, same aggregate
  gate noise and site-0 offset. It is the separate no-overhead baseline.

For any complete schedule propagate the complete 16x16 superoperator,
so average two-qubit gate fidelity including loss is evaluated against
the full ideal circuit (EXP-039 formula). Also propagate the specific
Bell input and calculate unconditional overlap, logical survival and
survival-weighted conditional overlap. Conditional fidelity is not the
probability of successful output. Monte Carlo samples resource schedules
and static offsets, not quantum-jump measurement records; standard
errors are sampling statistics, not uncertainties of hardware. Report
mean attempted schedule duration, valid-output-rate and fidelity-
weighted-output-rate proxies per planned wall time, attempts, resets,
reuses, waits, resource budget. These are model throughput proxies.

Default cases: inherited physical, on-demand, two sites, all-ideal
limit; independent-site or common static 0.5 Hz RMS sensitivity with
ideal gates, idle Markov disabled and perfect links; Markov-only idle
with ideal gate/link. In ideal-interface case use synthetic certain
generation, unit teleport channel, and no herald/commit failures;
these are diagnostic assumptions, not a proposed achieved interface.
In ideal-gates case gates keep inherited modeled durations but omit
gate-time Markov errors; idle-only test isolates handoff invariance.

## Results and interpretation

Default seed 229 / 100 trials:
- Ideal limit: full process and Bell state fidelity essentially 1,
  3 handoffs, 3 reset starts, 1 reused site, 0.55 s planned time.
- Inherited physical: schedule completion 1.00 in this finite sample,
  0.12557 quantum survival, 0.07556 unconditional Bell-output fidelity,
  ~0.60173 conditional output fidelity, ~0.64955 s planned mean.
  Matched stationary unconditional overlap ~0.07932; fast stationary
  ~0.08262. No performance advantage at these assumed settings.
- Independent static offset diagnostic: rolling ~0.74990 versus
  same-time stationary ~0.66124, but fast stationary ~0.98927.
  This illustrates potential partial suppression of independent
  site-correlated phase, not automatic rejuvenation or net advantage.
- Common static offset: rolling and same-time stationary exactly
  agree; Markov-only idle case also agrees. No free recovery.
- On-demand has longer waits/finite timeouts; two-site case trades
  fewer role slots for more reuse. Results depend on timing and noise.

Actual reset channel, local routing, control/shelf transfer, calibrated
spontaneous-scattering/bridge and memory-noise properties, platform
connectivity and integrated QEC remain open. EXP-041 analogue computing
is next; continue to EXP-050 simulation release, not an experimental
claim of a fabricated quantum computer.
