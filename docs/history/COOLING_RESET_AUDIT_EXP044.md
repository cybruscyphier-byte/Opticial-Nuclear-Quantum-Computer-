# Thorium-229 (3+) cooling, reset and reuse audit

Requested distinction: cooling motion, preparing a known logical
state, preserving a quantum state, and refreshing a physical carrier
are four different operations.

| Experiment | Existing scope | Verification remaining |
|---|---|---|
| EXP-006 | One harmonic mode, Lamb-Dicke parameter, heating | Real trap heating and electric noise calibration |
| EXP-007 | Phenomenological thermal reservoir laser cooling, initial nbar=20, target nbar=.05; user reported successful run | Actual 229Th3+ optical cooling transitions, branching, pumping, cooling rate; no measured device data |
| EXP-016/017 | Effective reset and logical state preparation/readout, reset followed by X for state 1 | Microscopic nuclear-state initialization and leakage repump; electronic pumping alone cannot be assumed to reset nuclear isomer |
| EXP-019 | Coherent transfer between modeled control and storage subspaces | Physical shelving mapping, measured storage and retrieval fidelity |
| EXP-021/022 | Sideband/motional effects, selected-mode coupling and heating sensitivity | Actual calibrated nuclear sideband and sympathetic cooling coupling |
| EXP-037/038 | Shuttling, split/merge/reorder, multi-mode Gaussian recooling with assumed internal coherence and loss penalties | Physical recooling protocol preserving arbitrary nuclear state, including environment and coolant species |
| EXP-040 | Rolling EPC register transfer, source role reset/reuse timing, eligibility and no-copy | Actual reset channel, recooling and reset time/failure; integrated cooling and routing budget |
| EXP-043/044 | Separate network-memory roles, local migration, resource inventory | Network DFS sympathetic cooling; not a substitute for 229Th3+ cooling |

## Critical distinctions

Motional cooling reduces thermal phonon occupation, not the
energy of an already-encoded nuclear superposition. For example
the user-run EXP-007 used nbar(t)=n_target+(n_initial-n_target)
exp(-gamma*t); the 2/s case after 5 s gave ~0.0509 mean occupation.
These rates are sensitivity assumptions. A cooling operation on
a live logical memory must avoid learning or disturbing the
stored nuclear state. EXP-037/038 include phenomenological
penalties, not a validated implementation.

Logical reset prepares a chosen known state, usually |0>, and
therefore erases the old unknown state on that physical qubit.
An active nuclear isomer cannot be assumed to reset merely by
electronic optical pumping. The existing effective reset is
a trace-preserving prepared-state channel with leakage handling;
no complete optical pumping/repump sequence. Passive nuclear
decay with the project T1=2019.773 s would require T1*ln(100)
~9301 s for 99% population relaxation under the simple model,
not a suitable fast-reset demonstration.

For EPC refresh, first transfer the logical state coherently to
a prepared memory (including entanglement), then reset and cool
the vacated ion before reuse. Do not reset the live unknown state.
Existing noise is not removed by transferring to a fresh carrier;
QEC or consumption of additional entanglement for purification
is a different mechanism. No cloning or automatic rejuvenation.

## Explicit remaining roadmap item (EXP-049)

Integrate cooldown and nuclear reset with a finite reusable memory
schedule and verify: modeled phonon occupation before/after cooling,
nuclear preparation error, leakage/recovery, live-memory disturbance,
handoff success and phase, separate reset vs recooling and readout
latencies, readiness and reset failure handling, gate performance
after cooling, and throughput vs stationary baseline. Compare
assumed direct/sympathetic recooling abstractions and propagate
uncertainty, without claiming a cooling laser choice or microscopic
rate is validated. Track physically unverified cooling transitions,
nuclear reset/readout pathway, coolant/interface compatibility and
optical pumping as hardware validation blockers in EXP-050.
