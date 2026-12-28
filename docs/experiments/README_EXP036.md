# EXP-036 — Lifetime-aware QEC and EPC handoff scheduling

> **Archive note** · Use the [current installation guide](../../README.md#quick-start) for this combined repository. The original add-on commands and verification counts below are historical.

Continue the 229Th3+ nuclear-ground/isomer QCCD and Entangled Processor
Chip (EPC) project. Extends EXP-035's correlated circuit-level temporal
decoder with model-based adaptive stopping and a choice between bare
and flag-ancilla extraction circuits. Includes a finite-resource initial
encoded handoff from EXP-031/030. The full roadmap is in
ROADMAP_EPC_EXP036.md. No hardware performance claim.

## Run in PowerShell from existing project root

```powershell
Expand-Archive -LiteralPath "$HOME\Downloads\EXP-036-add-on.zip" -DestinationPath . -Force
..\.venv\Scripts\python.exe -m pytest tests/test_exp036_lifetime_scheduler.py -v
..\.venv\Scripts\python.exe -m th229_qccd.exp036_lifetime_scheduler
```

Alternatively `powershell -ExecutionPolicy Bypass -File .\run_exp036.ps1`.
No new dependencies and no replacement of any previous files.

## Physical anchors and limits

Inherited EXP-034/035 circuit kernels and actual schedule durations,
not generic other-ion data. Data and ancilla encoding is nuclear
ground/isomer of 229Th3+. T1 anchor 1400/ln(2) = 2019.773 s, 7S lifetime
benchmark 0.6 s, electron-bridge pi benchmark 4 ms, EXP-022 modeled
MS time 28.438 ms plus assumed local overhead. Nominal flag and bare
rounds are ~906.5 ms and ~607.0 ms respectively, with assumed active-only
control/storage switching. Noise rates, dephasing, gate/readout errors
and loss instrument are carried forward from EXP-034. Ideal-storage
case assumes loss-free storage access, and fast scenario shortens MS
and local allowance 4x while holding error rates fixed; neither is a
physical demonstration. Independent electronic loss is assumed perfectly
heralded and aborts the block. No persistent leakage, real recovery
gates, shelving overhead, or shared-mode noise is modeled. This is
adaptive choice of extraction circuit and stopping time, not a physical
parallel pulse or shuttling scheduler.

## EPC initial handoff

Source prior optionally comes from EXP-031's inherited_physical(depth=2)
which uses EXP-030 purification, resource bank, classical-control
and memory-adjusted physical Pauli weights. Enumerate all five-ion
Pauli products into syndrome/logical classes, conditional on valid
delivered resource. Initial success = P(at least five available Bell
resources) * (1 - per-physical postcommit erasure)^5. Abort on any
erasure (a conservative choice, without replacement). This is a single
initial handoff before the correction schedule; does not claim
continuous rolling transfer, renewed coherence, or advantage over
a matched stationary computing workload. Handoff generation and
transfer time are not part of reported **QEC-only** seconds. The
separate no-handoff clean input is not a matched stationary
benchmark. See ROADMAP_EPC_EXP036.md for remaining EPC experiments.

## Adaptive policy

Use the EXP-035 exact matrices M(record) for both bare and flagged
circuits. Prior is propagated by actual recorded syndrome and flag
history, keeping the data's Pauli frame; no hidden true syndrome is
exposed to the controller. At a decision point let p be the conditional
64-class posterior. Stop reward for strict success is max(p). For an
available next action a, exact one-step lookahead reward is

  S_a * sum_record max_y [p M_a(record)]_y,

where S_a is the modeled survival of that round. The sum treats
possible records as alternatives with their own mass (no free
perfect measurement). Existing survival cancels in the comparison.
Continue only when reward is higher than current stop reward and
duration fits the remaining time budget. Mixed policy considers bare
and flag options; same policy only first type. This is greedy one-step
lookahead, not globally optimal multi-step control. The objective is
strict syndrome+logical success, not average gate fidelity.

All extraction policies have a specified first round (flag default)
IF it fits the time budget; after that compare fixed one, fixed maximum,
posterior confidence >=0.9 stop rule, one-step same and mixed. Cap four
rounds and four seconds by default. The no-extraction baseline is a
diagnostic terminal ideal decoder on the initial prior, without
measurement of its unknown state. It naturally has unity success on
a deliberately perfect input. It is not a free recovery of arbitrary
physical errors or an operational proof that syndrome extraction is
unnecessary. Actual recovery and final decoding are ideal virtual
operations throughout.

Monte Carlo samples conditional Pauli paths and weights each terminal
history by exact accumulated survival, including the optional initial
source success. Because adaptive paths differ in number/type of
rounds, conditional metrics among survivors are weighted ratios.
Unconditional strict success and average fidelity count every abort as
zero. Report mean planned duration and round counts on the hypothetical
no-loss branch separately from expected executed QEC seconds weighted
by survival at start of each action (abort recognized at round end).
No precommit time or retry overhead added. Shared seed draws for
the same action/round are matched across policies where possible.
The full posterior expected strict success is also reported, and
sample standard error for survival-weighted strict success.

## Default reference results

(seed 3601, 3000 samples). All values theoretical.

| Case | Policy | Mean planned rounds | Overall survival | Unconditional strict success |
| --- | --- | ---: | ---: | ---: |
| Nominal flag | Fixed four | 4 | 6.97194e-6 | 4.35049e-6 |
| Nominal flag | Lifetime mixed | 1 | 0.0513852 | 0.0394639 |
| Optimistic storage | Fixed four | 4 | 1 | 0.624 |
| Optimistic storage | Lifetime mixed | 1.349 | 1 | 0.870 |
| Fast gate sensitivity | Lifetime mixed | 1.086 | 0.441611 | 0.409136 |
| EPC depth 2 handoff | Fixed four | 4 | 6.92941e-6 | 4.19229e-6 |
| EPC depth 2 handoff | Lifetime mixed | 1 | 0.0510718 | 0.0369079 |

For heavily lossy active-control operation the cost of additional
rounds exceeds expected information gain, and stopping early improves
the modeled survival-weighted objective. Optimistic storage admits
some additional bare rounds. These are not fault-tolerance or
hardware feasibility claims. A scheduler cannot undo preexisting
information errors or prove a quantum advantage.

Outputs results/EXP-036/lifetime_scheduler_summary.json and
scheduler_comparison.csv, six scenarios and six policies. CLI
--runs, --seed, --output-dir.
