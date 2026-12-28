# EXP-050 — Final release and hardware-readiness evidence audit

> **Archive note** · Use the [current installation guide](../../README.md#quick-start) for this combined repository. The original add-on commands and verification counts below are historical.

**Project:** trapped 229Th3+ nuclear ground/isomer qubit QCCD computer, EPC
rolling carrier and resource architecture, digital computation, analogue
computation, annealing and networking.

This is the 50th simulation milestone, **not** a completed physical quantum
computer. It freezes the current software research release and documents what
would still have to be established experimentally. The nuclear transition is
used as the qubit encoding and for quantum computation, not as a clock-only
project or a solid-state crystal model.

## Run on Windows

From your existing project root (the same terminal location used for EXP-049):

```powershell
Expand-Archive -LiteralPath "$HOME\Downloads\EXP-050-add-on.zip" -DestinationPath . -Force
..\.venv\Scripts\python.exe -m pytest tests/test_exp050_release_audit.py -v
..\.venv\Scripts\python.exe -m th229_qccd.exp050_release_audit
```

Alternatively, `run_exp050.ps1` runs the dedicated tests and audit together.
No new packages are needed; the audit uses Python's standard library.
No earlier source, tests, results, project configuration or root README are
replaced. The audit reads prior results rather than rerunning time-consuming
simulations. The runner checks the new test suite, not the entire project.
For a full code regression, use the existing project pytest workflow separately.

Default results folder is `results/EXP-050`. CLI options:
- `--root PATH`: inspect a different project root.
- `--output-dir PATH`: separate audit destination.
- `--baseline PATH`: read a previous EXP-050 release_audit.json to detect
  byte-level differences in source, tests and summaries.
- `--strict`: nonzero exit for incomplete evidence or integrity issues.
  Default mode tolerates missing evidence but returns nonzero for detected
  contradictions/invalid summaries. Unmet illustrative performance targets
  are reported, not treated as software execution failure.

No earlier data are silently regenerated or replaced. Rerunning EXP-050
replaces only the named EXP-050 output files in its destination. Copy the old
release_audit.json elsewhere before rerunning if using a baseline comparison.

## What the audit does

1. Inspects all 49 prior module and dedicated test paths against the project
   naming convention. Records presence, SHA-256 fingerprints and saved result
   summaries. File presence does not prove test execution.
2. Loads known JSON summaries with strict parsing (duplicate keys, nonfinite
   values, and explicit conflicting computing-species labels are rejected).
   EXP-028-final is an explicit fallback if the canonical result is missing.
   Some early modules were console-only or have no known summary filename;
   those entries are not treated as failed simulations. Unknown summary names
   are not silently substituted for known names.
3. Audits all twelve supplied checklist categories and the added EPC, analogue,
   annealing, networking and cooling/reset requirements in 27 detailed rows.
   Each row has the previous experiments, design scope (modeled/partial),
   locally available evidence and remaining validation. The annotations are
   based on review of previous work and the recorded EXP-037/044 checklist
   audits, not a mechanical proof of every equation.
4. Extracts actual saved EXP-045 comparison values for 229Th3+ vs 40Ca+ under
   equal-carrier-duration and illustrative-native-speed assumptions, including
   intrinsic and active lifetimes, Ramsey/echo, gate and Bell fidelity,
   preparation/readout, heating, transport and timing. Unavailable reference
   logical error stays unavailable; EXP-047 workload failure is not substituted.
5. Audits saved EXP-046 environmental sensitivity quantiles and EXP-049 sampling
   SEM separately. These capture variation in assumed parameters or simulated
   trials, not experimental confidence intervals.
6. Tests 25 numerical/trace integrity relations across important summaries,
   including fidelity <= survival <= completion, ideal and missing-interface
   checks, resource conservation and no live-carrier reset in example traces,
   recorded schedule audit flags, leakage bounds and passive reset consistency.
   These checks are deliberately limited in scope; not a proof of all upstream
   simulations or correctness of physical assumptions.
7. Reports seven illustrative performance screens: single-qubit, two-qubit,
   transport, logical error suppression, integrated workflow, EPC vs stationary,
   and 32-ion motional screen. The 0.99 fidelity targets are chosen screening
   benchmarks, not experimentally derived acceptance thresholds or a threshold
   theorem. Equality of encoded and uncoded failure is not error suppression.
8. Computes a necessary loss-only ceiling per ion for X and MS operations:
   gamma_max = -ln(S_target)/(n_ions * duration_s), with independent exponential
   loss assumed. Reports the inherited nominal loss rate and ratio to the
   ceiling for 95%, 99% and 99.9% target survival. Meeting this condition is
   insufficient for fidelity, since phase, amplitude and motional errors
   can still remain.
9. Produces an eight-stage hardware validation evidence plan, from spectroscopy
   and state preparation through physical entanglement, QCCD transport, networking,
   error correction and integrated service demonstrations.
   No actual experiments or hardware actions are performed.

## Outputs (10 files)

| File | Contents |
|---|---|
| release_audit.json | Machine-readable full audit, provenance hashes, coverage, comparisons, checks, software versions and optional baseline changes |
| release_audit.md | Human-readable final checklist, results and validation plan |
| experiment_inventory.csv | Source, tests, summary paths and exact hashes |
| checklist_coverage.csv | All checklist areas, evidence and gaps |
| performance_comparison.csv | Matched Th/Ca modeled comparisons and caveats |
| readiness_checks.csv | Numerical integrity versus illustrative performance screens |
| headline_metrics.csv | Selected saved metrics with experiment provenance |
| uncertainty.csv | Assumed parameter sweep quantiles and Monte Carlo SEM |
| leakage_budget.csv | Necessary isolated loss-rate ceilings |
| hardware_validation_plan.csv | Remaining experimental evidence gates |

The audit uses three software evidence outcomes: simulation_evidence_consistent,
incomplete_evidence, integrity_issue. "Consistent" means the limited artifact
checks met their conditions, not that the full suite ran or physics was validated.
Hardware readiness is always "not_established" for this simulation-only release.

## Results observed in the development workspace

The earlier EXP-001 through EXP-012 sources were not in the available
development workspace, but their prior user-run terminal records exist in this
conversation. Source/test pairs EXP-013–049 were inspected. Thirty-six prior
JSON summaries were available, including all eight core summaries
(EXP-041/042/044/045/046/047/048/049). The local audit therefore reports
incomplete evidence for the full 49-experiment inventory, not a failed model.
Your complete Windows project may produce a different inventory.

| Metric | Nominal modeled value | Origin |
|---|---:|---|
| Intrinsic nuclear T1 | 2019.773 s | EXP-046 |
| Active Ramsey 1/e | 0.166221 s | EXP-046 |
| Active echo 1/e | 0.427150 s | EXP-046 |
| Single X unconditional average fidelity | 0.973140 | EXP-046 |
| MS unconditional average fidelity | 0.454834 | EXP-046 |
| MS retained population | 0.512085 | EXP-046 |
| Analogue unconditional target fidelity | 0.003493 | EXP-041 |
| Annealing unconditional ground probability | 0.0003199 | EXP-042 |
| Reference-network direct teleport fidelity | 0.951506 | EXP-044 (not Th interface) |
| 32-ion parallel/serial speedup | 1.66514 | EXP-048 |
| 32-ion nominal LD screen pass fraction | 0 | EXP-048 |
| Integrated EPC completion | 0.833333 | EXP-049 |
| Integrated EPC unconditional fidelity | 0.014817 | EXP-049 |
| Integrated stationary unconditional fidelity | 0.033292 | EXP-049 |
| Passive 99% nuclear population relaxation | 9301.4 s | EXP-049 |

All 25 audited integrity checks passed. One of seven illustrative performance
screens was met (nominal phase-corrected transport); six were unmet. The
nominal QEC model does not demonstrate logical error suppression. A scheduling
completion is not a high-fidelity quantum result, and conditioned-on-survival
fidelity must not be compared to unconditional fidelity without qualification.

## What is and is not established at EXP-050

- The project provides a reproducible numerical framework for examining these
  quantum-computing mechanisms and architecture tradeoffs.
- The nuclear ground/isomer encoding is a candidate, with long intrinsic
  T1. The active electronic control manifold carries a separate loss budget.
- Motional cooling does not reset a nuclear state. Reset of an unknown live state
  destroys information. EPC handoff and fresh-carrier reuse do not remove
  already accumulated logical errors. Active reset/repump is a phenomenological
  model and is not established as a fast physical thorium protocol.
- Analogue and annealing studies are reduced effective spin Hamiltonians.
  No measured analogue coupling or optimization advantage is claimed.
- Network reference memories and hypothetical Th-to-network conversion are
  distinct from measured physical Th networking.
- The QEC model uses assumed faults, leakage and syndrome overhead; no
  fault-tolerance claim or physical-versus-logical cross-species advantage.
- EXP-048 is architecture-level scheduling and approximate error accounting,
  not exact 32-ion quantum dynamics or a chip design verified for fabrication.
- Input source citations and upstream parameters are inherited rather than
  independently revalidated in this audit. Measurement and uncertainty
  calibration, storage/shelving, cooling/reset, optical interface, engineering
  resource limits, and matched reference comparison remain open.
- The audit cannot independently authenticate source data or prove that a saved
  summary was generated from the current source. Hashes allow future byte-level
  comparisons only. Save results and software versions alongside the audit.

The next research phase is evidence-driven improvement and experimental
validation, not automatically declaring a functioning computer. Track every
unmet screen with a revised model or calibrated measurement, then rerun the
same audit under the new assumptions and compare the evidence.
