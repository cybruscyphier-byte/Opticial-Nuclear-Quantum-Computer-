# EXP-050 — 229Th3+ nuclear-qubit QCCD/EPC research release audit

**Simulation evidence assessment only. Physical hardware readiness is NOT established.**

Prior source/test pairs found: 49 / 49; parsed summaries: 42 / 49.
Some experiments only print results; absence of a summary is not necessarily a failed run.
A source/test file or JSON artifact is not proof that a test suite ran. This audit reads saved results; it does not rerun prior simulations.
Integrity checks: 25 met, 0 not met, 0 unavailable.
Illustrative performance screens: 1 met, 6 not met, 0 unavailable.
Audit outcome: **simulation_evidence_consistent**. Hardware readiness: **not established**.

## Key numerical evidence
| Metric | Value | Unit | Source |
|---|---:|---|---|
| Th intrinsic T1 | 2019.77 | s | EXP-046 |
| Th active Ramsey 1/e | 0.166221 | s | EXP-046 |
| Th active echo 1/e | 0.42715 | s | EXP-046 |
| Th X unconditional Favg | 0.97314 | fraction | EXP-046 |
| Th MS unconditional Favg | 0.454834 | fraction | EXP-046 |
| Th MS surviving population | 0.512085 | fraction | EXP-046 |
| Analogue unconditional target fidelity | 0.0034927 | fraction | EXP-041 |
| Annealing unconditional ground probability | 0.000319915 | fraction | EXP-042 |
| Reference-network direct mean teleport fidelity | 0.951506 | fraction | EXP-044 |
| 32-ion schedule speedup | 1.66514 | ratio | EXP-048 |
| 32-ion nominal motional screen pass fraction | 0 | fraction | EXP-048 |
| EPC completed fraction | 0.833333 | fraction | EXP-049 |
| EPC unconditional fidelity | 0.0148168 | fraction | EXP-049 |
| EPC retained population | 0.0273587 | fraction | EXP-049 |
| Stationary unconditional fidelity | 0.0332915 | fraction | EXP-049 |
| Passive nuclear reset to 99% | 9301.4 | s | EXP-049 |

## Matched comparison (EXP-045, equal carrier duration)
| Metric | 229Th3+ | 40Ca+ | Unit | Modeled advantage |
|---|---:|---:|---|---|
| intrinsic T1 | 2019.77 | 1.168 | s | Th |
| operational population 1/e | 0.599822 | 1.168 | s | Ca |
| Ramsey 1/e | 0.167157 | 0.189554 | s | Ca |
| Echo 1/e | 0.434511 | 0.687011 | s | Ca |
| X average fidelity | 0.973059 | 0.99842 | fraction | Ca |
| MS average fidelity | 0.455178 | 0.791953 | fraction | Ca |
| Bell target fidelity | 0.441162 | 0.748522 | fraction | Ca |
| Preparation error | 0.005 | 0.005 | fraction | equal |
| Measurement error | 0.01 | 0.01 | fraction | equal |
| SPAM identity error | 0.0149 | 0.0149 | fraction | equal |
| Heating | 10 | 6.36195 | quanta/s | Ca |
| Transport corrected Favg | 0.996756 | 0.998299 | fraction | Ca |
| Carrier pi duration | 0.004 | 0.004 | s | equal |
| MS duration | 0.028439 | 0.0583907 | s | Th |
| Transport overhead | 0.0011203 | 0.0011203 | s | equal |
| Logical error rate | unavailable | unavailable | fraction | unavailable |

Comparison is conditional on the modeled parameters; different intrinsic lifetimes do not establish hardware superiority.
See CSV for the second, illustrative native-speed comparison and qualification for each metric.
Logical workload error is not directly comparable with a reference single physical gate error.

## Verification checklist
| Item | Scope | Source evidence | Hardware | Remaining validation |
|---|---|---|---|---|
| 1a Qubit basis, encoding, energy, frequency | modeled | complete_source_inventory | not established | Nuclear ground/isomer and hyperfine candidates; verify chosen levels and spectroscopy. |
| 1b Magnetic, electric and temperature sensitivity | partial | complete_source_inventory | not established | Calibrate species field susceptibilities, trap and temperature response. |
| 1c Initialization, control, readout and interactions | partial | complete_source_inventory | not established | Microscopic optical pumping, repump, readout and nuclear entangling control. |
| 2a T1 population decay, environmental cases and reference | partial | complete_source_inventory | not established | Measure active and storage lifetime, field-dependent relaxation; independently verify references. |
| 2b Ramsey, echo, T2*, field and laser fluctuations | modeled | complete_source_inventory | not established | Acquire matched noise spectra and experimental coherence distributions. |
| 2c Bloch vector, idle stability, purity and rotation errors | modeled | complete_source_inventory | not established | Tomography, amplitude/phase calibration and repeatability. |
| 3 X/Y/Z/H, arbitrary/repeated gates and fidelity | modeled | complete_source_inventory | not established | Leakage-aware process tomography and matched RB on physical qubits. |
| 4a Two-qubit evolution, MS, Bell preparation and rate | partial | complete_source_inventory | not established | Demonstrate two nuclear ions entangle; measure duty-cycle generation rate. |
| 4b Motional, coupling, laser phase and neighbor crosstalk | partial | complete_source_inventory | not established | Map observed correlated noise and spectator effects. |
| 5a Harmonic motion, heating and electric field noise | modeled | complete_source_inventory | not established | Measure electric noise spectrum and modes for each zone. |
| 5b Carrier, red/blue sidebands, Lamb-Dicke and temperature | modeled | complete_source_inventory | not established | Validate sideband coupling, cutoff convergence and nonthermal regimes physically. |
| 6a Transport, repeated shuttling and internal preservation | partial | complete_source_inventory | not established | Physical waveforms and internal state before/after each path. |
| 6b Chain split/merge/reorder, junction, changing modes | partial | complete_source_inventory | not established | Calibrate electrode waveforms, multimode spin-motion dynamics. |
| 6c Storage, compute, measurement and recooling zones | partial | complete_source_inventory | not established | Demonstrate zone-wise live-state recooling without state disturbance. |
| 7 SPAM 0/1, basis rotation, readout confusion and disturbance | partial | complete_source_inventory | not established | Real measurement instrument, leakage classification and neighbor backaction. |
| 8 Single/two-qubit, interleaved, simultaneous, transport/storage RB | modeled | complete_source_inventory | not established | Measured RB under matched protocol; leakage and SPAM fit uncertainty. |
| 9a Lindblad/noise, intensity/phase/detuning and emission | modeled | complete_source_inventory | not established | Identify physical noise channels, correlations and drift. |
| 9b Uncertainty, stress, correlated noise and long duration | partial | complete_source_inventory | not established | Assumed ranges are not confidence intervals; measure distributions and tails. |
| 10a 2/4/8/16/32 qubits, timing and parallel capacity | partial | complete_source_inventory | not established | Scalable physical routing, multi-job scheduler, control hardware capacity. |
| 10b Transport overhead, crosstalk, accumulated error and QEC resources | partial | complete_source_inventory | not established | No full 32-ion density matrix or error-corrected computer demonstrated. |
| 11 Bit/phase errors, syndromes, leakage, logical vs physical error | partial | complete_source_inventory | not established | Nominal logical suppression not established; larger codes and fault tolerance unproven. |
| 12 Matched reference comparison and uncertainty | partial | complete_source_inventory | not established | No matched experimental data; no comparable Ca logical-error estimate. |
| EPC EPC finite resource, state transfer, rolling handoff/reuse | partial | complete_source_inventory | not established | No cloning; measured transfer/reset fidelity and latency required. |
| ANA Analogue quantum simulation | partial | complete_source_inventory | not established | Effective interactions and motion screens; verify sideband Hamiltonian physically. |
| ANN Annealing: schedule, Ising gaps and ground-state success | partial | complete_source_inventory | not established | Small instances; no quantum advantage or optimization speedup claim. |
| NET Distributed networking, migration, EQCP/EQP/EQCMP, inventory | partial | complete_source_inventory | not established | Network reference memory distinct from Th; conversion interface and secure implementation unvalidated. |
| RESET Motional cooling vs nuclear reset, repump and live-state refresh | partial | complete_source_inventory | not established | Live-state handoff before reset; calibrate cooler, nuclear reset and leakage recovery. |

## Unmet or unavailable checks
- single_gate_target (illustrative_target, EXP-046): not_met — Unconditional Favg >= 0.99 (chosen screening target, not a fault-tolerance threshold).
- two_gate_target (illustrative_target, EXP-046): not_met — Unconditional Favg >= 0.99 (chosen screening target, not a fault-tolerance threshold).
- qec_suppression (illustrative_target, EXP-047): not_met — Encoded joint failure strictly below both uncoded comparisons (point estimate only).
- workflow_target (illustrative_target, EXP-049): not_met — End-to-end mean unconditional fidelity >= 0.99 (illustrative).
- epc_vs_stationary (illustrative_target, EXP-049): not_met — EPC fidelity strictly improves on stationary comparator; point estimate only.
- motion_screen_32 (illustrative_target, EXP-048): not_met — All nominal 32-ion MS events pass the Lamb-Dicke screen.

## Validation sequence (not an instruction to construct hardware)
The plan identifies evidence to acquire using an appropriately equipped, authorized laboratory.
| Stage | Workstream | Evidence required |
|---|---|---|
| 1 | Spectroscopy and trapping | Measured resonance, state lifetime and uncertainties; stable confinement |
| 2 | Initialization, motion and cooling | Confusion matrix, nbar, reset success/time, live-state disturbance and heating spectrum |
| 3 | Coherent control and protected storage | Measured T1/T2*, echo, and unconditional/conditional gate fidelity; repetition across days |
| 4 | Two-ion gates and crosstalk | Bell fidelity, unconditional gate fidelity, survival, duration, spectator map, uncertainty |
| 5 | QCCD transport and real reuse | Path-specific motion and process fidelity, timing, repeated cycles, state handoff before reset |
| 6 | Networking interface | Herald statistics, conditional and unconditional teleportation fidelity, latency and resource accounting |
| 7 | Error correction and scaling | Statistically supported logical suppression with matched workload and repeated rounds; resource feasibility |
| 8 | Integrated service demonstrations | End-to-end fidelity, survival, completion, time, opex-independent reproducibility; matched reference protocols |

## Release caveats
- Nuclear T1 is not active computational coherence; long lifetime does not establish gate quality.
- EXP-045/046 inherited estimates and assumed environmental noise, loss, and control parameters; no new measured values are introduced here.
- The networking reference uses a distinct memory species and hypothetical interface.
- Cooling motion, nuclear reset and live-state reuse are different operations; no automatic quantum-state improvement by transfer.
- Nominal EXP-047 QEC, EXP-048 motion and EXP-049 integrated results may fail performance screens even if the software is consistent.
- EXP-046 sweep quantiles and EXP-049 Monte Carlo SEM are simulation uncertainty only.
- The per-ion loss budget is a necessary loss-only bound, not a gate fidelity prediction or fault-tolerance threshold.
- Experimental verification, matched reference runs, source review of all assumptions, and verified hardware are outstanding.
- SHA-256 records file bytes, not authorship, measured provenance, or numerical correctness. Regenerated outputs may legitimately differ.
- EXP-001–012 have console-log evidence in the historical conversation; this audit only claims what it can inspect in the supplied project root.
- The audit recognizes only the saved summary fields it explicitly checks; it cannot validate every upstream equation or detect all stale or fabricated results.
