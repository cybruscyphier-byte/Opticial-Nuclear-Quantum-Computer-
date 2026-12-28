# Attached 12-part checklist audit and EXP-050 release roadmap

Scope: Paul Nwekpa's 229Th3+ nuclear-qubit QCCD/EPC research simulator.
Audit of the supplied checklist (all twelve sections), previous
EXP-001–012 console logs, source/docs of locally available EXP-013–037
and reported user simulation completion. A test pass verifies code and
mathematical consistency under assumptions, not that an ion has been
trapped or experimental gate fidelity measured. No claim of physical
advantage. Earlier EXP-001–012 sources are not in the available
regression workspace; coverage for these is based on pasted logs.
Status S = simulated at the stated abstraction; P = partial /
phenomenological or missing a requested comparison; O = outstanding.
All experimental measurements remain outstanding.

| Checklist requirement | Status | Evidence / missing follow-up |
|---|---|---|
| 1. Basis states, energy, frequency, encoding | S | 001–005, 009–012: nuclear ground/isomer of 229Th3+, energy and spectroscopy, hyperfine sublevels and angular factors. Not an electronic-only clock qubit. |
| 1. Magnetic/electric/temperature sensitivity | P | 004, 006–008, 018, 021–022, 037: magnetic branch shifts, motional temperature and frequency-noise proxies. Actual field/thermal susceptibility and uncertainty not calibrated; 045–046. |
| 1. Initialization, manipulation, measurement, interaction | P | 013–017, 021–024: effective electron bridge, reset/readout and single/two-qubit control. Complete optical pumping and verified readout/device operation remain unproven. |
| 2A. T1 excited-state population and environmental cases | P | 001/003, 014, 018/019: lifetime and additional loss models. Specific magnetic-field dependence of relaxation and fair reference ion comparison outstanding (045–046). |
| 2B. Ramsey, echo, T2*, echo time, magnetic/laser/electric fluctuations | S/P | 018 simulates Ramsey/echo finite pulses and envelopes with assumed sensitivity coefficients; identical-noise comparisons covered within model but separate ion reference comparison outstanding (045). |
| 2C. Bloch trajectory, idle preservation, phase/amplitude errors, purity | S | 015,017–019: finite pulse errors, Bloch observables and purity, idle and storage. Full hardware trajectories not validated. |
| 3. X/Y/Z/H/arbitrary rotations, repeated gates, intensity/duration/phase errors, gate fidelity | S | 015,017,020: rotation library, Euler sequences, repeated gate and noise sweeps, direct fidelity and RB. Comparative evidence vs established ion outstanding (045). |
| 4. Two-qubit evolution, Bell prep, entanglement fidelity, motional heating, phase/coupling errors, duration, generation rate | S | 021/022 effective MS model, Bell finite Fock check, noise sweeps and attempt-rate bounds; real entanglement-rate overhead unverified. |
| 4. Neighbor crosstalk | P | 022 spectator indicator only; explicit simultaneous gates/crosstalk and spatial scheduling 039/046/048. |
| 5A/B/C. Harmonic mode, heating, initial/final occupation, electric noise, trap frequency/temperature effect | S/P | 006–008, 021/022, 037: one-mode thermal heating/recooling, frequency sweeps, MS temperature sensitivity, field spectrum conversion. Multi-mode transport 038; measured electric noise/reference comparison 045. |
| 5C. Lamb-Dicke validity, carrier, red/blue sideband, excitation sensitivity | S | 006–008,021/022,037 (guard thermal-equivalent proxy). High-excitation cases outside model flagged. |
| 6A. Storage-compute shuttling, state before/after, phase and motion, repeated transport | S/P | 037 prescribed moving harmonic well and independent internal channel; real control waveform, mode variation, environment and shell switching not solved. |
| 6A. Effect on subsequent two-qubit gate | P | 037 thermal-equivalent MS proxy; exact coherent collective-mode transfer still needed 038/039. |
| 6. Storage, compute, measurement zones, recooling | P | 016–022,037 logical storage/control/readout and cooling penalties; actual multi-zone scheduling, physical recooling preserving nuclear state outstanding 038/048. |
| 6B. Split/merge state, changes in modes, repeat cycles | O | 038. |
| 6C. Junction path, motional excitation and retained computational state, reordering | O | 038. |
| 7. Initialization 0/1, computational basis and rotated basis readout, preparation/assignment error, contrast | S/P | 016/017 reset+X, assignment matrix, leakage and rotated readout. Measurement-induced disturbance of neighboring/retained qubits and microscopic instrument outstanding 039/046. |
| 8. Standard single-qubit RB, interleaved, storage insertion | S/P | 020 simulated Clifford sequences, noisy inversion, interleaved proxy and storage insertion. Repeated full physical retrieval and transport workload 039. |
| 8. Two-qubit RB, simultaneous RB, post-shuttle RB, fair reference | O | 039/045, same sequence/noise assumptions and clear leakage handling. |
| 9. Ideal and noisy models, magnetic/electric/intensity/phase/detuning/spontaneous emission/motional fluctuations | S/P | 014–022,037 Lindblad/analytic sensitivity; 023–036 reduced channel, correlated propagated faults. Explicit spectator crosstalk and common environmental faults, calibrated noise distributions outstanding 046. |
| 9. Sensitivity, uncertainty, worst-case, long duration | P | Prior parameter sweeps, 018/019 lifetime and 032–036 sequence tests, 037 repeated motion; integrated uncertainty propagation, stress/worst-case and fair correlated noise 046. |
| 10. 2/4/8/16/32 system sizes, circuit execution time and average fidelity | P | 027–030 register handoff/finite resource accounting, 033–036 extraction timing. Full multi-zone workloads and scaling 048. |
| 10. Transport overhead/counts, crosstalk, total accumulated errors, storage/parallel gates/QEC | P | 027–037 subsets; multi-job architecture, realistic scheduling, parallel gates and logical resource estimates 038/047/048. |
| 11. Bit/phase errors, syndrome, repeated cycles, logical-state preservation, leakage and logical vs physical error | S/P | 031–036 code/channel models, erasure and flag audits, temporal filtering and adaptive stopping. Logical gates, ancilla physical implementation, persistent leakage, meaningful logical error comparison across code sizes/fault threshold 047; no FT proof. |
| 12. Reference vs Th T1/T2, single/two-qubit fidelity, SPAM, heating, transport, gate duration, shuttling overhead, logical error | O/P | Individual thorium model values exist; matched reference, uncertainty, reproducibility and complete comparison table 045/046/050. |

Additional explicit user branches: EPC latest-state rolling handoff
013–036 component models (040 actual repeated gate workload);
analogue and annealing dedicated models not yet implemented (041–042);
networking local emission/receiver/teleportation/bank/purification
023–030, but two-ended migration, EQCP/EQP/EQCMP, resource replenishment
and interfacing still pending (043–044). EPC's 29-minute T2 is an
assumption, not measured active coherence; no-cloning and resource
conservation apply.

## Agreed simulation-release target: EXP-050 (supersedes EXP-046)

| EXP | Planned coverage |
|---|---|
| 038 | Chain split/merge, changing modes, reordering and junction trajectories, recooling. |
| 039 | Two-qubit and simultaneous RB, post-transport and storage retrieval workload; crosstalk/readout disturbance. |
| 040 | EPC repeated entangled-register rolling transfer, reset/reuse, gate workload versus matched stationary baseline. |
| 041 | Dedicated analogue Hamiltonian dynamics, observables, interaction and EPC handoff. |
| 042 | Dedicated quantum annealing Ising schedule, ground-state success, gaps and EPC handoff comparison. |
| 043 | EPC remote two-sided entanglement migration using local operations, EQCP/EQP/EQCMP roles, separate proposed network memory. |
| 044 | Network resource consumption/replenishment, routing, authentication/control, distributed operation, interface. |
| 045 | Fair matched reference-ion comparison for physical encoding, T1/T2, gate/readout/transport/heating metrics with qualified parameters. |
| 046 | Environmental parameter uncertainty, field-dependent relaxation/phase, Markov/non-Markov/correlated noise, worst-case and temperature sensitivity. |
| 047 | Logical gate/QEC compatibility, logical vs physical errors, persistent leakage and repeat-cycle failure budgets. |
| 048 | QCCD resource scales 2/4/8/16/32, transport counts, zones, parallelism, crosstalk and total timing/error. |
| 049 | Integrated digital/analogue/annealing/network workflows and realistic reset/transport/EPC resource accounting; revisit remaining checklist gaps. |
| 050 | Consolidated reproducible simulator release, full local regression, comparison matrix, uncertainty/limitations and experimental validation plan. |

Freeze the first simulation release at EXP-050, with remaining failed
or unresolved requirements explicitly documented instead of marking
them solved. Physical validation is a separate phase. The planned
scope is an allocation of simulation milestones, not a guarantee
that all research problems can be solved in thirteen experiments.
