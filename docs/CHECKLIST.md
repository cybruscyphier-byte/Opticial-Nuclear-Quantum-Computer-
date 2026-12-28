# Verification checklist · item-by-item evidence

This companion expands the [EXP-050 checklist](../results/EXP-050/checklist_coverage.csv). The original list contains 105 checkboxes in sections 1–11. Section 12 adds a comparison table and a repeatability requirement. Each experiment number links to its implementation.

**Modeled** means the requested calculation or test exists at the stated abstraction. **Partial** identifies a proxy or missing part of the question. A modeled test can produce an unfavorable result. Neither label certifies physical performance. These item-level judgments are a manual review, separate from the 27 grouped labels in EXP-050.


## 1. Define the new qubit

| Item | Requirement | Scope | EXP | Evidence or remaining work |
| ---: | --- | --- | --- | --- |
| 1 | What physical states represent the logical 0 and 1 states? | Modeled | [001](../src/th229_qccd/exp001_constants.py) · [004](../src/th229_qccd/exp004_clock_pair.py) · [010](../src/th229_qccd/exp010_resonance.py) | Ground and isomer basis with separate candidate sublevel choices. |
| 2 | What is the energy difference between the states? | Modeled | [001](../src/th229_qccd/exp001_constants.py) · [010](../src/th229_qccd/exp010_resonance.py) | Distinguish a reference transition from a hyperfine-resolved prediction. |
| 3 | What is the transition frequency? | Modeled | [001](../src/th229_qccd/exp001_constants.py) · [010](../src/th229_qccd/exp010_resonance.py) | Distinguish a reference transition from a hyperfine-resolved prediction. |
| 4 | What is the qubit encoding: hyperfine, optical, Zeeman or another encoding? | Modeled | [002](../src/th229_qccd/exp002_hyperfine.py) · [004](../src/th229_qccd/exp004_clock_pair.py) · [012](../src/th229_qccd/exp012_polarization.py) | Nuclear-state encoding with electronic, hyperfine and magnetic labels. |
| 5 | What is the sensitivity to magnetic fields, electric fields and temperature? | Partial | [004](../src/th229_qccd/exp004_clock_pair.py) · [018](../src/th229_qccd/exp018_coherence.py) · [046](../src/th229_qccd/exp046_environmental_noise.py) | Susceptibility and temperature coefficients remain assumptions. |
| 6 | How is the qubit initialized? | Partial | [016](../src/th229_qccd/exp016_spam.py) · [049](../src/th229_qccd/exp049_integrated_workflows.py) | Effective preparation and repump probabilities require physical calibration. |
| 7 | How is it manipulated? | Modeled | [005](../src/th229_qccd/exp005_rabi.py) · [009](../src/th229_qccd/exp009_electron_bridge.py) · [013](../src/th229_qccd/exp013_three_level.py) · [014](../src/th229_qccd/exp014_branching.py) · [017](../src/th229_qccd/exp017_single_qubit.py) | Direct and bridge-mediated control models. |
| 8 | How is it measured? | Partial | [016](../src/th229_qccd/exp016_spam.py) · [017](../src/th229_qccd/exp017_single_qubit.py) | Assumed electronic mapping and count distributions. |
| 9 | How does it interact with other qubits? | Partial | [021](../src/th229_qccd/exp021_sidebands.py) · [022](../src/th229_qccd/exp022_entanglement.py) | Effective spin-dependent force with selected motional modes. |

## 2. Qubit coherence and stability simulations

| Item | Requirement | Scope | EXP | Evidence or remaining work |
| ---: | --- | --- | --- | --- |
| 10 | Excited-state population over time. | Modeled | [003](../src/th229_qccd/exp003_coherence.py) · [018](../src/th229_qccd/exp018_coherence.py) | Isomer relaxation, including a superposition with initial population 0.5. |
| 11 | Population decay under different environmental conditions. | Partial | [003](../src/th229_qccd/exp003_coherence.py) · [046](../src/th229_qccd/exp046_environmental_noise.py) | Phenomenological relaxation law with assumed field dependence. |
| 12 | Changes in $T_1$ under magnetic-field fluctuations. | Partial | [003](../src/th229_qccd/exp003_coherence.py) · [046](../src/th229_qccd/exp046_environmental_noise.py) | Phenomenological relaxation law with assumed field dependence. |
| 13 | Compare the new qubit with established ion-trap qubits. | Partial | [045](../src/th229_qccd/exp045_reference_comparison.py) | One reference species and asymmetric loss assumptions. |
| 14 | Simulate Ramsey fringes. | Modeled | [018](../src/th229_qccd/exp018_coherence.py) | Finite pulses and analytical envelopes for Ramsey and Hahn echo. |
| 15 | Simulate spin-echo sequences. | Modeled | [018](../src/th229_qccd/exp018_coherence.py) | Finite pulses and analytical envelopes for Ramsey and Hahn echo. |
| 16 | Introduce magnetic-field noise. | Modeled | [015](../src/th229_qccd/exp015_laser_noise.py) · [018](../src/th229_qccd/exp018_coherence.py) · [046](../src/th229_qccd/exp046_environmental_noise.py) | Assumed fields, drive errors and frequency noise processes. |
| 17 | Introduce laser-frequency noise where relevant. | Modeled | [015](../src/th229_qccd/exp015_laser_noise.py) · [018](../src/th229_qccd/exp018_coherence.py) · [046](../src/th229_qccd/exp046_environmental_noise.py) | Assumed fields, drive errors and frequency noise processes. |
| 18 | Introduce electric-field fluctuations. | Modeled | [015](../src/th229_qccd/exp015_laser_noise.py) · [018](../src/th229_qccd/exp018_coherence.py) · [046](../src/th229_qccd/exp046_environmental_noise.py) | Assumed fields, drive errors and frequency noise processes. |
| 19 | Calculate $T_2^*$ and echo coherence time. | Modeled | [018](../src/th229_qccd/exp018_coherence.py) · [046](../src/th229_qccd/exp046_environmental_noise.py) | Separate unconditional and conditional decay times. |
| 20 | Compare coherence under identical noise assumptions. | Modeled | [045](../src/th229_qccd/exp045_reference_comparison.py) · [046](../src/th229_qccd/exp046_environmental_noise.py) | Equal-frequency-noise and distinct relative-noise scenarios. |
| 21 | State evolution on the Bloch sphere. | Modeled | [017](../src/th229_qccd/exp017_single_qubit.py) · [018](../src/th229_qccd/exp018_coherence.py) | Bloch components as a function of rotation or idle duration. |
| 22 | State preservation during idle periods. | Modeled | [018](../src/th229_qccd/exp018_coherence.py) · [019](../src/th229_qccd/exp019_storage.py) | Idle channels and hypothetical storage round trips. |
| 23 | Sensitivity to phase errors. | Modeled | [015](../src/th229_qccd/exp015_laser_noise.py) · [017](../src/th229_qccd/exp017_single_qubit.py) | Phase and intensity perturbation sweeps. |
| 24 | Sensitivity to amplitude errors. | Modeled | [015](../src/th229_qccd/exp015_laser_noise.py) · [017](../src/th229_qccd/exp017_single_qubit.py) | Phase and intensity perturbation sweeps. |
| 25 | State purity over time. | Modeled | [017](../src/th229_qccd/exp017_single_qubit.py) · [018](../src/th229_qccd/exp018_coherence.py) | Conditional logical purity and full-state purity have distinct meanings. |

## 3. Single-qubit gate verification

| Item | Requirement | Scope | EXP | Evidence or remaining work |
| ---: | --- | --- | --- | --- |
| 26 | Simulate an $X$ gate. | Modeled | [017](../src/th229_qccd/exp017_single_qubit.py) | Gate library includes virtual Z and composite operations. |
| 27 | Simulate a $Y$ gate. | Modeled | [017](../src/th229_qccd/exp017_single_qubit.py) | Gate library includes virtual Z and composite operations. |
| 28 | Simulate a $Z$ gate. | Modeled | [017](../src/th229_qccd/exp017_single_qubit.py) | Gate library includes virtual Z and composite operations. |
| 29 | Simulate Hadamard operation. | Modeled | [017](../src/th229_qccd/exp017_single_qubit.py) | Gate library includes virtual Z and composite operations. |
| 30 | Test arbitrary single-qubit rotations. | Modeled | [017](../src/th229_qccd/exp017_single_qubit.py) · [020](../src/th229_qccd/exp020_benchmarking.py) | Euler sequences and repeated operations. |
| 31 | Test repeated gate operations. | Modeled | [017](../src/th229_qccd/exp017_single_qubit.py) · [020](../src/th229_qccd/exp020_benchmarking.py) | Euler sequences and repeated operations. |
| 32 | Test gate errors caused by laser intensity fluctuations. | Modeled | [015](../src/th229_qccd/exp015_laser_noise.py) · [017](../src/th229_qccd/exp017_single_qubit.py) | Per-leg intensity, timing and phase changes. |
| 33 | Test pulse-duration errors. | Modeled | [015](../src/th229_qccd/exp015_laser_noise.py) · [017](../src/th229_qccd/exp017_single_qubit.py) | Per-leg intensity, timing and phase changes. |
| 34 | Test phase errors. | Modeled | [015](../src/th229_qccd/exp015_laser_noise.py) · [017](../src/th229_qccd/exp017_single_qubit.py) | Per-leg intensity, timing and phase changes. |
| 35 | Measure gate fidelity. | Modeled | [017](../src/th229_qccd/exp017_single_qubit.py) · [020](../src/th229_qccd/exp020_benchmarking.py) · [045](../src/th229_qccd/exp045_reference_comparison.py) | Numerical channel metrics and simulated benchmarking. |

## 4. Two-qubit entanglement verification

| Item | Requirement | Scope | EXP | Evidence or remaining work |
| ---: | --- | --- | --- | --- |
| 36 | Two-qubit state evolution. | Modeled | [022](../src/th229_qccd/exp022_entanglement.py) | Reduced spin and finite-motion calculations. The Bell target has a relative i phase. |
| 37 | Bell-state preparation. | Modeled | [022](../src/th229_qccd/exp022_entanglement.py) | Reduced spin and finite-motion calculations. The Bell target has a relative i phase. |
| 38 | Entanglement fidelity. | Modeled | [022](../src/th229_qccd/exp022_entanglement.py) | Reduced spin and finite-motion calculations. The Bell target has a relative i phase. |
| 39 | Sensitivity to motional heating. | Modeled | [022](../src/th229_qccd/exp022_entanglement.py) · [046](../src/th229_qccd/exp046_environmental_noise.py) | Heating rate, phase, amplitude and duration sweeps. |
| 40 | Sensitivity to laser phase fluctuations. | Modeled | [022](../src/th229_qccd/exp022_entanglement.py) · [046](../src/th229_qccd/exp046_environmental_noise.py) | Heating rate, phase, amplitude and duration sweeps. |
| 41 | Sensitivity to imperfect coupling. | Modeled | [022](../src/th229_qccd/exp022_entanglement.py) · [046](../src/th229_qccd/exp046_environmental_noise.py) | Heating rate, phase, amplitude and duration sweeps. |
| 42 | Two-qubit gate duration. | Modeled | [022](../src/th229_qccd/exp022_entanglement.py) · [046](../src/th229_qccd/exp046_environmental_noise.py) | Heating rate, phase, amplitude and duration sweeps. |
| 43 | Crosstalk between neighboring qubits. | Partial | [022](../src/th229_qccd/exp022_entanglement.py) · [039](../src/th229_qccd/exp039_advanced_rb.py) · [048](../src/th229_qccd/exp048_qccd_scalability.py) | Spectator and simultaneous-operation proxies need a calibrated coupling map. |

## 5. Ion-trap motional dynamics

| Item | Requirement | Scope | EXP | Evidence or remaining work |
| ---: | --- | --- | --- | --- |
| 44 | Simulate motional heating. | Modeled | [006](../src/th229_qccd/exp006_motional.py) · [007](../src/th229_qccd/exp007_cooling.py) · [021](../src/th229_qccd/exp021_sidebands.py) | Thermal heating, occupation traces and recooling. |
| 45 | Calculate initial phonon occupation. | Modeled | [006](../src/th229_qccd/exp006_motional.py) · [007](../src/th229_qccd/exp007_cooling.py) · [021](../src/th229_qccd/exp021_sidebands.py) | Thermal heating, occupation traces and recooling. |
| 46 | Calculate final phonon occupation. | Modeled | [006](../src/th229_qccd/exp006_motional.py) · [007](../src/th229_qccd/exp007_cooling.py) · [021](../src/th229_qccd/exp021_sidebands.py) | Thermal heating, occupation traces and recooling. |
| 47 | Test sensitivity to electric-field noise. | Modeled | [037](../src/th229_qccd/exp037_transport.py) · [046](../src/th229_qccd/exp046_environmental_noise.py) | Illustrative electric-field spectral density and heating conversion. |
| 48 | Investigate changes in motional frequency. | Modeled | [006](../src/th229_qccd/exp006_motional.py) · [038](../src/th229_qccd/exp038_chain_junction.py) · [046](../src/th229_qccd/exp046_environmental_noise.py) | Trap-frequency sweep and time-dependent mode model. |
| 49 | Test how heating affects entangling-gate fidelity. | Modeled | [022](../src/th229_qccd/exp022_entanglement.py) · [046](../src/th229_qccd/exp046_environmental_noise.py) | Thermal occupation and diffusion enter modeled entangling gates. |
| 50 | Compare the new qubit's gate performance at different motional temperatures. | Modeled | [022](../src/th229_qccd/exp022_entanglement.py) · [046](../src/th229_qccd/exp046_environmental_noise.py) | Thermal occupation and diffusion enter modeled entangling gates. |
| 51 | Lamb–Dicke regime validity. | Modeled | [006](../src/th229_qccd/exp006_motional.py) · [008](../src/th229_qccd/exp008_two_colour.py) · [021](../src/th229_qccd/exp021_sidebands.py) · [048](../src/th229_qccd/exp048_qccd_scalability.py) | Validity is checked. The nominal 32-ion gate schedule fails the screen. |
| 52 | Motional sideband coupling. | Modeled | [021](../src/th229_qccd/exp021_sidebands.py) · [022](../src/th229_qccd/exp022_entanglement.py) | Carrier and sideband amplitudes, thermal averaging and truncation tests. |
| 53 | Carrier transition behavior. | Modeled | [021](../src/th229_qccd/exp021_sidebands.py) · [022](../src/th229_qccd/exp022_entanglement.py) | Carrier and sideband amplitudes, thermal averaging and truncation tests. |
| 54 | Red and blue sideband behavior. | Modeled | [021](../src/th229_qccd/exp021_sidebands.py) · [022](../src/th229_qccd/exp022_entanglement.py) | Carrier and sideband amplitudes, thermal averaging and truncation tests. |
| 55 | Sensitivity to motional excitation. | Modeled | [021](../src/th229_qccd/exp021_sidebands.py) · [022](../src/th229_qccd/exp022_entanglement.py) | Carrier and sideband amplitudes, thermal averaging and truncation tests. |

## 6. QCCD-specific verification

| Item | Requirement | Scope | EXP | Evidence or remaining work |
| ---: | --- | --- | --- | --- |
| 56 | Simulate transport between storage and compute zones. | Modeled | [037](../src/th229_qccd/exp037_transport.py) · [038](../src/th229_qccd/exp038_chain_junction.py) · [048](../src/th229_qccd/exp048_qccd_scalability.py) | Prescribed motion, phase correction and repeated paths. No electrode solution. |
| 57 | Compare the internal state before and after transport. | Modeled | [037](../src/th229_qccd/exp037_transport.py) · [038](../src/th229_qccd/exp038_chain_junction.py) · [048](../src/th229_qccd/exp048_qccd_scalability.py) | Prescribed motion, phase correction and repeated paths. No electrode solution. |
| 58 | Simulate transport-induced phase shifts. | Modeled | [037](../src/th229_qccd/exp037_transport.py) · [038](../src/th229_qccd/exp038_chain_junction.py) · [048](../src/th229_qccd/exp048_qccd_scalability.py) | Prescribed motion, phase correction and repeated paths. No electrode solution. |
| 59 | Examine motional excitation. | Modeled | [037](../src/th229_qccd/exp037_transport.py) · [038](../src/th229_qccd/exp038_chain_junction.py) · [048](../src/th229_qccd/exp048_qccd_scalability.py) | Prescribed motion, phase correction and repeated paths. No electrode solution. |
| 60 | Test coherence after repeated transport. | Modeled | [037](../src/th229_qccd/exp037_transport.py) · [038](../src/th229_qccd/exp038_chain_junction.py) · [048](../src/th229_qccd/exp048_qccd_scalability.py) | Prescribed motion, phase correction and repeated paths. No electrode solution. |
| 61 | Evaluate the impact of transport on later entangling gates. | Partial | [037](../src/th229_qccd/exp037_transport.py) · [039](../src/th229_qccd/exp039_advanced_rb.py) · [048](../src/th229_qccd/exp048_qccd_scalability.py) | Thermal-equivalent proxy does not propagate the full correlated spin-motion state. |
| 62 | Verify the internal state after splitting an ion chain. | Modeled | [038](../src/th229_qccd/exp038_chain_junction.py) | Stage-wise internal fidelity and mode occupations over prescribed cycles. |
| 63 | Verify the internal state after merging ion chains. | Modeled | [038](../src/th229_qccd/exp038_chain_junction.py) | Stage-wise internal fidelity and mode occupations over prescribed cycles. |
| 64 | Examine changes in motional modes. | Modeled | [038](../src/th229_qccd/exp038_chain_junction.py) | Stage-wise internal fidelity and mode occupations over prescribed cycles. |
| 65 | Test coherence after repeated split-and-merge cycles. | Modeled | [038](../src/th229_qccd/exp038_chain_junction.py) | Stage-wise internal fidelity and mode occupations over prescribed cycles. |
| 66 | Examine the effects of junction traversal. | Partial | [038](../src/th229_qccd/exp038_chain_junction.py) · [048](../src/th229_qccd/exp048_qccd_scalability.py) | Curved and straight paths model a junction without its complete RF fields. |
| 67 | Evaluate changes in motional excitation. | Partial | [038](../src/th229_qccd/exp038_chain_junction.py) · [048](../src/th229_qccd/exp048_qccd_scalability.py) | Curved and straight paths model a junction without its complete RF fields. |
| 68 | Test whether the qubit retains its computational state. | Partial | [038](../src/th229_qccd/exp038_chain_junction.py) · [048](../src/th229_qccd/exp048_qccd_scalability.py) | Curved and straight paths model a junction without its complete RF fields. |
| 69 | Compare different transport paths. | Partial | [038](../src/th229_qccd/exp038_chain_junction.py) · [048](../src/th229_qccd/exp048_qccd_scalability.py) | Curved and straight paths model a junction without its complete RF fields. |

## 7. State preparation and measurement (SPAM)

| Item | Requirement | Scope | EXP | Evidence or remaining work |
| ---: | --- | --- | --- | --- |
| 70 | Simulate initialization into the ground state (0). | Modeled | [016](../src/th229_qccd/exp016_spam.py) · [017](../src/th229_qccd/exp017_single_qubit.py) | Prepare the ground state and apply an X pulse for the isomer. |
| 71 | Simulate initialization into the isomer (1). | Modeled | [016](../src/th229_qccd/exp016_spam.py) · [017](../src/th229_qccd/exp017_single_qubit.py) | Prepare the ground state and apply an X pulse for the isomer. |
| 72 | Test measurement in the computational basis. | Modeled | [016](../src/th229_qccd/exp016_spam.py) · [017](../src/th229_qccd/exp017_single_qubit.py) | Count model and rotations into the measurement basis. |
| 73 | Test measurement after basis rotations. | Modeled | [016](../src/th229_qccd/exp016_spam.py) · [017](../src/th229_qccd/exp017_single_qubit.py) | Count model and rotations into the measurement basis. |
| 74 | Calculate state-preparation error. | Modeled | [016](../src/th229_qccd/exp016_spam.py) | Thresholded photon statistics, misclassification and readout contrast. |
| 75 | Calculate measurement error. | Modeled | [016](../src/th229_qccd/exp016_spam.py) | Thresholded photon statistics, misclassification and readout contrast. |
| 76 | Investigate readout contrast. | Modeled | [016](../src/th229_qccd/exp016_spam.py) | Thresholded photon statistics, misclassification and readout contrast. |
| 77 | Investigate measurement-induced disturbance. | Partial | [039](../src/th229_qccd/exp039_advanced_rb.py) · [046](../src/th229_qccd/exp046_environmental_noise.py) | Neighbor dephasing proxy. Full measurement backaction remains open. |

## 8. Randomized benchmarking (RB)

| Item | Requirement | Scope | EXP | Evidence or remaining work |
| ---: | --- | --- | --- | --- |
| 78 | Standard single-qubit randomized benchmarking. | Modeled | [020](../src/th229_qccd/exp020_benchmarking.py) · [039](../src/th229_qccd/exp039_advanced_rb.py) | Single- and two-qubit Clifford sampling with inversion. |
| 79 | Two-qubit randomized benchmarking. | Modeled | [020](../src/th229_qccd/exp020_benchmarking.py) · [039](../src/th229_qccd/exp039_advanced_rb.py) | Single- and two-qubit Clifford sampling with inversion. |
| 80 | Interleaved randomized benchmarking. | Modeled | [020](../src/th229_qccd/exp020_benchmarking.py) · [039](../src/th229_qccd/exp039_advanced_rb.py) | Interleaved X and MS. Under leakage, ratios are heuristic. |
| 81 | Simultaneous randomized benchmarking. | Modeled | [039](../src/th229_qccd/exp039_advanced_rb.py) | Simultaneous single-qubit sequences with an assumed ZZ coupling. |
| 82 | Benchmarking after ion transport. | Modeled | [039](../src/th229_qccd/exp039_advanced_rb.py) | Transport inserted at midpoint or repeatedly. |
| 83 | Benchmarking after repeated storage and retrieval. | Partial | [019](../src/th229_qccd/exp019_storage.py) · [039](../src/th229_qccd/exp039_advanced_rb.py) | Repeated storage cycles and midpoint RB exist separately. A repeated retrieval RB sweep remains open. |

## 9. Noise modelling and robustness

| Item | Requirement | Scope | EXP | Evidence or remaining work |
| ---: | --- | --- | --- | --- |
| 84 | Ideal simulation. | Modeled | [014](../src/th229_qccd/exp014_branching.py) · [022](../src/th229_qccd/exp022_entanglement.py) · [047](../src/th229_qccd/exp047_logical_qec.py) · [049](../src/th229_qccd/exp049_integrated_workflows.py) | Ideal controls verify limits of selected calculations. |
| 85 | Realistic noise simulation. | Partial | [014](../src/th229_qccd/exp014_branching.py) · [015](../src/th229_qccd/exp015_laser_noise.py) · [046](../src/th229_qccd/exp046_environmental_noise.py) | Noise channels are motivated by the physics but lack device calibration. |
| 86 | Sensitivity analysis. | Modeled | [045](../src/th229_qccd/exp045_reference_comparison.py) · [046](../src/th229_qccd/exp046_environmental_noise.py) | Parameter sweeps and sampled quantiles over assumed ranges. |
| 87 | Parameter uncertainty analysis. | Modeled | [045](../src/th229_qccd/exp045_reference_comparison.py) · [046](../src/th229_qccd/exp046_environmental_noise.py) | Parameter sweeps and sampled quantiles over assumed ranges. |
| 88 | Worst-case performance analysis. | Partial | [046](../src/th229_qccd/exp046_environmental_noise.py) | Observed minima and named stress cases do not certify a global worst case. |
| 89 | Long-duration stability analysis. | Partial | [018](../src/th229_qccd/exp018_coherence.py) · [019](../src/th229_qccd/exp019_storage.py) · [043](../src/th229_qccd/exp043_network_migration.py) · [046](../src/th229_qccd/exp046_environmental_noise.py) | Extended modeled traces lack measured multi-day drift and repeatability. |

## 10. Scalability tests

| Item | Requirement | Scope | EXP | Evidence or remaining work |
| ---: | --- | --- | --- | --- |
| 90 | Total circuit execution time. | Modeled | [048](../src/th229_qccd/exp048_qccd_scalability.py) | Serial and parallel scheduled durations at five sizes. |
| 91 | Average gate fidelity. | Partial | [048](../src/th229_qccd/exp048_qccd_scalability.py) | Aggregate gate proxies can violate the underlying motion approximation. |
| 92 | Transport overhead. | Modeled | [048](../src/th229_qccd/exp048_qccd_scalability.py) | Busy time, movement events, ion transfers and junction traversals. |
| 93 | Number of required shuttling operations. | Modeled | [048](../src/th229_qccd/exp048_qccd_scalability.py) | Busy time, movement events, ion transfers and junction traversals. |
| 94 | Crosstalk. | Partial | [039](../src/th229_qccd/exp039_advanced_rb.py) · [048](../src/th229_qccd/exp048_qccd_scalability.py) | Simplified crosstalk, Pauli sampling and product estimates. |
| 95 | Total accumulated error. | Partial | [039](../src/th229_qccd/exp039_advanced_rb.py) · [048](../src/th229_qccd/exp048_qccd_scalability.py) | Simplified crosstalk, Pauli sampling and product estimates. |
| 96 | Storage-zone performance. | Partial | [048](../src/th229_qccd/exp048_qccd_scalability.py) | Modeled storage dwell and parallel schedules require validated channel inputs. |
| 97 | Parallel gate performance. | Partial | [048](../src/th229_qccd/exp048_qccd_scalability.py) | Modeled storage dwell and parallel schedules require validated channel inputs. |
| 98 | Error-correction compatibility. | Partial | [047](../src/th229_qccd/exp047_logical_qec.py) · [048](../src/th229_qccd/exp048_qccd_scalability.py) | Resource bounds do not constitute a complete fault-tolerant schedule. |

## 11. Quantum error correction compatibility

| Item | Requirement | Scope | EXP | Evidence or remaining work |
| ---: | --- | --- | --- | --- |
| 99 | Bit-flip error behavior. | Modeled | [031](../src/th229_qccd/exp031_encoded_handoff.py) · [032](../src/th229_qccd/exp032_temporal_qec.py) · [033](../src/th229_qccd/exp033_syndrome_circuit.py) · [034](../src/th229_qccd/exp034_flag_ancilla.py) · [035](../src/th229_qccd/exp035_circuit_temporal.py) · [047](../src/th229_qccd/exp047_logical_qec.py) | Pauli errors, syndrome circuits, flags and repeated correction. |
| 100 | Phase-flip error behavior. | Modeled | [031](../src/th229_qccd/exp031_encoded_handoff.py) · [032](../src/th229_qccd/exp032_temporal_qec.py) · [033](../src/th229_qccd/exp033_syndrome_circuit.py) · [034](../src/th229_qccd/exp034_flag_ancilla.py) · [035](../src/th229_qccd/exp035_circuit_temporal.py) · [047](../src/th229_qccd/exp047_logical_qec.py) | Pauli errors, syndrome circuits, flags and repeated correction. |
| 101 | Syndrome measurement. | Modeled | [031](../src/th229_qccd/exp031_encoded_handoff.py) · [032](../src/th229_qccd/exp032_temporal_qec.py) · [033](../src/th229_qccd/exp033_syndrome_circuit.py) · [034](../src/th229_qccd/exp034_flag_ancilla.py) · [035](../src/th229_qccd/exp035_circuit_temporal.py) · [047](../src/th229_qccd/exp047_logical_qec.py) | Pauli errors, syndrome circuits, flags and repeated correction. |
| 102 | Repeated error-correction cycles. | Modeled | [031](../src/th229_qccd/exp031_encoded_handoff.py) · [032](../src/th229_qccd/exp032_temporal_qec.py) · [033](../src/th229_qccd/exp033_syndrome_circuit.py) · [034](../src/th229_qccd/exp034_flag_ancilla.py) · [035](../src/th229_qccd/exp035_circuit_temporal.py) · [047](../src/th229_qccd/exp047_logical_qec.py) | Pauli errors, syndrome circuits, flags and repeated correction. |
| 103 | Logical-state preservation. | Modeled | [032](../src/th229_qccd/exp032_temporal_qec.py) · [047](../src/th229_qccd/exp047_logical_qec.py) | Retention, joint identity and persistent leakage are tracked. Errors remain substantial. |
| 104 | Leakage outside the computational subspace. | Modeled | [032](../src/th229_qccd/exp032_temporal_qec.py) · [047](../src/th229_qccd/exp047_logical_qec.py) | Retention, joint identity and persistent leakage are tracked. Errors remain substantial. |
| 105 | Logical error rate versus physical error rate. | Partial | [047](../src/th229_qccd/exp047_logical_qec.py) | Matched and native uncoded workloads compared. No nominal suppression or code-distance scaling demonstrated. |

## 12. Final performance comparison

The [matched reference table](../results/EXP-050/performance_comparison.csv) covers the equal-carrier-duration and illustrative-native-speed cases separately. All values are model inputs or derived outputs.

| Metric | Evidence | Boundary |
| --- | --- | --- |
| T₁ | EXP-045, 046 | Population lifetime anchors come from separate studies. |
| T₂ | EXP-045, 046 | Ramsey and echo 1/e times depend on assumed noise. |
| Single-qubit fidelity | EXP-045, 046 | Average X gate fidelity includes leakage. |
| Two-qubit fidelity | EXP-045, 046 | Average MS gate fidelity and Bell overlap differ. |
| SPAM error | EXP-016, 045 | Equal assumed SPAM in the matched comparison. |
| Heating rate | EXP-045, 046 | Same electric field spectrum with species-dependent heating. |
| Transport fidelity | EXP-037, 038, 045 | Prescribed waveform and phase compensation. |
| Gate duration | EXP-045 | Separate carrier and entangling gate times. |
| Shuttling overhead | EXP-045, 048 | Single-transfer overhead and total schedule runtime differ. |
| Logical error rate | EXP-047 | No matched calcium code-level result. |

**Uncertainty and repeatability remain partial.** [EXP-046 and EXP-049](../results/EXP-050/uncertainty.csv) report parameter sensitivity and Monte Carlo sampling error. They do not supply experimental uncertainties or repeated hardware measurements for every metric.

## Additional EPC workstreams

Rolling transfer, analogue simulation, annealing, network operations and reset/reuse are included in [the grouped audit](../results/EXP-050/checklist_coverage.csv). Physical transduction, microscopic reset, full chip integration, manufacturability and device-scale experimental validation remain open. See the [validation plan](../results/EXP-050/hardware_validation_plan.csv).
