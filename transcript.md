# Thorium-229 nuclear qubits in a QCCD

[Watch the film](./Thorium-229-QCCD-EPC.mp4) · [Back to the project](../README.md)

This animated walkthrough covers Paul Nwekpa’s Entangled Processor Chip proposal and the simulated results. The notes below the narration describe the diagrams and link to source data.

## 00:00 · The thorium ion

Can a quantum calculation change hands without losing its place? In this simulation, the first thing to follow is a single atom of thorium-229. Take away three electrons, and you have a positively charged ion.

> **On screen** · The schematic singles out the three electrons removed to form ²²⁹Th³⁺. Atomic dimensions and orbits are illustrative.

## 00:19 · Nuclear encoding

Look inside the nucleus. Its ground state represents zero. A long-lived excited state, the isomer, represents one. A qubit can hold a superposition of both states. The challenge is keeping their relative phase intact.

> **On screen** · The model assigns the nuclear ground state to |0⟩ and the isomer to |1⟩. Their separation is about 8.356 eV.

## 00:39 · QCCD transport and cooling

In a quantum charge-coupled device, or QCCD, electric fields guide the ions. Watch this pair travel from storage to a region where they can interact. Moving them can excite their motion. Cooling reduces that vibration while we try to preserve the qubits.

> **On screen** · Electrodes move the confinement region. Cooling reduces motional excitation. Reset prepares a known internal state.

## 00:59 · Control, entanglement and readout

The model uses two colours of laser light to drive a nuclear transition through an electronic bridge. With two ions, a shared vibration can mediate a gate that entangles their qubits. At readout, the simulation maps each nuclear state to a different pattern of detected light.

> **On screen** · The model uses nominal 269 nm and 330 nm light for the proposed electron bridge. The two-ion gate uses a shared motional mode. Photon records are illustrative.

## 01:18 · EPC and Bell pairs

Now, leave the ions in place. Can the information itself move? That’s the idea behind the Entangled Processor Chip, or EPC. For one qubit, we first prepare an entangled pair. One half is here, and the other is at the destination.

> **On screen** · The EPC proposal divides the workload into segments. The source carrier holds the input. A separate helper and the receiver share a Bell pair.

## 01:38 · Measurement, correction and reuse

A joint measurement consumes the source qubit’s state and the nearby half of the pair. Two classical bits tell the receiver which correction to apply. The computation can continue there. No spare copy remains. Now it's safe to reset the old carrier for reuse.

> **On screen** · A measurement and classical feedforward transfer the state in the ideal protocol. A failed committed transfer leaves no backup. Reset and reuse are model assumptions.

## 01:58 · Digital, analogue, annealing and networking

Digital circuits use a sequence of gates. In analogue mode, the spins evolve together under a chosen interaction. That interaction changes gradually to favour a low-energy answer. A separate network model explores remote transfers, assuming a working interface.

> **On screen** · The annealing diagram shows a driver term giving way to a problem Hamiltonian. The network study assumes a hypothetical interface to a ¹⁷¹Yb⁺ reference memory.

## 02:19 · Rolling versus stationary

So, does switching carriers actually help? In our baseline simulation, no. About 83% of the rolling jobs reached readout. But their average fidelity, counting every attempt, was only one and a half percent. Keeping the qubits in place gave about 3.3%.

> **On screen** · In [EXP-049](../results/EXP-049/integrated_workflow_summary.json), 80 of 96 rolling jobs reached readout. Mean unconditional fidelity was 1.48% for rolling EPC and 3.33% for stationary operation. Completion and fidelity answer different questions.

## 02:39 · Where the model loses fidelity

One clue comes from the two-ion gate. Only about half the population stayed in the qubit states. The next test is to reduce that loss and repeat the comparison. All 50 simulations are available to explore.

> **On screen** · In [EXP-046](../results/EXP-046/environment_summary.json), the 28.44 ms two-ion gate retained 51.21% of the population. Its conditional fidelity of 88.82% corresponds to 45.48% unconditional fidelity. A fresh carrier inherits earlier errors.

---

Original animation with AI-generated narration and instrumental music. Values are simulation outputs. The illustrated interfaces and control pathways require experimental validation.
