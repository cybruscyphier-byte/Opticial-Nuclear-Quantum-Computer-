# EXP-038 — Two-ion split, merge, reorder and junction transport

> **Archive note** · Use the [current installation guide](../../README.md#quick-start) for this combined repository. The original add-on commands and verification counts below are historical.

229Th3+ nuclear-ground/isomer QCCD/EPC simulator. Extends EXP-037's
single-ion transport to two identical ions with evolving planar
normal modes, tracked logical labels and phase-preserving transport
checks. Requires existing EXP-021, EXP-024, EXP-025, EXP-037 and their
dependencies. No additional packages or earlier file replacements.

## Run from the existing project root in PowerShell

```powershell
Expand-Archive -LiteralPath "$HOME\Downloads\EXP-038-add-on.zip" -DestinationPath . -Force
..\.venv\Scripts\python.exe -m pytest tests/test_exp038_chain_junction.py -v
..\.venv\Scripts\python.exe -m th229_qccd.exp038_chain_junction
```

Alternatively, run `powershell -ExecutionPolicy Bypass -File .\run_exp038.ps1`.
Outputs are written to results/EXP-038/ (JSON with full configurations,
per-stage traces, and same-time stationary comparison; CSV with each
stage's endpoint). All rates, durations and geometry except established
project atomic constants/anchors are sensitivity assumptions.

## Physical abstraction

Two 229Th3+ ions of mass 3.803135075e-25 kg and charge +3e, axial 1 MHz,
radial 2 MHz, starting separation d=(2 Q^2/(4 pi epsilon_0 m omega^2))^(1/3).
Prescribed minimum-jerk equilibrium trajectories split the ions to 25 um,
carry the pair 200 um around a smooth planar bow (50 um amplitude with
0.3 rad local tilt), rotate their relative coordinate by pi, then merge
them. Reversing cycles alternate zone and ordering. Split and merge 30 us,
junction 50 us, reorder 40 us, default 15% common frequency dip within
each stage. The rotated external harmonic curvature plus Coulomb
Hessian is expressed in orthonormal mass-scaled lab coordinates
(COM x/y, relative x/y). External forces needed to realize each equilibrium
are implicit; a trap electrode waveform is not constructed. Stiffness
relative block adds 2 Q^2/(4 pi epsilon_0 m d^3)(3 uu^T-I). Initial
frequencies at defaults are 1, sqrt(3), sqrt(3), 2 MHz. Mode frequencies
are sorted at each endpoint; degenerate eigenmode labels are not tracked.

Gaussian state propagation: reference length l=sqrt(hbar/(m omega)),
q=(x-x_eq)/l, p=p_phys*l/hbar. Integrate moving equilibrium mean and
covariance with Hamiltonian drift A=[[0,omega I],[-K/omega,0]],
mean derivative A mean minus prescribed equilibrium velocity/l in the
position block, covariance derivative A V+V A^T+D, with D=heating*I.
This isotropic quadrature diffusion is an illustrative reference-mode
heating proxy, not a measured electric field spectrum or fixed heating
rate in each instantaneous mode. Thermal plus coherent excitation is
retained in each instantaneous normal-mode occupation. Stability is
checked on a grid of 33 points per stage. The relative RMS displacement
divided by equilibrium spacing is included BEFORE each recooling shot;
flagged when >=0.1. This is a conservative endpoint-only indicator,
not a proof of trajectory-wide harmonic validity.

After every stage, optional independent thermal attenuation of each mode
with 1 ms, gamma=2000/s, target nbar=.05. Free oscillator evolution during
recooling retained; bath diffusion lumped into target covariance. No
microscopic recooling/sympathetic species, actual voltage schedule,
micromotion, third dimension, collisions, anharmonicity, ion loss,
state-dependent motion or internal/motional entanglement modeled.
The path is a prescribed junction sensitivity proxy rather than a
physical X-junction with RF fields; it cannot establish feasibility.

## Nuclear-state preservation

Logical labels follow ions rather than their spatial slots. Reorder swaps
slots but does not apply a logical SWAP. Demonstrate using input |01>;
physical-slot fidelity becomes zero for an ideal reversed chain while
tracked logical fidelity stays one. Internal channel is the product of
local nuclear relaxation (T1=2019.773 s anchor) and Markov pure dephasing
(0.1/s), plus deterministic phase from assumed linear spatial gradient
(2e5 Hz/m x, 1e5 Hz/m y), common quasi-static 10 Hz RMS frequency noise
across ions and complete sequence, independent 10 Hz RMS per ion and
per stage including cooling. Assume state-independent per-ion recooling
loss .001 and coherence factor .999 per shot. Default candidate storage
electronic loss zero; control-exposure sensitivity uses 1/0.6 s.
Neither actual shelving nor storage-state lifetimes are demonstrated.

Report raw/ideal-known-phase-corrected conditional two-qubit average
identity-channel fidelity and Bell preservation fidelity; unconditional
values multiply survival. Conditional tracked |01> fidelity excludes
state-independent loss; use survival separately. Nuclear amplitude
damping remains inside the logical channel. Phase correction cannot
reverse stochastic noise or leakage. Stationary baseline has identical
elapsed time and noise cadence, no cooling-shot penalties. Not an
end-to-end transport-plus-MS gate channel: multi-mode coherent motion
in a subsequent entangling gate remains a follow-up.

## Sensitivity cases

Nominal, straight path (same frequency dip but zero bow/tilt), no recooling,
double operation time, deeper dip, high heating, two cycles, 7S control
exposure. Path timings can cause excitation cancellation as well as
enhancement; results are not a monotonic adiabaticity guarantee. Compare
mode populations before/after cooling as well as logical survival,
conditional/unconditional fidelity and elapsed time.

This closes the split/merge/reorder/junction checklist at the prescribed
Gaussian/channel abstraction. Physical validation, electrode design and
calibrated storage-preserving recooling are outstanding. EXP-039 planned:
two-qubit/simultaneous/post-transport benchmarking; multi-mode gate
composition remains an explicit follow-up. EXP-050 remains the simulator
release target, not a claim of experimentally operating hardware.
