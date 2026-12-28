# EXP-041 — Analogue quantum computing / Hamiltonian simulation

> **Archive note** · Use the [current installation guide](../../README.md#quick-start) for this combined repository. The original add-on commands and verification counts below are historical.

229Th3+ nuclear-ground/isomer QCCD/EPC research simulator. Simulates
continuous transverse-field Ising dynamics, not compiled digital gates
or annealing. Relates interaction strengths to this project's thorium
mass, charge, motional-mode geometry and effective bridge drive, rather
than importing another ion species' coupling numbers. No laboratory
claim or calibrated many-ion force field.

## Run (PowerShell, existing repository root)

```powershell
Expand-Archive -LiteralPath "$HOME\Downloads\EXP-041-add-on.zip" -DestinationPath . -Force
..\.venv\Scripts\python.exe -m pytest tests/test_exp041_analog.py -v
..\.venv\Scripts\python.exe -m th229_qccd.exp041_analog
```

Or run run_exp041.ps1. Output directory default results/EXP-041 (override
using --output-dir). JSON with parameter provenance, mode geometry,
coupling matrices, trajectories and finite-motion checks; two CSVs.
Requires EXP-021/022/025/026/038 and transitive project imports. No
new libraries or overwritten earlier files.

## Ion chain and Hamiltonian

Identical 229Th3+ ions of mass 3.803135075e-25 kg and charge +3e.
Resolve dimensionless equilibrium x_i - sum_j (x_i-x_j)/|x_i-x_j|^3=0
in a harmonic axial well; length unit (Q²/(4 pi eps0 m omega_z²))^(1/3).
The dimensionless axial stiffness is K_ii=1+2 sum_j 1/|x_i-x_j|³
and K_ij=-2/|x_i-x_j|³. Diagonalize K to obtain normal-mode
frequencies omega_m and real orthonormal participation b_im. COM
frequency equals trap frequency, sqrt(3) stretch frequency for 2 ions.
Assume stable linear chain; no radial stability check, RF micromotion
or finite-electrode waveforms. N=2 to 6 dense spin state limit.

Use inherited EXP-021 two-absorbed-photon k projection (nominal 269.66
and 329.91 nm geometry, not precise operating setpoints). Lamb-Dicke
eta_im=b_im k_proj sqrt(hbar/(2 m omega_m)). Carrier pi anchor 4 ms,
effective Rabi angular frequency Omega=pi/t_pi; spin-dependent
force g_im=Omega eta_im/2 as in EXP-022. Derive a modeled bichromatic
detuning delta_m=2 pi*(f_trap+detuning_hz-f_m) with default +200 Hz above
COM. Chosen rotating-frame convention:
H/hbar = sum_m delta_m a_m†a_m + sum_m S_m(a_m+a_m†) + pi f_z sum_i Z_i,
S_m=sum_i g_im X_i. Completing the square yields effective term
-S_m²/delta_m in the large-detuning/weak-force limit. Drop scalar
identity shift; J_ij=-2 sum_m g_im g_jm/delta_m in rad/s. Effective
continuous Hamiltonian:
H_eff/hbar=sum_i<j J_ij X_i X_j + pi f_z sum_i Z_i.
Default field f_z=2 Hz (angular splitting 2 pi f_z), 1 MHz trap,
0.12 s quench, 3 equal segments. No arbitrary power-law fitted to other
species. No microscopic demonstration of bichromatic nuclear-state
force, force phase stability, Stark shifts or achievable optical
powers. Coupling matrix is a theoretical sensitivity result.

Conservative indicators require max_m sum_i |g_im|/|delta_m| <0.2,
max single-ion aggregate Lamb-Dicke RMS at end of drive <0.3 (all
modes assumed to heat by Gamma*t), and field coefficient/min
detuning <0.1. For receiving geometry drift, force and field
indicator enlarged as appropriate. These arbitrary screening bounds
are not rigorous elimination errors. They do not account for
all possible mode correlations or abrupt switching. Exact mode
resonance rejected. Outputs with false indicator (high heating and
near-resonance cases) retained solely to show extrapolation danger;
do not interpret as reliable predictions. Finite nbar enters
validity screening and explicit oscillator check; leading eliminated
coherent J does not explicitly depend on nbar.

## Open-system model

Logical spin density matrix propagated with sparse Lindblad
superoperator, column-major vectorization, scipy expm_multiply.
Nuclear relaxation (T1 benchmark 2019.773 s), independent assumed
pure dephasing 0.1/s, and effective displaced-frame heating
proxy sum_m 2 Gamma D[S_m/delta_m] (balanced oscillator diffusion
in the leading displaced-frame approximation; cross spin-motion
terms omitted). This is NOT exact ion heating at noncommuting
fields. Electronic/scattering loss uses EXP-022 inherited
per-ion rates, treated as independent state-independent irreversible
loss; survival exp[-N*(gamma_e+gamma_sc)*t], kept separate from
conditional spin density. No leakage recovery, shelving or
microscopic decay branching in this effective spin model. Pause
idle electronic loss assumed zero, nuclear damping/dephasing
continue. Initial spin state |00...0> unless normalized state supplied.

Reference trajectory is the ideal unitary under the nominal
H_eff for the same simulated evolution time. Report per-ion Z,
mean X and Z magnetization, XX correlations, mean connected XX,
reference energy, purity, half-register von Neumann entropy
(not an entanglement monotone for mixed states), target conditional
state fidelity, logical survival and unconditional target overlap.
Simulated Hamiltonian time and physical wall time tracked separately.

## EPC interrupted analogue computation

Compare continuous ideal, inherited noisy, ideal zero-time handoff,
same-time stationary drive pause, EPC reserved handoff and EPC
receiving geometry mismatch. At each of two handoffs switch off
simulated Hamiltonian, idle for 10 ms (only for pause/physical cases),
then preserve the spin state using independent local teleportation
Pauli channels derived from EXP-026 aged resource weights and
true/false herald prior (false valid output depolarized).
Register survival factor = [(true_given_herald + false_given_herald *
false_resource_output_fraction)*(1-postcommit_erasure)]^N.
This is CONDITIONAL ON all heralded resources already reserved; no
bank arrival/wait/timeout or reset/routing time, not the integrated
finite bank workload of EXP-040. Scheduling overhead and ion
transfer costs must be added for architecture claims. Default age
zero includes inherited resource hold. Age parameter is sensitivity
even if old resource would be discarded in a real bank.
No actual motional or spin-motion state transported; sudden switch
and reinitialization implicitly ideal in reduced spin model. Handoff
requires maintaining Hamiltonian couplings, fields, phase and
simulated clock, which is separate from moving spin amplitudes.
Geometry drift case applies -5% J and +0.2 Hz field on receiving sites,
not cumulatively or from a solved new trap. Physical motion/routing,
lossy transfer and finite bank integration need further engineering.

## Independent quantized oscillator check

Two-ion COM mode only, with full spin+oscillator Hamiltonian including
noncommuting transverse field, exact dense diagonalization in 10
and 14 Fock cutoffs, initial thermal oscillator mixture and spin
ground product. Compare spin reduced state with eliminated COM
Hamiltonian target over 0.04 seconds, compute mean occupation, top
Fock population and omitted thermal tail. Coherent check only:
does not validate six-ion multimode noise, spin-motion correlations
through handoffs or the high-heating proxy. Convergence with cutoff
is necessary but not evidence for eliminated-model validity everywhere.
Full-mode omitted scalar identity shift in spin Hamiltonian changes
only global phase.

## Default result

Four-ion nominal J01/(2 pi) ~ -0.386397 Hz. Ideal quench endpoint
Mz ~0.911620, fidelity 1; ideal handoffs preserve entire spin state
to numerical precision. Inherited physical sensitivity: endpoint
conditional overlap ~0.990960 but survival only ~0.00352456 after
0.12 s; unconditional target overlap ~0.00349270. The 10 ms pauses
increase wall time from 0.12 to 0.14 s. EPC reserved handoff gives
conditional overlap ~0.964866 and unconditional ~0.00332500.
The loss estimates remain theoretical and assumed, not measured.
Two-ion finite COM check minimum spin overlap ~0.983052, final
~0.998913; 10 vs 14 Fock levels agree closely. The high-heating and
near-mode cases violate indicator thresholds; do not claim their
quantitative fidelity is trustworthy.

EXP-042 follows with quantum annealing: time-dependent Ising schedule,
ground-state probabilities, gaps and EPC interruption. EXP-050 is
the simulator release target, not hardware demonstration.
