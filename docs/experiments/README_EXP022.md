# EXP-022 — Two-ion nuclear-qubit entanglement

> **Archive note** · Use the [current installation guide](../../README.md#quick-start) for this combined repository. The original add-on commands and verification counts below are historical.

## Scope

Investigate an effective Mølmer–Sørensen (MS) interaction between two
229Th3+ nuclear qubits in a common harmonic ion trap. EXP-021
established the single-ion effective carrier/sideband model; this
experiment extends it to a state-dependent force and collective
motion. It is a theoretical feasibility and sensitivity simulation,
not a demonstrated nuclear entangling gate, actual optical calibration,
or proof of fault tolerance. No earlier files are overwritten.
Requires the existing EXP-013 through EXP-021, NumPy, SciPy and pytest.

## Collective modes and drive

Two equal ions in an ideal harmonic axial trap, linearized Coulomb
interaction: center-of-mass (COM) frequency f_z and stretch frequency
sqrt(3)*f_z, with normalized participation (1,1)/sqrt(2) and
(1,-1)/sqrt(2). Default f_z=1 MHz. EXP-021 two-absorbed-photon
geometry and mass determine eta per ion, including mode participation.
The selected mode is COM by default. A stretch example compensates
the opposite sign of the second ion's force via a nominal optical
phase pi shift. phase1 and phase2 fields are errors relative to
that selected-mode convention. A common force sign is irrelevant.
Actual optical polarizations, hyperfine paths, intermediate-level
dynamics and Stark shifts are not resolved here.

Assume each effective bichromatic tone has the inherited carrier
Rabi frequency 125 Hz (4 ms bare pi time). This is a benchmark
assumption, not a measured achievable two-tone nuclear Rabi rate.
In the Lamb-Dicke and sideband rotating-wave approximation the
Hamiltonian H/hbar = delta*a†a + S*(a+a†),
S = g1 X_phi1 + g2 X_phi2, with X_phi=cos(phi)X+sin(phi)Y,
g_i=eta_i*Omega/2 in rad/s (sign compensated as above).
The nominal delta=4*g for equal drives, with gate time 2*pi/delta.
Actual detuning adds the specified frequency-error Hz times 2*pi;
the duration remains nominal unless duration_scale is changed.
Amplitude, phase, duration and detuning errors do not recalibrate
the reference gate.

At time t the displacement per force eigenvalue and geometric
phase per squared force eigenvalue are
 A=(exp(-i delta t)-1)/delta,
 B=(delta t-sin(delta t))/delta².
The resulting spin propagator at a closed loop is exp(i B S²).
With equal forces and nominal duration, the XX phase is +pi/4,
and the intended gate is U=exp(+i pi XX/4). For gg input this
produces (gg+i mm)/sqrt(2). Apply a local -pi/2 phase on one m
state to convert to Phi+. This is a frame-equivalent Bell target;
the phase-correction pulse is not separately physically simulated.

Only one selected axial mode is dynamically evolved. A far-detuned
spectator estimate reports the off-resonant displacement and phase
of the other mode under the same approximate drive and phase
convention. It does not enter any fidelity or closure metric.
No radial modes, micromotion, other ions, real addressing crosstalk,
or multimode coherent interactions are included. Those are required
later. The Lamb-Dicke rms indicator is reported; large values or
hot modes invalidate the lowest-order Hamiltonian even though the
mathematical ideal loop is temperature-independent.

## Analytic Gaussian channel

For force eigenvalues s_i, thermal initial motion with mean nbar,
and balanced heating r (D[a] and D[a†] with equal rates r, so
d<n>/dt=r away from cutoff), the reduced spin channel in the
force eigenbasis multiplies rho_ij by

 exp(i B(s_i²-s_j²)
     - (s_i-s_j)² [(nbar+1/2)|A|² + r J]),

 J = 2*(t - sin(delta t)/delta)/delta².

At zero detuning the limits are A=-i*t, B=0, J=t³/3.
Small-argument series avoid cancellation. The diffusion factor
is independently checked against a finite-Fock Lindblad simulation.
Initial motion is assumed thermal and independent of the spin.
For a closed force loop and no diffusion the spin evolution is
independent of thermal occupation within this approximate model.
Heating can still produce errors despite zero deterministic residual
displacement. A Gaussian phase-space mean occupation is reported for
gg input; it is not a general arbitrary-input motion observable.

## Loss and additional noise

Equal irreversible first-event electronic loss from each ion,
state independent at 1/0.6 s^-1 inherited sensitivity scale.
Scattering is an effective sink, not microscopic branching.
EXP-021 used 5.05/s per effective drive based on a 2% event
benchmark in 4 ms; here nominal 10.10/s per ion assumes two
independent equal-tone contributions for illustration.
Also report electronic-only, single-tone proxy and loss-free
limits. Real scattering, possible re-excitation/return, recoil,
intensity requirements and frequency dependence must be computed
in future microscopic models. A failed operation is counted once
as outside the two-qubit computational space, not automatically
heralded. No physical ion-loss claim. Survival S=exp[-2
(gamma_e+gamma_sc)t]. Conditional active results multiply by S
for unconditional target overlap. This is exactly the uniform
absorbing-erasure model, not a complete leakage/recovery model.

The analytic Gaussian average gate fidelity does NOT include
nuclear relaxation or internal Markov dephasing. An independent
finite-Fock sparse Lindblad solver evolves the full active
two-qubit + oscillator density matrix for the gg input with
D[a],D[a†], separate m->g nuclear decay and independent Z
dephasing channels. It multiplies conditional state results by
the same external uniform erasure weight. This numerical Bell
check includes the 1400 s nuclear half-life reference and a
1/s pure dephasing sensitivity case; no numerical process-average
fidelity for those noncommuting channels is claimed. All noise
rates and heating rates 1,10,100 quanta/s are sensitivity
parameters, not measured 229Th3+ trap parameters.

## Metrics

- Bell overlap with the specified +i Bell target, conditional
  active and unconditional (loss counts as failure).
- Conditional concurrence and negativity, coherence and population.
- Entanglement fidelity of the Gaussian spin map relative to
  the ideal gate, calculated from its diagonal Kraus form.
- State-average gate fidelity for dimension 4:
  Favg=(4 Fe+1)/5 for the conditional TP map, and multiply by S
  for the unconditional overlap. Verified against matrix-unit
  process overlap independent of the diagonal Kraus calculation.
- Deterministic force-loop residual displacement and geometric phase.
- Numerical spin-motion product distance (trace distance to
  product of actual spin/motion marginals), not a direct measure
  of spin-motion quantum entanglement. Closed loop in loss-free,
  diffusion-free ideal dynamics gives approximately zero.
- Cutoff diagnostics and thermal omitted tail; finite simulation
  cutoff checks for heating 100/s. The strongest heating case
  uses a cutoff convergence check, not an exact finite value.
- Attempt rate upper bound 1/t and surviving-attempt rate upper
  bound S/t, excluding preparation, correction, recooling and
  readout overhead. These are not experimentally delivered
  entangled-pair rates and survival is not guaranteed heralded.

Scenarios: ideal, hot thermal limit, nominal two-tone sink,
electronic-only, single-tone proxy, heating sweep, imbalance,
laser phase, detuning, duration error, counter geometry and
stretch. Physical parameters and nominal drive strength are
untested, so not a performance prediction. Conditional fidelity
can be very high while unconditional gate success is poor.

## Run in existing project root (Windows PowerShell)

    ..\.venv\Scripts\python.exe -m pytest tests\test_exp022_entanglement.py -v
    ..\.venv\Scripts\python.exe -m th229_qccd.exp022_entanglement
    ..\.venv\Scripts\python.exe -m pytest -q

Or .\run_exp022.ps1 for focused tests and simulation.

Outputs in results/EXP-022:
- entanglement_summary.json
- ms_gate_sweep.csv
- ms_bell_traces.csv
- ms_cutoff_checks.csv

Use --output-dir for another destination. Matching files in that
directory are overwritten. 67 focused tests, expected full
Windows suite 744 (677 + 67). Local integration covers EXP-013
through EXP-022. Tests cover collective normalization, calibrated
geometric phase, Bell phase and entanglement, temperature limit,
independent erasure, Gaussian CP, process overlap, numerical
Lindblad comparison, density-matrix positivity, motion closure,
noncommuting noise and cutoff convergence.

References:
A. Sørensen and K. Mølmer, Entanglement and quantum computation
with ions in thermal motion, Phys. Rev. A 62, 022311 (2000),
https://doi.org/10.1103/PhysRevA.62.022311.
D. Leibfried et al., Quantum dynamics of single trapped ions,
Rev. Mod. Phys. 75, 281 (2003),
https://doi.org/10.1103/RevModPhys.75.281.
The generic force-gate model is established; its proposed
nuclear electron-bridge implementation is not yet validated.

## Open roadmap

Extend two-ion results with physical coupling/laser requirements,
multimode and radial effects, optical scattering and recoil,
pulse shaping, motion closure, crosstalk, two-qubit RB and
reference-ion comparison. EXP-023 investigates the nuclear-photonic
interface, with cavity modeling and heralded handoffs to follow.
Keep all QCCD transport, recooling, storage, reset, measurement,
error correction and architecture-scale validation requirements.
EPC rolling inter-ion handoffs, adaptive scheduling, and separate
gate-based, annealing, analog and networking research branches
remain required. No fixed last experiment number.
