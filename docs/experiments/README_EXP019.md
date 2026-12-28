# EXP-019 — Coherent nuclear-qubit storage and retrieval

> **Archive note** · Use the [current installation guide](../../README.md#quick-start) for this combined repository. The original add-on commands and verification counts below are historical.

## Research question

Can an arbitrary nuclear superposition in the 7S control manifold
be coherently mapped into a candidate electronic storage manifold,
held there, then retrieved for computation without destroying the
relative nuclear phase? This extends the 229Th3+ QCCD project,
not a nuclear clock or a solid-state system.

EXP-018 showed that echo cannot reverse electronic loss. In EXP-019
we test a proposed way to avoid holding information in the metastable
7S control manifold during idle time. The result is a mathematical
feasibility/sensitivity model, not a verified hardware transfer.

## Physical anchor and unresolved implementation

The 5F5/2 electronic ground manifold is a candidate storage space.
Physical mapping between selected nuclear-ground/isomer hyperfine
states in 7S1/2 and 5F5/2 could investigate coherent optical
paths through 6D3/2, but the actual selection rules, addressing,
intermediate scattering and relative optical phases for both nuclear
branches must be established. We do not specify laser frequencies,
intensities, actual transfer matrix elements or a physical STIRAP
pulse prescription here.

Radnaev, Campbell and Kuzmich, Phys. Rev. A 86, 060501(R) (2012),
https://doi.org/10.1103/PhysRevA.86.060501, experimentally addressed
the 717 nm 6D3/2–7S1/2 E2 transition and found a 0.60(7) s lifetime
for the 7S electronic level in 232Th3+. We carry the 0.6 s scale
into the 229Th3+ model as an approximation; it is not a direct
measurement of isomeric control-state coherence. This source does
not demonstrate coherent transfer of the proposed nuclear qubit.

Yu, Li and She, Chinese Physics B 35, 023701 (2026),
https://doi.org/10.1088/1674-1056/ae0016, provides theoretical
electron-bridge transition information used in earlier experiments,
not a validated storage/retrieval operation.

## Model

States: Cg,Cm,Sg,Sm,L. C is the effective 7S control manifold,
S the proposed 5F storage manifold, g and m the nuclear ground
and isomer, L outside the modeled subspace. Specific storage
hyperfine sublevels are not assigned in this reduced model.
Logical control code is (Cg,Cm); logical storage code is (Sg,Sm).
The target write map takes alpha Cg + beta Cm to alpha Sg + beta Sm
up to one common phase. Retrieval must reverse the map, not merely
repopulate C.

The Hamiltonian H/hbar (rad/s) has independent coherent Cg <-> Sg
and Cm <-> Sm couplings. Nominal effective Omega=pi/(1 ms).
This duration is a hypothetical parameter; both couplings are
assumed independently addressable. Per-leg amplitudes and residual
detunings can differ. The m leg phase is relative to the g leg.
Forward drive elements H[S,C]=Omega*amplitude*exp(i phase)/2.
Reverse changes the sign of the coherent drive but retains residual
detunings. Identical phases cancel in the matched ideal roundtrip.
An optional phase correction applies exp(i angle) to both m states;
it assumes perfect knowledge and frame control, not a demonstrated
hardware capability.

Unconditional Lindblad channels:
- control g/m to L at 1/0.6 s^-1 (7S electronic loss proxy);
- storage g/m to L at default zero, varied in sensitivity cases;
- nuclear decay m -> g separately in C and S at ln(2)/1400 s^-1;
- independent nuclear pure dephasing within C and S;
- additional transfer loss to L representing unresolved scattering.

L is absorbing and need not denote a physically lost ion.
In particular spontaneous electronic decay into other states is
not treated as coherent recovery into the selected storage code.
Nuclear decay is a simplified branch model.

Which-path visibility v in [0,1] parameterizes environmental
distinguishability of the two nuclear alternatives at each transfer.
Its CPTP map is the mixture of identity and nuclear Z with
probabilities (1+v)/2 and (1-v)/2. This suppresses off-diagonal
nuclear coherence while leaving populations unchanged. This is
an effective overlap proxy, not a calculation of emitted photon
spectra, motional recoil, or a physical erasure detector.
Forward and backward visibility events treated as independent.

During idle, independent Gaussian frequency-noise components from
EXP-018 are integrated exactly; one common differential nuclear
phase acts on m in both electronic manifolds. These noise components
are examples, not measured storage noise. For repeated cycles the
averaged channel is raised to a power: deterministic errors persist,
random phase draws are independent cycle-to-cycle. Correlations
across cycles, motion, cooling, pulse noise and environmental
memory are deferred. No actual ion shuttling is modeled.

All channels are 25x25 superoperators in column-stacked convention.
SciPy matrix exponentials propagate the full five-state density
matrix, including population remaining in the wrong manifold.
The code does not reset or postselect between cycles.

## Metrics and scenarios

Six Pauli states provide the exact qubit state-average fidelity,
including leakage in the denominator. We also calculate
entanglement fidelity with a reference qubit directly using matrix
units. The relation F_avg=(2 F_e + S_avg)/3 holds when target
projection can lose trace. Reported conditional fidelity is total
ideal-target overlap divided by total target survival, NOT a
hardware heralded fidelity. Wrong-manifold population and outside
population are separate, and reported plus-state coherence is
2*|rho_target_g,target_m| without renormalization.

Cases: ideal; nominal; 5% unequal drive amplitude; 100 Hz leg
detuning; matched and mismatched relative phase; calibrated phase
correction; visibility .99 and zero; extra loss; OU and static
storage phase noise; storage dephasing and loss; deterministic
storage phase drift. All rates, visibility and detuning errors not
anchored above are illustrative sensitivity inputs.

Compare storage/retrieval with direct idle in the control code
for the same elapsed time (storage duration plus two transfer pulse
durations), and repeat storage/retrieval 1 to 100 cycles without
reset. Nominal storage assumes no electronic loss or dephasing in S,
not a measured property. Nuclear T1 still limits fidelity, and any
real storage noise or imperfect transfer can erase the advantage.
A long modeled lifetime is not evidence of experimental feasibility.

## Run (Windows PowerShell, existing project root)

    ..\.venv\Scripts\python.exe -m pytest tests\test_exp019_storage.py -v
    ..\.venv\Scripts\python.exe -m th229_qccd.exp019_storage
    ..\.venv\Scripts\python.exe -m pytest -q

Or run .\run_exp019.ps1 for focused tests and simulation.
Requires corrected EXP-013 through EXP-018, NumPy, SciPy and pytest.
No earlier modules, README or output directories are replaced.

Outputs in results/EXP-019:
- storage_summary.json
- storage_sweep.csv
- repeated_storage.csv

Use --output-dir to choose another directory. Matching output files
are overwritten only in that directory.

65 focused tests; expected Windows full suite: 530 (465 + 65).
Local integration covers EXP-013 through EXP-019.
Tests independently verify Rabi transfer, phase cancellation,
visibility, nuclear relaxation, exact ideal channels, CPTP/Choi
validity, leakage-inclusive fidelity, repeated errors and outputs.

## Next research

EXP-020: single-qubit randomized benchmarking (including leakage).
Future work remains open-ended: physical storage mapping and
hyperfine path validation, measurement backaction, coherent
motional sidebands, two-ion coupling, crosstalk, QCCD transport,
coherence-preserving recooling, scheduling and error correction.
