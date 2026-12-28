# EXP-021 — Coherent motional sideband dynamics

> **Archive note** · Use the [current installation guide](../../README.md#quick-start) for this combined repository. The original add-on commands and verification counts below are historical.

## Scope

Connect the effective 229Th3+ nuclear electron-bridge qubit to one
quantized trapped-ion motional mode. EXP-006–008 established motion,
cooling and geometry; this experiment extends those results to
coherent carrier, red and blue sideband transitions, heating during
pulses and internal-state/motion entanglement. This is not yet a
two-nuclear-qubit gate or an operational QCCD.

Requires corrected EXP-013 through EXP-020, NumPy, SciPy and pytest.
No earlier source files, READMEs or output directories are replaced.
No additional packages required.

## Physics and numerical conventions

- Ion mass approximation 3.803135075e-25 kg (EXP-006).
- Default secular mode frequency 1 MHz.
- Two absorbed photons with nominal EXP-008 wavelengths 269.660 nm
  and 329.910 nm, used solely to calculate geometry. They are
  rounded reference wavelengths, not experimentally calibrated
  optical resonances or exact settings from EXP-010.
- k_eff = |k1+k2| for the two wavevectors; beam angle 0 to 180
  degrees. Project along the motional axis via cos(mode_angle).
- x_zpf=sqrt(hbar/(2 m omega_t)); eta=k_projected*x_zpf.
- The effective nuclear drive is assumed to have Omega=pi/(4 ms),
  cyclic Rabi frequency 125 Hz, inherited from EXP-009/013.
  This is a benchmark estimate, not a measured electron-bridge
  coupling. The 7P level is eliminated, the two-photon resonance is
  assumed calibrated, and differential AC Stark shifts and the
  full polarization/hyperfine structure are not included.

The coherent Hamiltonian divided by hbar:
H = omega_t a†a - delta |m><m| +
    (Omega/2)|m><g| exp(i eta (a+a†)) + Hermitian conjugate.
Here delta is angular detuning from the carrier, but API detunings
are expressed in ordinary Hz and internally multiplied by 2 pi.
The exact oscillator matrix element is
D[m,n]=exp(-eta²/2) sqrt(min(m,n)!/max(m,n)!)
       (i eta)^|m-n| L_min^(|m-n|)(eta²).
The Fock-space matrix elements are analytical infinite-oscillator
elements restricted to the chosen cutoff, not an exponential of a
truncated ladder operator.

The resolved-sideband approximation retains m=n+s with s=0,-1,+1
for carrier, red, blue. Effective cyclic Rabi frequency is
|D[n+s,n]|/(2*pi_time_s). The pi pulse duration is 1/(2 f_R).
The red sideband is dark for initial n=0. For finite n it removes
one phonon; the blue adds one. For small eta the first-order
couplings scale as eta*sqrt(n) or eta*sqrt(n+1); carrier changes
with occupation via the Laguerre matrix element.

Thermal distribution p_n=(1-q)q^n, q=nbar/(1+nbar); finite cutoff
normalization and omitted probability are reported. Analytic thermal
Rabi curves include transitions out of the last represented initial
Fock state; full finite numerical Hamiltonians do not. Red/blue
excitation at identical weak pulses gives a thermometry ratio
approximately q (finite cutoff tail is explicitly tracked).
The main excitation comparisons use n=0 carrier/blue and n=1 red
calibrated pi durations, not one common pi duration across sidebands.

The full coherent Hamiltonian is solved by Hermitian diagonalization
with all retained sidebands; spectral sweeps around carrier and first
sidebands compare to resolved analytic results (closed system only).
Open dynamics use a sparse Lindblad generator in the selected
resolved-sideband rotating frame. This avoids stepping over MHz
oscillations in the dissipative model. The full coherent check tests
the rotating-wave approximation at the chosen drive/trap scale,
not the electron-bridge elimination itself.

## Open-system assumptions

Basis: (g,m,L) tensor a truncated oscillator; L is an absorbing
outside reservoir, not necessarily loss of a physical ion.
- Electronic loss from g/m at 1/0.6 s^-1 (inherited EXP-014
  sensitivity limit, not measured nuclear coherence).
- Effective drive-active scattering loss 5.05/s, deliberately
  conservative sink proxy derived from a 2% event probability in
  4 ms (-ln(.98)/.004). All such events are treated as unresolved
  leakage; actual branching and motional recoil need dedicated
  microscopic treatment. It is NOT a prediction of scattering
  versus sideband detuning or laser intensity. It is not added
  to the previous full 7P decay generator; this is a replacement
  reduced model. Disabled when drive=False.
- Nuclear relaxation 1/T1 inherited from EXP-018 (branch m->g).
- Optional pure dephasing.
- Heating modeled by equal Lindblad coefficients sqrt(r) a and
  sqrt(r) a† on the active states. This yields d<n>/dt=r for an
  unbounded oscillator with no other dynamics. Values 0,10,100
  quanta/s are assumed rates; no microscopic electric-field spectrum,
  nonthermal noise or measured heating data. Near cutoff the
  model departs from ideal heating; monitor top-level population
  and convergence (16,24,32,48 for the highest-heating case).

Loss keeps a bookkeeping phonon index but no longer heats or
participates in coherent dynamics. Main excitation probability
P_m is unconditional; it is NOT a universal gate fidelity.
Mean motional occupation is conditional on active population,
not a heralded experimental result. Half-blue-pulse spin-motion
negativity is calculated in the normalized active block;
negativity 1/2 in the ideal |g,0> and |m,1> superposition shows
entanglement between one nucleus and its motion. It is not
entanglement between two ions. Conditional metrics must be
interpreted with the active survival probability.

## Run (PowerShell project root)

    ..\.venv\Scripts\python.exe -m pytest tests\test_exp021_sidebands.py -v
    ..\.venv\Scripts\python.exe -m th229_qccd.exp021_sidebands
    ..\.venv\Scripts\python.exe -m pytest -q

Or .\run_exp021.ps1 for focused tests and simulation.
Outputs in results/EXP-021:
- sideband_summary.json
- sideband_traces.csv
- sideband_spectrum.csv
- sideband_couplings.csv

Use --output-dir for an alternative destination. Matching files in
that destination are overwritten.

81 focused tests. Expected Windows full suite: 677 (596 + 81).
Local integration covers EXP-013 through EXP-021. Tests check
independent oscillator matrix exponentials, exact Rabi dynamics,
geometry, thermal weights and asymmetry, coherent full-Hamiltonian
versus resolved limits, cooling dependence, heating, Lindblad
positivity/trace, cutoff convergence, spin-motion entanglement and
file outputs.

Reference: D. Leibfried, R. Blatt, C. Monroe, D. Wineland,
Quantum dynamics of single trapped ions, Rev. Mod. Phys. 75, 281
(2003), https://doi.org/10.1103/RevModPhys.75.281.
The general sideband formalism is established; its proposed
application to our nuclear electron-bridge drive is a model.

## Roadmap retained

EXP-022 should investigate two-ion collective modes, a state-dependent
force, Mølmer–Sørensen entangling gates and Bell-state fidelity.
Physical feasibility of the nuclear coupling, photon recoil,
multi-mode effects, heating spectra, realistic control strength and
spectroscopy remain open. Subsequent experiments continue QCCD
transport/splitting/merging/junctions, storage and coherence-preserving
recooling, reset/readout backaction, multi-ion benchmarking, and
scalability/error correction. EPC V3.0 rolling coherent inter-ion
handoff, heralded photon interfaces, adaptive scheduling and resource
accounting remain required. Gate-based, annealing and analog
implementations will be evaluated separately; networking with
local migration of existing entanglement and EQCP/EQP/EQCMP remains
a separate research branch. No fixed last experiment number.
