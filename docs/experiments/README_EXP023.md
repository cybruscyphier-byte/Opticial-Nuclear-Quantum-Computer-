# EXP-023 — Nuclear-photonic interface Hamiltonian

> **Archive note** · Use the [current installation guide](../../README.md#quick-start) for this combined repository. The original add-on commands and verification counts below are historical.

## Scope and architecture

Investigate the emitting half of the EPC proposed rolling coherent
state handoff for 229Th3+ nuclear qubits. A general atom-photon
interface concept is established in cavity QED, but its realization
for the selected thorium nuclear qubit is unverified. This experiment
does not model receiver absorption, precommit heralding or a completed
inter-ion transfer. Those are required next. No prior files replaced.
Requires the existing EXP-013 through EXP-022, NumPy, SciPy and pytest.

## Target and physical assumptions

For ideal emission the target is

 (alpha |g> + beta |m>) |vac> -> |A> (alpha |1_0> + beta |1_1>).

The logical photonic rails are orthogonal single-photon modes
(e.g. polarization or separate paths), both with one photon.
A common final ion |A> must be reached coherently by both branches;
otherwise residual ion information destroys rail coherence. The
source does NOT retain an independent copy of the nuclear qubit.
No "half photon" assumption. The model does not establish a specific
hyperfine/selection-rule path to |A>. In particular, reaching the
same final nuclear state from the ground/isomer branches requires
appropriate nuclear-changing coupling and energy/phase matching.
This is a necessary unverified resource, not automatic electronic
pumping. No definite wavelength (red, infrared or VUV) or coherent
frequency-conversion efficiency is claimed.

Each branch j has an effective source state S_j, auxiliary E_j, and
one intracavity photon C_j with the candidate final ion state.
In branch rotating frames H_j/hbar is a 3x3 Hermitian chain:
- H[E,S]=Omega_j exp(i phi_j)/2
- H[C,E]=g_j
- H[E,E]=Delta_e,j; H[C,C]=delta_c,j
where Omega and g are angular couplings and detunings are angular
frequencies. API drive, cavity g and detuning inputs use ordinary Hz.
Numerical defaults:
- Omega/(2*pi)=125 Hz, inherited 4 ms pi-pulse benchmark as an
  illustrative effective source-auxiliary coupling. This is not a
  derivation of the nuclear-photon matrix element.
- g/(2*pi)=1 kHz assumed ion-cavity coupling.
- Gamma_e=1000/s (hypothetical effective auxiliary lifetime 1 ms).
- Gamma_S=1/0.6 s^-1, inherited electronic source loss scale.
- kappa_ext/(2*pi)=3600 Hz; kappa_int/(2*pi)=400 Hz;
  kappa rates are energy/population decay rates, not field-amplitude
  rates. Cavity field amplitude decays at kappa/2.
- default output collection 1; sensitivity 0.5.
- rectangular drive and finite 40 ms emission window. Auxiliary
  and cavity rates are not measured parameters of Th3+.
- A 1 ns auxiliary lifetime stress scenario uses Gamma_e=1e9/s
  with all couplings held fixed. It is NOT a calculated physical
  7P electron-bridge pathway; coherent far-detuned Raman or
  STIRAP engineering may change the effective dynamics.

Drive always acts within a single-excitation branch and ceases to
interact after emission to the candidate final ion. No repumping,
multiple photons, residual nuclear relaxation, recoil, motional
dephasing, laser phase diffusion, extra loss after emission, or
cavity polarization cross-coupling modeled. Those require a
microscopic extension. An illustrative cooperativity is
4g²/(kappa Gamma_e) in the stated rate convention; not a direct
mapping probability.

## Open-system wavepacket calculation

No-jump amplitude evolution M=-i H/hbar-D/2 where D contains
source loss, auxiliary loss, total cavity loss. External output
amplitude f_j(t)=sqrt(kappa_ext,j * collection_j) c_j(t)
exp(-i 2*pi*nu_offset,j*t). Offsets are residual carrier-frequency
differences after factoring out logical rail labels in a common
temporal reference; do not double-count the cavity detuning.
The branch Hamiltonian is written in its own reference; if already
using a common carrier frame choose both offsets equal to zero.

Desired output probability p_j=integral |f_j|² dt over the window.
Internal cavity loss, source loss, auxiliary loss and any residual
excitation are failures. An uncollected external photon is also a
failure. First-event branch flux and residual population sum to one.
The mode overlap c_raw=integral f_0 f_1* dt is evaluated by exact
augmented linear matrix exponentials for cross density v0 v1†,
with relative carrier phase included. Branch fluxes are likewise
integrated with exact augmented exponentials, not numerical
quadrature of the sampled wavepacket. This avoids resolving the
1 ns lifetime in an explicit time-step ODE. The waveform CSV is a
sampled representation and may miss very fast transients, but the
reported integrated probabilities do not use those samples.

The success Gram matrix G has diagonals p0,p1 and off-diagonal
c = mu * c_raw * exp(-i phi_correction). Here mu in [0,1] is real
overlap of residual ion/environment states, assumed time-independent;
it represents unobserved which-path information. A deterministic
rail phase update can correct a known global relative phase but
cannot restore distinct temporal envelopes or erase environmental
records. The success block is rho elementwise multiplied by G.
The non-success block has state-independent flag label |failure>
with probability 1 - Tr(success block); actual surviving source
post-failure state is not modeled. This mathematical flag is NOT
a proven nondestructive herald, reversal, or retry authorization.

Success preserves an arbitrary unknown nuclear state including
reference entanglement only if the two probabilities match and
the normalized unresolved mode and ion overlap is unity (up to
a known correctable phase). High emission probability alone is
insufficient. The reference qubit is not acted upon; the
calculated CPTP channel maps a 2D input to a 3D output
(rail0, rail1, failure). Its reference+output Choi state is
normalized with a maximally entangled reference.

For mean success s=(p0+p1)/2 the unconditional entanglement
fidelity Fe=(p0+p1+2 Re(c))/4; average Haar fidelity
Favg=(2 Fe+s)/3 (failure counts as zero target overlap).
Conditional reference Bell fidelity Fe/s and survival-weighted
conditional Favg/s are reported only when s>1e-12. The latter is
a ratio of averages, not an equal-weight average of individually
renormalized input states. Reference negativity including failure
is |c|/2; conditional negativity is |c|/(2s). Loss of coherence
from distinguishable final ion states gives zero reference
negativity even if photons are emitted. With unequal p0,p1 the
success event filters unknown amplitudes, even for identical
normalized wavepacket shape. Rate upper bounds 1/T and s/T
exclude reset, preparation, filtering latency, heralding,
absorption and control overhead. They do not represent delivered
entangled pairs or completed handoffs.

## Cases and outputs

Matched loss-free and nominal emitter; ns auxiliary stress; drive
and cavity coupling imbalance; auxiliary/cavity detuning; phase
mismatch/correction; output frequency offsets; partial or zero
final-ion overlap; balanced/unbalanced collection losses.
Sweep window from 1 to 160 ms to compare emission probability
against optimistic photon production rate. None of the default
values is a hardware specification.

Run in PowerShell project root:

    ..\.venv\Scripts\python.exe -m pytest tests\test_exp023_photonic.py -v
    ..\.venv\Scripts\python.exe -m th229_qccd.exp023_photonic

Or use .\run_exp023.ps1 for both. The user's current workflow
does not require a full-suite confirmation after each add-on.
70 focused tests passed locally. Cumulative expected total
814 tests (based on 677 confirmed through EXP-021, 67 EXP-022
focused tests, and 70 EXP-023 tests). Local integration covers
EXP-013 through EXP-023. Tests check Hamiltonian, conservation,
independent amplitude/flux quadrature, exact overlap, density
positivity, arbitrary input fidelity, reference entanglement,
phase correction, frequency mismatch, loss and output generation.

Outputs in results/EXP-023:
- photonic_summary.json
- photonic_sweep.csv
- photon_wavepackets.csv
- emission_duration_sweep.csv

Use --output-dir for another output path. Matching filenames
within that directory are overwritten.

## References and next research

- Cirac, Zoller, Kimble and Mabuchi, Phys. Rev. Lett. 78, 3221
  (1997), https://doi.org/10.1103/PhysRevLett.78.3221.
- Wilk, Webster, Kuhn and Rempe, Science 317, 488-490 (2007),
  https://doi.org/10.1126/science.1143835.
Generic cavity quantum interfaces are established research; the
physical nuclear implementation and the EPC architecture still
require independent investigation and cannot claim demonstrated
performance based on these models.

EXP-024: cavity emission and receiver absorption with temporally
matched controls and finite propagation/collection losses.
EXP-025: precommit heralded resource preparation and local
teleportation, Pauli-frame correction and failure classification.
Subsequent work: adaptive handoff scheduling, many-qubit
handoff preservation and QCCD transport/recooling, physical
readout/reset, multimode/crosstalk/two-qubit benchmarking,
error correction and scalability. Gate-based, annealing and
analog computing each need separate validation. EPC network
entanglement migration, resource bank, EQCP/EQP/EQCMP and
resource replenishment are separate research requirements.
No fixed final experiment number.
