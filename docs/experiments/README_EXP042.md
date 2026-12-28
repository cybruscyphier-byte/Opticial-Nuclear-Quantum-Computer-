# EXP-042 — Quantum annealing on 229Th3+ nuclear-qubit QCCD/EPC

> **Archive note** · Use the [current installation guide](../../README.md#quick-start) for this combined repository. The original add-on commands and verification counts below are historical.

Dedicated time-dependent transverse-field Ising optimization.
Unlike EXP-041's fixed-Hamiltonian quench, this experiment starts
from the ground state of a transverse driver and ramps into a
classical Ising cost. Includes exact classical enumeration, sampled
spectral gaps, linear/cosine/gap-adapted schedules, open-system
loss and EPC handoffs. This is a small-system theoretical simulator,
not a demonstration of useful quantum speedup or hardware annealing.

## PowerShell run from existing project root

```powershell
Expand-Archive -LiteralPath "$HOME\Downloads\EXP-042-add-on.zip" -DestinationPath . -Force
..\.venv\Scripts\python.exe -m pytest tests/test_exp042_annealing.py -v
..\.venv\Scripts\python.exe -m th229_qccd.exp042_annealing
```

Alternatively run run_exp042.ps1. No new dependencies or replaced
previous files. Requires EXP-041 and its dependencies including
EXP-021/022/025/026/038. Results directory results/EXP-042 can
be overridden by --output-dir. JSON contains configurations,
full objective enumeration, mode coupling, spectral and state
traces, final distributions and convergence checks. CSVs include
case summary, time traces and gap traces.

## Hamiltonian and objective

Inherit 229Th3+ mass 3.803135075e-25 kg and charge +3e, nuclear
ground/isomer computational encoding, 1 MHz trap, 4 ms effective
bridge pi drive anchor, and EXP-041 axial harmonic Coulomb modes.
Spin-spin couplings J_ij from the inherited effective virtual force
formula -2 sum_m g_im g_jm/delta_m in rad/s. Default detuning +200 Hz
above COM produces predominantly ferromagnetic native couplings.
Also check -200 Hz detuning (predominantly antiferromagnetic).
No arbitrary externally imported ion-specific interaction strength.
Actual bichromatic drive, local fields, radial confinement stability,
optical amplitudes, Stark shifts and ability to dynamically program
these couplings are not established.

Anneal in native X basis:
H(s)/hbar = (1-s) H_D + s H_P,
H_D = -pi f_D sum_i Z_i,
H_P = sum_i<j J_ij X_i X_j + 2*pi sum_i h_i X_i.
Here H_D and H_P denote angular Hamiltonians (rad/s); driver
splitting f_D=4 Hz, example local X-bias coefficients h_i in Hz
=(.30,-.20,.10,-.35). Initial |0000> nuclear computational state
is exact driver ground. At endpoint cost is diagonal in X basis,
so measurement requires ideal X-basis readout (local Hadamard +
computational readout assumed ideal and no time/error cost included).
Bit 0 denotes +X and bit 1 denotes -X, not direct bare nuclear
population. Enumerate all 2^N X-basis strings and their energy using
native J and chosen bias. The default optimum is 0000 in this
basis, unique; zero-bias ferromagnetic diagnostic has 2 optimal
strings, both counted as success. This is a native Ising optimization
example, not arbitrary fully programmable QUBO or benchmark advantage.

## Annealing schedules and gaps

Normalized active evolution time u=t/T; s_linear=u,
s_cosine=(1-cos(pi*u))/2. Gap-adapted schedule samples eigenvalue
gap at 201 evenly spaced s, integrates du/ds proportional to
1/max(gap,0.05 Hz)^2 by trapezoidal rule, then interpolates inverse.
This heuristic dwells near smaller gaps, not an optimal
adiabatic schedule, ignores derivative matrix elements, and a
sampled minimum gap is not a lower bound on the true minimum.
Report E1-E0 (degenerate endpoint may be numerically zero), separate
gap above ground subspace and degeneracy; tolerance 1e-9 times
max(1, energy magnitude) for numerical degeneracy. Gap in Hz is
angular-energy difference divided by 2*pi. Spectrum is the *nominal*
Hamiltonian, not perturbed receiver spectrum.

Use midpoint piecewise-constant sparse Lindblad generator with default
120 steps, divisible among 3 segments. Extend ideal 4 s run to
600 steps. Independent coherent state-vector DOP853 reference and
doubled-step ideal nominal simulation verify numerical time
discretization. Computational limit 2–6 ions; no thermodynamic
limit or scaling/speedup proof. Return all X-basis probabilities,
exact optimal strings, conditional optimum probability, energy
and excess energy, instantaneous nominal ground-subspace occupancy,
purity, survival, unconditional ground probability. Uniform random
bitstring baseline is optimum degeneracy / 2^N; classical
enumeration is exact exponential-size reference, not a timing
comparison against optimized classical solvers.

## Decoherence and loss

Use inherited EXP-041 effective local nuclear relaxation and
pure dephasing in the physical computational basis. These are
not thermal transitions to the instantaneous annealing ground
state. Displaced-frame heating proxy scales as s because the
assumed force amplitude scales as sqrt(s), so J scales as s.
Individual per-ion electronic + scattering loss rates retained
for the entire active anneal as conservative constant exposure,
not a microscopic schedule-dependent calibrated loss model.
Logical density matrix is conditioned on remaining in the code
space; multiply by survival exp(-N gamma_loss t) separately.
During pauses active drives are off: nuclear relaxation and
dephasing continue, idle electronic loss default zero. No readout
error, prep error, thermal bath detailed balance, physical decay
branching, or correction modeled. TTS proxy for independent repeats:
wall_time * ceil(log(1-target)/log(1-unconditional_ground_probability)).
Target .99, probability zero -> undefined. This excludes
preparation, readout, resource generation and real reset overhead,
not an actual algorithmic time-to-solution or quantum speedup.

Validity screening inherited from EXP-041: collective force/detuning,
aggregate LD end-heating proxy and largest applied field/detuning.
The drive ramp is assumed to follow the effective interaction model
without motional transients. Conditional probability for long noisy
case (0.5 s) is flagged outside the inherited screening limits.
No exact time-dependent multi-mode spin-motion simulation here;
the earlier two-ion quantized check is not general validation
of this schedule.

## EPC interruption

At boundary after one third and two thirds of active time:
- ideal_epc: exact zero-time logical handoff, retain entire density
  matrix and anneal progress; identical evolution to ideal stationary.
- matched_pause: halt all driven Hamiltonians for same 10 ms as
  physical commit, no transfer, then resume s without restarting.
- epc_reserved: same pause followed by independent local Pauli
  teleportation channel from EXP-041/026 inherited Bell resource
  age/prior. State-independent probability of valid delivery
  multiplied for each of N ions and both handoffs, CONDITIONAL ON
  already reserved accepted heralds. Preparation time, stock failures,
  physical routing, resets and motional state handoff omitted.
- epc_mismatch: same channel, -5% J and +.05 Hz common X-bias drift
  on receiving sites (not accumulated), with unchanged nominal clock
  and objective. No active calibration correction. The true final
  Hamiltonian is perturbed but scoring uses requested nominal cost.

The fixed-time pause is distinct from the complete finite-bank
workload of EXP-040. No copy or state regeneration asserted;
preservation of spin density alone does not validate full spin-motion
state or force phase across physical transfer.

## Default numerical findings

Four-ion native problem unique optimum 0000, random success 6.25%,
nominal minimum sampled gap ~0.237064 Hz at s=0.82. Ideal cosine
success at T=.02/.12/.8/4 s ~6.339%/9.107%/34.637%/64.584%.
At .8 s linear ~38.145%, gap-adapted ~45.944% (same time).
Ideal handoff exactly agrees with nominal continuous evolution.
Nominal inherited physical conditional ground probability ~9.077%,
survival ~0.352456%, unconditional success ~0.0319915%.
Physical fast .03 s success ~1.57143% unconditional, still below
the ideal random baseline. EPC reserved .12 s active and .14 s
wall unconditional ~0.0310432%. 99% idealized repetition latency
fast physical ~8.73 s vs nominal physical ~1727 s; these are
assumed model outputs, not measured speed. Longer schedules may
give better *conditional* success yet worse unconditional success.
Nominal midpoint vs independent adaptive reference maximum
population error ~2.78e-6, doubled steps ~6.94e-7; 4 s run ~2.07e-7.
No physical performance advantage demonstrated.

Next EXP-043: dedicated two-sided remote entanglement migration
for the EPC networking architecture, separate from the computing
architecture. EXP-050 is the simulator release target.
