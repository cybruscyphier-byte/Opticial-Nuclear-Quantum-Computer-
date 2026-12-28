# EXP-014 — Branching-resolved Lindblad dynamics

> **Archive note** · Use the [current installation guide](../../README.md#quick-start) for this combined repository. The original add-on commands and verification counts below are historical.

## Purpose and prerequisites

This is a theoretical sensitivity experiment for the trapped-ion
229Th3+ nuclear-qubit QCCD project. It extends the verified EXP-013
three-state model. Requires the corrected EXP-013 module, Python 3.10+,
NumPy, SciPy and pytest (already used in the project). No QuTiP API
changes or new runtime dependencies. The previous 226-test baseline
was reported by the user on Windows.

Only new EXP-014 files are installed. The README is deliberately named
README_EXP014.md so the root README and all earlier experiments remain
untouched.

## States and assumptions

The coherent states g, e, m are the selected ground-nuclear 7S,
ground-nuclear 7P and isomer-nuclear 7S states of EXP-013. An additional
absorbing state L represents all unmodelled states, including other
magnetic sublevels. The same EXP-013 rotating-frame Hamiltonian is
used, with real equal-Rabi drives calibrated from the 4 ms pi-pulse
benchmark and 10 GHz intermediate detuning. These are not measured
gate settings. The logical encoding for this experiment is g and m
in metastable 7S; the mapping to other electronic storage states is
not modelled.

The second photon is absorbed, so m lies above e in energy. Direct
spontaneous e-to-m emission is not an allowed downward transition
and is deliberately excluded.

Two independent spontaneous-emission channels are considered:
- e -> selected g with rate Gamma_p * b
- e -> unmodelled reservoir L with rate Gamma_p * (1-b)

The value b is an **assumed**, unknown branching fraction, not a
measured thorium branching ratio. A state returned to g continues
to interact with the lasers; repeated emission is possible. All
other states are absorbed in L; no repumping or branching-resolved
magnetic sublevel structure is included.

Separate independent collapse operators g -> L and m -> L use the
phenomenological 7S leakage rate 1/0.6 s. Nominal Gamma_p=1e9 s^-1
(1 ns lifetime scale); a lower comparison rate is 3e8 s^-1. Both
are inherited from EXP-013. Optional pure dephasing uses
C_phi=sqrt(gamma_phi/2)(|g><g|-|m><m|), so in the undriven logical
subspace rho_gm decays at gamma_phi, excluding leakage.

## Model and numerical method

The unconditional Lindblad equation (H is in angular-frequency units):

    d rho/dt = -i[H,rho] + sum_C(C rho C† - {C†C,rho}/2)

The 4x4 density matrix is column-vectorized into a 16-component vector.
SciPy's matrix exponential propagates a constant generator; two extra
linear coordinates accumulate the expected numbers of 7P and 7S
radiative events. This avoids resolving 10 GHz oscillations by brute
force ODE stepping. It still samples output only at the specified
grid times; it does not resolve the fast optical transient in plots.

The expected 7P count is the integral of Gamma_p*rho_ee, and the
expected 7S count integrates gamma_s*(rho_gg+rho_mm).
A count is NOT the probability of at least one event in a recycling
model. Counts can exceed one. At b=0, all spontaneous events terminate
the drive, and the full model must reproduce EXP-013 no-jump
populations and first-event probabilities. The trace includes L.
No clipping or renormalization is performed to hide numerical drift.

### Metrics

- P(isomer): final population for an initial |g> input; a state-transfer
  probability, not by itself a gate fidelity.
- Logical survival: Tr(P_code rho), where P_code spans g,m.
- |rho_gm|: unconditioned coherence; also evaluated for a |+> input.
- Full purity: Tr(rho^2).
- Conditional logical purity: Tr((P rho P)^2)/survival^2 (undefined when
  survival vanishes). This postselected quantity is labelled separately.
- Average X fidelity: mean overlap with the ideal X output over the
  six eigenstates of logical X, Y, Z. These six states form a state
  2-design, so this equals the uniform pure-qubit-input average.
  Leakage and intermediate population give zero overlap. No
  postselection or phase correction is used; X is the intended gate
  in the real-drive convention. This is a single-pulse, model-only
  metric, not randomized benchmarking or measured gate fidelity.

## Default sensitivity cases

The seven cases vary return fraction (0, 0.5, 0.9, 1), nominal versus
lower intermediate decay, two-photon detuning (+50 Hz), and pure
dephasing (10/s). Other parameters remain fixed. No claim is made
that these ranges bracket real hardware. With drive strengths inferred
from the proposal, they are an exploration, not a feasibility proof.

## Run in the existing Windows project root

Extract the ZIP at the project root, not into an extra nested directory.

    ..\.venv\Scripts\python.exe -m pytest tests\test_exp014_branching.py -v
    ..\.venv\Scripts\python.exe -m th229_qccd.exp014_branching
    ..\.venv\Scripts\python.exe -m pytest -q

Or run the included runner from PowerShell: .\run_exp014.ps1

Expected result files:
- results/EXP-014/branching_summary.json
- results/EXP-014/branching_traces.csv

Run from the project root. Output directory can be overridden with
--output-dir. Existing EXP-014 outputs at that destination are replaced.

## Limitations and next steps

The model assumes independent Markov decay channels, a constant drive,
one selected hyperfine branch, and a phenomenological absorbing
reservoir. It does not resolve actual decay branching fractions,
hyperfine/Zeeman sublevels, photon recoil, coherent emission pathways,
laser noise beyond the optional phenomenological dephasing channel,
or motional couplings. Nuclear-isomer intrinsic decay is omitted
as in EXP-013. Measured/calculated branch-specific radiative rates
and a validated storage/control mapping are needed before using
results as experimental gate predictions.

## References

- EXP-013 corrected project package (inherited input values and
  Hamiltonian).
- Zaheer et al., Phys. Rev. A 111, 012601 (2025),
  https://doi.org/10.1103/PhysRevA.111.012601.
  Source of the proposed two-colour benchmark, not an experimental gate.
- https://arxiv.org/abs/2302.12956 (preprint).
- Lindblad master equation overview, QuTiP documentation:
  https://qutip.org/docs/4.7/guide/dynamics/dynamics-master.html
