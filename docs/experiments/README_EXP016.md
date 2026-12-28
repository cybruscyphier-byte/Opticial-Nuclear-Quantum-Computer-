# EXP-016 — Nuclear-qubit initialization, state preparation and readout

> **Archive note** · Use the [current installation guide](../../README.md#quick-start) for this combined repository. The original add-on commands and verification counts below are historical.

## Purpose

The 229Th3+ QCCD quantum-computing model needs state preparation and
measurement (SPAM) in addition to gates. EXP-016 adds an abstract reset,
state preparation through the EXP-014/015 X-gate channel, and a possible
electronic fluorescence readout model. It does not claim that optical
pumping or nuclear-to-electronic shelving has been demonstrated for
our selected logical 7S states.

Requires the corrected EXP-013, EXP-014, EXP-015, NumPy, SciPy and pytest.
No earlier source files or README files are replaced.

## Logical states and reset

Use the EXP-014 basis g,e,m,L. The logical states are g and m; e is
the intermediate state and L the unmodelled absorbing reservoir.
Use target density diag(1-e_m-e_L,0,e_m,e_L).
An effective reset event replaces the active subspace population with
this target, and keeps outside population outside. The reset channel
is the convex combination of identity with this completely positive,
trace-preserving measure-and-prepare channel, with identity weight
exp(-r*t). No recovery of a physically lost ion is assumed. The
default initial state is m, a deliberately unfavorable logical input.

The parameters r=1000/s, t=5 ms, e_m=.002 and e_L=.003 are hypothetical
effective reset parameters, not measured optical pumping rates.
Direct pumping of electronic sublevels alone need not reset the nuclear
isomer; a real protocol to reset the nuclear degree of freedom must
be established.

Prepare target 0 by reset; prepare target 1 by reset followed by
the inherited X channel. A gate-noise case uses the EXP-015 combined
noise scenario (256 shots, seed 229). The model propagates the full
density matrix rather than multiplying nominal fidelities.

## Readout model

Assume a future state-selective electronic mapping makes g bright
and m dark. This assignment convention is not an established
Th-229 nuclear readout protocol. Detected photons are assumed
Poisson-distributed with mean rate times readout duration. Baseline
detected rates (counts/s): bright 10000, dark 100, intermediate
1000, outside 100. Duration 2 ms. These are sensitivity assumptions,
not published apparatus data. The mapping independently flips the
g/m fluorescence label with probability 0.005 each, also assumed.

For equal priors, the optimal no-reject Poisson threshold is
ceil((mu_b-mu_d)/log(mu_b/mu_d)) (minimum 1; special handling of zero
means). With asymmetric mapping errors below 0.5, this remains a
maximizer of balanced correct assignment. Report 0 for counts >=k,
1 for counts <= k-1. The optional ambiguous-count band instead
requires counts >=k+gap to report 0; intermediate counts are rejected.
A rejection does not itself identify a physical erasure.

Assignment matrix: four true-state rows (g,e,m,L), three report
columns (0,1,reject). This is the diagonal POVM for the count model.
Only probabilities are modelled, not postmeasurement states,
quantum-nondemolition behavior or backaction.

The code separates:
- preparation fidelity: actual target-state population;
- readout-only balanced correct assignment for perfect logical input;
- end-to-end reported correct: probability that report matches intent;
- true-and-reported correct: joint probability of actual target state
  and correct report (in this diagonal readout model).
- leakage falsely accepted or even reported as the requested target;
- rejection probability and conditional-on-acceptance readout accuracy.

Do not equate the end-to-end reported accuracy with actual nuclear
preparation fidelity; a dark leaked population can masquerade as m.
Do not describe a count rejection as a verified physical erasure flag.

## Run in the project root on Windows

    ..\.venv\Scripts\python.exe -m pytest tests\test_exp016_spam.py -v
    ..\.venv\Scripts\python.exe -m th229_qccd.exp016_spam
    ..\.venv\Scripts\python.exe -m pytest -q

Or run .\run_exp016.ps1. Results:
- results/EXP-016/spam_summary.json
- results/EXP-016/spam_sweep.csv

Use --output-dir to choose an alternative directory. The matching
output filenames are overwritten.

## Verification

42 new tests cover physical density-matrix validity, CPTP reset,
absorbing outside state, Poisson probabilities and threshold,
mapping error floor, rejection, false acceptance, coherent-state
readout, ideal limiting cases, EXP-015 integration and output files.
Expected complete Windows suite: 345 tests (303 previous + 42).

## References and limitations

- A. G. Radnaev, C. J. Campbell and A. Kuzmich, Phys. Rev. A 86,
  060501(R) (2012), https://doi.org/10.1103/PhysRevA.86.060501:
  electronic state detection using 984 nm fluorescence and shelving
  in Th3+. This is not demonstration of our nuclear-isomer readout.
- S. Todaro, Improved State Detection and Transport of Trapped Ion
  Qubits (2020), https://www.nist.gov/system/files/documents/2022/04/14/SusannaTodaro_2020.pdf:
  general Poisson bright/dark threshold detection.
- EXP-013/014/015: inherited model and calibration assumptions.

No microscopic reset, hyperfine optical pumping network, laser
frequency plan for nuclear-state mapping, detector dead time,
state switching during readout, motional heating due to fluorescence,
or SPAM tomography is included. The constant-rate Poisson model
may fail for long detection windows. Readout cannot be treated
as experimentally verified for the selected nuclear qubit.
