# EXP-025 — Heralded entanglement preparation and nuclear-qubit teleportation

> **Archive note** · Use the [current installation guide](../../README.md#quick-start) for this combined repository. The original add-on commands and verification counts below are historical.

## Goal and connection to earlier experiments

Continue the 229Th3+ nuclear-qubit QCCD/EPC networking branch.
EXP-023 models emission and EXP-024 simulates finite-window absorption.
Instead of directly transmitting unknown data using that probabilistic
interface, prepare an expendable Bell resource first, and commit the
unknown qubit only after a herald has arrived. Standard teleportation
then uses a local Bell measurement and classical Pauli-frame information;
there is no cloning and no faster-than-light communication.

The physical herald of successful transfer in this experiment is an
ASSUMED instrument. EXP-024's mathematical failure flag does NOT establish
a nondestructive measurement of success. A physical herald that preserves
the prepared entanglement, detector models, local Bell preparation and
Bell measurement, and coherent thorium interface remain research goals.

Two initially prepared local nuclear ancillas are entangled; transmit
one half through the EXP-024 channel to a receiver ancilla. The unknown
data remains on a separate ion, idle while new resource attempts are
made. No resource attempt acts on it in the model. Correcting gates
after a herald are not simulated microscopically; local errors are
phenomenological. No earlier modules or project files overwritten.
Requires EXP-024 and its dependencies (NumPy, SciPy, pytest).

## Resource and herald model

EXP-024 produces a two-rail success Gram matrix G. Applying its
success channel to one half of |Phi+> produces an unnormalized resource
R supported on |00>, |11>, whose two-by-two block equals G/2.
p = trace(R) is per-attempt resource success; on success R/p is the
actual entangled resource, not an assumed perfect Bell state.

Let h_t be probability of a herald conditional on resource success;
h_f be probability of a spurious herald conditional on failure.
Probability of a true herald t = p h_t, false herald f = (1-p) h_f,
and any herald h = t+f. A missed true herald is discarded before
commitment. Attempts are independent and identically distributed with
fresh ancillas, reset/preparation overhead, no adaptive controls,
and a fixed attempt duration.

At most N attempts are made. The first herald triggers irreversible
commit, never a retry of the same unknown data. No herald within N
leads to timeout with the input still at the source, subject to idle
noise. Probabilities:

    P(commit) = 1-(1-h)^N
    P(timeout) = (1-h)^N
    E[attempts used] = P(commit)/h (for h>0; N at h=0)

Given a herald, true and false fractions t/h and f/h are independent
of the attempt number, under the IID assumption.
A false herald may lead to a flagged postcommit failure or an
unflagged, valid-dimensional but maximally mixed receiver state.
The latter is an explicit pessimistic sensitivity model, not a
detector-specific derivation. The parameter false_resource_output_fraction
determines this split. An additional state-independent postcommit
erasure can affect both true and false branches. No rejected branch
gets a copy of the unknown source state back.

All final outcome probabilities sum to one:

    timeout + delivered (true + false unflagged) + flagged postcommit failure = 1.

A delivered state is not necessarily correct; the unflagged false
deliveries are expressly included. The flagged failure class is also an
assumed observable status, not a physical detection mechanism.

## Memory and teleportation channels

Independent memory amplitude damping and pure dephasing are modeled
with rates Gamma1 = 1/T1 and Gammaphi = 1/Tphi:

    b = exp(-Gamma1*t), c = exp(-(Gamma1/2 + Gammaphi)*t)
    rho_11 -> b*rho_11
    rho_00 -> rho_00+(1-b)*rho_11
    rho_01 -> c*rho_01.

Default illustrative T1 = 2019.773 s (1400 s half-life converted to
mean lifetime) and assumed pure dephasing Tphi=10 s.
These are not measured nuclear-qubit device coherence data.

Resource memory channels act on both halves for the hold interval after
a herald. Storage of the unknown data through attempts, resource hold
and commit duration is represented by a lumped preteleportation
idle channel, not a time-resolved distribution of errors during Bell
measurement and feedforward. The averaged exponential factors are
computed exactly under the truncated geometric waiting distribution:
given commitment at attempt k, wait time is k*attempt_duration +
resource_hold + commit_duration. The timeout memory channel instead
uses N*attempt_duration; no commit or hold occurs on timeout.
The attempt duration is the EXP-024 optical window plus additional
overhead; mean elapsed time also includes hold and commit on herald.

Bell-measurement outcomes use labels I, X, Z, XZ; the receiver corrects
by the corresponding Pauli frame (global phases irrelevant). A
normalized resource yields a Pauli teleportation channel with weights
equal to its Bell populations (standard teleportation twirl). Independent
classical bit misclassification convolves these weights by XOR. A
phenomenological depolarization probability d mixes the channel with
the fully depolarizing channel with weight d (not a Pauli error rate
convention, which differs by 3/4). The tests independently calculate
the 3-qubit density matrix, Bell measurement projections and Pauli
corrections, including non-Bell-diagonal resources.

Transient noise, correlated errors, false-herald optical detector
statistics, measurement-induced crosstalk on the stored input, gate
leakage correlations, leakage detection hardware, finite-rate classical
communications beyond the chosen delays, and purification are omitted.

## Metrics

Report commitment, timeout, true and false commitments, actual valid
destination-output probability, flagged postcommit failures, conditional
average and entanglement fidelity, reference negativity, timeout source
retention fidelity and unconditional destination fidelity. The last
equals delivered probability times conditional fidelity and counts
timeout/erasure as absent destination, even when timeout leaves data at
the source. Conditional fidelity is undefined when no destination output
is possible. Retained-source fidelity on timeout describes the hypothetical
conditional branch, not a guarantee of indefinite preservation.
Delivery rate is an upper bound for the modeled single resource
sequence, not an architecture throughput prediction.

Default sensitivity assumptions: 95% true-herald efficiency, 0.1%
false herald conditional on failed resource attempt, up to 10 attempts,
50% false-resource valid-dimension output assumption, 10 ms extra
attempt overhead, 5 ms resource hold, 10 ms effective commit, 0.2%
depolarization, 0.1% misclassification on each reported Bell bit and
0.1% postcommit erasure. Not measured parameters.

Representative simulation:
- Single direct link resource success: ~22.4374%.
- Nominal up to 10 attempts: commitment ~90.9924%, valid destination
  output ~90.7367%, conditional average fidelity ~98.9903%.
- Ideal local operations/heralds: ~92.1200% destination output and
  unit conditional fidelity, still finite probability of timeout.
- 5% false herald: ~95.0310% conditional fidelity despite increased
  herald count.
- Optimized EXP-024 timing scenario: ~97.0848% destination output
  and ~98.9849% conditional fidelity.
- Fast data dephasing sensitivity: ~74.3216% conditional fidelity.
- No real resource, only false heralds: delivered states have 50%
  average fidelity and no reference entanglement. No herald at all:
  timeout with source retained subject to memory loss.
- Distinguishable final source ions cannot be fixed by repeat-until-
  heralding: the resource loses useful entanglement.

## Run in PowerShell

Extract at project root:

    Expand-Archive -LiteralPath "$HOME\Downloads\EXP-025-add-on.zip" -DestinationPath . -Force
    ..\.venv\Scripts\python.exe -m pytest tests\test_exp025_teleportation.py -v
    ..\.venv\Scripts\python.exe -m th229_qccd.exp025_teleportation

Or run run_exp025.ps1. This runs focused tests then simulation.
133 focused tests passed. 839 locally available integration tests
(EXP-013 onward) passed in the packaging workspace. Expected Windows
total is 1026 if the previously expected 893 tests are installed.
Full Windows project not tested here. Installed anyio plugin raised
one pytest deprecation warning unrelated to experiment behavior.

Outputs in results/EXP-025:
- teleportation_summary.json
- teleportation_cases.csv
- retry_sweep.csv

Optional --output-dir changes destination. Re-running overwrites matching
output filenames only.

## Research anchor and next work

Bennett et al., Phys. Rev. Lett. 70, 1895 (1993),
https://doi.org/10.1103/PhysRevLett.70.1895, standard quantum teleportation.
This model is a theoretical analysis and does not establish the
feasibility of a thorium detector/receiver combination.

EXP-026: entanglement resource bank, aging and replenishment scheduling,
preparation in parallel, minimum acceptable resource quality and
unavailable-resource handling. Then multi-qubit and adaptive handoffs,
physical herald/readout/reset, pulse shaping, crosstalk, QCCD transport,
recooling, two-qubit benchmarking, error correction and scalability.
Maintain distinct digital, annealing, analog and networking tracks.
No fixed stopping experiment number.
