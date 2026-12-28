# EXP-028 — Adaptive coherence-aware quantum handoff scheduling

> **Archive note** · Use the [current installation guide](../../README.md#quick-start) for this combined repository. The original add-on commands and verification counts below are historical.

## Objective

Extend the proposed 229Th3+ nuclear-qubit QCCD/EPC architecture's
EXP-027 register handoff with an explicitly non-oracular scheduler.
Compare immediate FIFO and freshest-first allocation with a predicted
fidelity threshold and a one-slot predictive policy that can delay
commitment or discard old pairs to make room for fresh preparation.

This is a theoretical scheduling experiment, not physical trapped-ion
hardware validation. The herald instrument, coherent nuclear-to-photon
interface, independent parallel preparation, actual memory parameters
and concurrent Bell measurements remain assumptions. No recovery of
consumed unknown quantum data and no physical atomic transaction
are asserted. EXP-027 and its dependencies must be installed.
No earlier module or project README is overwritten.

## Register jobs and available information

Each trial is a fresh bank and a single atomic register job, inherited
from EXP-027. All n resource pairs must be present before commitment;
all n unknown inputs are then consumed exactly once. A precommit
timeout retains input at the source subject to idle memory noise.
A postcommit fault is counted as incomplete delivery, not retried.
There is no streaming here; EXP-027 covers streaming separately.
Bank.requests and periodic arrival settings are unused for a single job.

Default four-qubit register: eight Bell-pair capacity, four generation
workers, four parallel commit workers, 10-slot warmup and 10-slot
deadline, 20-slot maximum age, prior per-resource quality threshold 0.95,
55 ms slot (40 ms optical, 10 ms preparation/reset, 5 ms hold),
10 ms commit. Default true/false herald and memory rates inherited
from EXP-025/026. At every slot stale pairs are discarded, an arrival
or current request is considered, then generation launched if waiting.
A freshly heralded pair is usable at the NEXT boundary.
Warmup included in wall clock, not request waiting time.

The scheduler observes only resource timestamps, age, current slot,
known capacity and model-based calibration. It cannot observe latent
true/false herald labels, actual Bell density states, the unknown data
state, or future random preparation outcomes. Latent labels determine
actual simulated outcomes only after commitment. Actual and assumed
resource models are kept separate. Memory-rate scale changes only
the assumed calibration; forecast-herald scale changes only believed
next-slot birth probability, clipped to [0,1]. Eligibility and scoring
use those priors rather than actual hidden labels.

## Predicted full-register score

For each resource age a, EXP-026 calculates aged true-resource Pauli
weights w(a), including memory and local errors. Let t=P(true|herald)
and f=P(false|herald)*P(valid-dimensional output|false herald).
For a valid-dimensional delivery, the mixture is

    w_pred(a) = [t*w(a)+f*(1/4,1/4,1/4,1/4)]/(t+f).

The false branch is modeled as maximally mixed. If no valid delivery is
possible the score is zero and an input is not committed by any policy.
State-independent postcommit erasure with probability e yields
per-qubit valid probability s=(t+f)*(1-e). Under independent resource
outcomes, predicted P(full delivery)=s^n.

The unknown data waits in source memory, including the effective
commit duration (lumped preoperation noise). The GHZ and reference
identity-channel metrics use EXP-027's exact product-channel formulas,
including the optional shared Gaussian output phase. By default score is

    score = P(full delivery) * predicted conditional GHZ overlap.

Alternatively use identity-channel reference entanglement fidelity as
the conditional objective. That is not the same as GHZ fidelity or
average register gate fidelity. The predicted target is defined on
the chosen conditional objective, not on unconditional score or
hardware confidence. Predicted score is an expected destination
fidelity; actual trials count every incomplete destination as zero.

The selection candidate set is deliberately bounded: oldest n pairs
(FIFO), newest n pairs (freshest), and n pairs with highest predicted
single-qubit quality (ties prefer younger). Threshold and predictive
policies evaluate these candidates and select highest feasible score.
This is not exhaustive subset optimization. Selection uses only ages,
and ties prefer lower total age. A candidate must meet its configured
predicted conditional target, and have nonzero predicted delivery rate.
Default target is zero. A positive target may create timeouts, and an
individual full delivery can still fall below target due to uncertainty,
false heralds or calibration error.

## One-slot predictive policy

At a decision boundary, compare feasible immediate score S_now with
the expected best feasible next-boundary score. The forecast models
k parallel attempts with binomial probability P(B=b) for b births,
using prior herald probability (scaled in the miscalibration scenario).
Existing survivors age one slot; expired/low-quality pairs are removed.
Fresh arrivals have age zero. For every possible number of fresh births
calculate best feasible next-boundary score, zero if no feasible
complete register. Sum over birth probabilities.

Optional refresh examines eviction of oldest pairs before generating,
from 0 through workers (capped by stock) for at most four possible
evictions; for larger worker/stock counts use bounded candidate counts
{0,1,floor(max/2),max}. In each case launch into freed slots respecting
generation workers and capacity. The actual policy can wait and evict
some aged stock, but does not consume data until commit. Tie-break
selects fewer evictions (expected score compared to 14 decimal places).
No refresh before arrival; no refresh at the terminal deadline.
No oracle or full finite-horizon Bellman optimization. Resource
attempt/waste costs are reported but not explicitly priced in score.

Commit if immediate score is at least forecast best expected score
minus latency_penalty_per_s * slot_duration, else wait. If immediate
commit infeasible, continue generation to the deadline. At deadline
commit only if feasible, otherwise precommit timeout. This is a local
one-step heuristic; ignoring continuation value when next slot is
infeasible can be suboptimal. The latency penalty is an illustrative
dimensionless objective score per second, default 0.03, not money.

## Output and uncertainty

Report full delivery, precommit timeout, postcommit failure, mean
resource age, wait and resolution times (including separate wall time),
refresh and quality discards, number of voluntarily deferred feasible
slots, predicted fidelity and probability, actual conditional GHZ and
reference entanglement fidelity, average register fidelity, normalized
GHZ coherence, unconditional destination fidelity (zero for incomplete),
and timeout source GHZ fidelity. The latter is not evidence of a
successful destination. Compare actual objective values (conditional
per modeled resource trajectory) with predicted target, count below
target among delivered outputs. False unflagged output is included in
delivery but can have poor fidelity. No true correct-output event is
observable in physical hardware merely from these labels.

Generation and final loss outcomes use reproducibly separated RNG
streams. Default 150 trials per case (seed start 2801), 14 scenarios,
15 size/policy cases, 6 fidelity targets. Wilson 95% interval for
complete delivery and sample standard errors for means capture finite
sampling uncertainty, not calibration uncertainty. Seed reuse across
policies is for deterministic repeatability, not a paired statistical
test. Conditional metrics are undefined when no delivery occurs.

## Illustrative default run

| Four-qubit policy | Complete destination | Conditional GHZ | Mean wait | Unconditional GHZ |
|---|---:|---:|---:|---:|
| FIFO | 98.00% | 84.44% | 0.73 ms | 82.75% |
| Freshest | 98.67% | 90.01% | 0.73 ms | 88.81% |
| Predictive | 98.67% | 90.31% | 47.67 ms | 89.11% |
| Predictive, no refresh | 98.67% | 90.00% | 2.20 ms | 88.80% |
| Predictive, target 0.9 | 85.33% | 91.33% | 111.47 ms | 77.94% |

Most improvement over FIFO comes from resource age selection. The
predictive gain over freshest in this sample is small compared with
sampling uncertainty: conditional GHZ standard errors ~0.66 percentage
points for both. No statistically established superiority is claimed.
The 0.95 predicted target led to only 6% full delivery and conditional
mean GHZ ~88.03% on nine delivered trials, illustrating that a target
does not guarantee actual fidelity. Overestimating supply caused
additional refresh, latency and lower delivery. Underestimating memory
degradation can lead to excessive optimism; assumed fidelity does
not certify the actual quantum output.

Size sweep uses growing physical-resource assumptions: capacity=2n,
workers=n, commit workers=n. It is not fixed-hardware scalability.
At n=32, FIFO complete delivery 90.67%, GHZ overlap 49.00%;
freshest complete delivery 94.00%, conditional GHZ 57.21%;
predictive complete delivery 94.00%, conditional GHZ 57.21% with
slightly more latency. The 32-qubit result uses analytical local
channel products, not a full many-body simulation. Higher modeled
fidelity than FIFO is not proof of experimental entanglement, a
fault-tolerant register, or unconditional success. At larger sizes
predictive does not consistently beat freshest-first. Resource
generation, receiver absorption, local measurements, phase stability
and memory remain unverified hardware assumptions.

## Run in PowerShell

    Expand-Archive -LiteralPath "$HOME\Downloads\EXP-028-add-on.zip" -DestinationPath . -Force
    ..\.venv\Scripts\python.exe -m pytest tests\test_exp028_adaptive_handoff.py -v
    ..\.venv\Scripts\python.exe -m th229_qccd.exp028_adaptive_handoff

Or run run_exp028.ps1, which stops on failed focused test.
84 focused tests and 1090 locally available integration tests passed.
Expected cumulative Windows total 1277 if the prior expected 1193
tests remain installed. Full Windows project was not run here.
An installed anyio pytest plugin emitted a deprecation warning unrelated
to experiment behavior. --runs and --seed customize replication.

Outputs in results/EXP-028 (override --output-dir):
- adaptive_summary.json
- adaptive_cases.csv
- adaptive_size_sweep.csv
- adaptive_target_sweep.csv
- nominal_trials.csv
- nominal_timeline.csv

Re-running overwrites matching outputs only.

## Roadmap

EXP-029: correlated phase-noise mitigation for nuclear-register
handoffs, phase tracking, echo/refocusing and model-based sensitivity
analysis (not a demonstrated physical feedback system). Then resource
purification, fault-tolerant handoff, physical optical herald/readout/
reset, pulse engineering, QCCD transport/split/merge/junction/
reordering, recooling, two-qubit benchmarking, error correction and
larger architecture tests. Maintain separate digital, annealing,
analog and networking research tracks. No fixed stopping number.
