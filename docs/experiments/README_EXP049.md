# EXP-049 — Integrated 229Th3+ quantum-computer workflows

> **Archive note** · Use the [current installation guide](../../README.md#quick-start) for this combined repository. The original add-on commands and verification counts below are historical.

This experiment connects the **nuclear ground/isomer encoding of trapped 229Th3+**
to digital gates, analogue spin dynamics, quantum annealing, finite entangled-pair
resources for the Entangled Processor Chip (EPC), optional networking, and repeated cooling/reset/reuse.
It is an architecture and open-system sensitivity simulation, NOT a measured
device, fabricated chip, or proof of fault-tolerant operation.

## PowerShell from the project root

```powershell
Expand-Archive -LiteralPath "$HOME\Downloads\EXP-049-add-on.zip" -DestinationPath . -Force
..\.venv\Scripts\python.exe -m pytest tests/test_exp049_integrated_workflows.py -v
..\.venv\Scripts\python.exe -m th229_qccd.exp049_integrated_workflows
```

Alternatively run `run_exp049.ps1`. Defaults: 24 independent seeded trials per
case, 4 jobs per trial; `--trials 24 --jobs 4 --seed 229 --output-dir results/EXP-049`.
Requires previous add-ons, particularly EXP-016, 022, 025, 026, 030, 039–042,
044–046 and transitive dependencies. Uses the existing NumPy/SciPy environment.
No earlier source, tests or root README are overwritten.

## Integrated jobs and resource model

Two ions per active carrier; finite carrier sites (2 nominal, 3 alternative).
Jobs alternate a digital/analogue workload (MS, H, effective analogue evolution,
X) and a finite-duration standard annealing workload (three chronological cosine
schedule segments). Both have two optional EPC handoffs, using two local Bell
pairs per handoff. Stationary control uses the identical logical operation
sequence with one site and no local handoffs. Neither protocol executes a
large-scale algorithm; two ions are a deliberately tractable integration test.
A finite local Bell-resource bank uses the EXP-026 generation, quality and
expiry model. A generation slot is 55 ms under default assumptions.
Pair identities are consumed once, including failed committed handoffs. Before
commit the source remains live, after commit it cannot be recovered by resetting.
Resource flags and quality screening are distinct from quantum-state fidelity.
Pair quality is assessed by age, not hidden true/false labels. Generation is
paused during commit; the model assumes generation can otherwise overlap local
activities. All timing and resource counts are modeled rather than measured.

The network stage is a separate finite EXP-044 authenticated link transaction
for one qubit per job, generated on demand. The network reference is Yb, not
a measured thorium optical interface. The delivered Bell fidelity is converted
to a Werner Pauli proxy; an assumed Th-to-network interface erasure probability
and depolarization are separate. Disabling the interface prevents completion,
even in the ideal model. This does NOT demonstrate actual Th-to-Yb transduction,
remote memory reset, networking hardware, or full network-resource reuse.
The remote memory lifetime/detection is not independently calibrated; the
terminal readout dwell uses the local Th idle proxy on both logical subsystems.
Remote readout classification is an assumed independent assignment error.
The local-only scenario omits networking rather than fabricating a link.

## Cooling, reset, and state preservation

Motional cooling solves dn/dt = -Gamma(n - n_target) + heating. Direct and
sympathetic alternatives are sensitivity assumptions; the latter does not
simulate a specific coolant isotope, cooling transition, or mixed-species mode.
A prescribed local transport duration and heating kick precede each operation.
Live recooling acts on the logical state with contrast and loss factors and
records occupation and survival before/after. All reset and live-cooling tasks
share one serialized maintenance lane. No reset of a live carrier is permitted.

Once a state is handed off (or a job has ended), the retired local carrier
can be reset and cooled for reuse. EXP-016 active-reset population dynamics from
an initial isomer state yield residual ground/isomer/outside populations;
a separate assumed readiness and repump probability determines acceptance for
two ions. Acceptance is a modeled flag, not an experimentally verified herald.
The residual logical isomer probability remains an initialization error.
Unsuccessful preparation is retried a bounded number of times, then the carrier
is quarantined. Pending sites are never selected prematurely. The reset model
does not establish a realizable thorium repump pathway from every leakage level.
Using the nuclear T1 proxy of approx. 2020 s, passive relaxation from the isomer
to 99% ground-state population takes about 9301 s (2.58 h); it is not a substitute
for fast active reset. Cooling motion is not the same thing as resetting a qubit.
Refresh of a live unknown state by cooling must preserve coherence; destructive
reset is allowed only after transfer or intentional disposal.

## Physics and limitations

EXP-045/046 supply the species-specific nuclear lifetime, active-control losses,
electronic-bridge gate time and modeled environmental sensitivity. EXP-041/042
supply the effective spin Hamiltonians, annealing schedule, Markov noise and
heating channels. Actual occupation is propagated for screening and the MS
channel; the cached analogue and anneal maps use the environmental reference
occupation, not a full joint spin-phonon evolution for each transfer history.
The approximate adiabatic-elimination screens are diagnostics, not a guarantee
of model validity. Frequency-noise channels are applied segment-wise; correlations
across segments and memory sites are not simulated. Continuous noise acts in
active control and idle intervals under the previous conservative 7S electronic
loss proxy. A separate secure nuclear storage shelving protocol is not modeled.
There are no experimentally calibrated thorium gate, reset, readout, electronics,
laser, interface, or trap parameters introduced here. No exact EXP-048 zone
routing or multi-job parallel compute scheduler is claimed; the single live
two-ion state uses abstract local transport and finite reusable carriers.
The ideal reference removes modeled logical errors, link loss and reset failures,
but retains operation timing, cooling and motion screens. It is not an estimate
of physical performance.

## Outputs and interpretation

- integrated_workflow_summary.json — configurations, trial means, sample traces,
  reset population characterization, survival, unconditional fidelity, timing,
  link attempts, consumed pairs, maintenance, reuse, and motion-screen counts.
- workflow_trials.csv — per-trial accounting for 8 scenarios.
- workflow_jobs.csv — per-job completion outcome and state metrics.

Unconditional fidelity = Tr(rho_ideal rho_actual) for an unnormalized retained
logical density matrix. Aborts count as zero; conditional fidelity normalizes
only retained logical probability. The ratio of mean fidelity to mean survival
is survival-weighted conditional fidelity, not an average over successful jobs.
Completion is an architectural/protocol outcome, not a fidelity threshold.
Annealing final-state fidelity compares to the finite-time ideal evolution,
whereas ground-state probability measures success for the chosen optimization
Hamiltonian. Reported ground probability additionally includes assignment flips.
The ideal finite-time result need not solve the annealing instance exactly.
Trial SEM is Monte Carlo variation only, not uncertainty in physical assumptions.

Default seed-229 results (24 trials, four jobs each; rounded):
| scenario | completion fraction | unconditional fidelity | survival |
|---|---:|---:|---:|
| EPC direct proxy | .833 | .01482 | .02736 |
| EPC sympathetic proxy | .844 | .01815 | .03399 |
| stationary direct | .927 | .03329 | .05726 |
| EPC 3 sites | .885 | .01699 | .03396 |
| ideal EPC | 1 | 1 | 1 |
| unavailable interface | 0 | 0 | 0 |
| local only | 1 | .03495 | .05231 |
| reset stress | 0 | 0 | 0 |

These results do not demonstrate superiority of EPC over stationary computing.
In the modeled nominal regime, repeated active-manifold leakage, other noise,
and finite-link waiting substantially degrade delivered state quality. Faster
and less disturbing control, improved storage and reset/readout, sufficiently
low-loss links, and validated conversion interfaces require further work.

## Verification

76 dedicated tests, including ideal fidelity of one, unique pair consumption,
resource conservation, exclusive maintenance timing, reset protection,
quarantine, missing interface, readout normalization, anneal ground probability
versus evolution fidelity, and serialized output integrity.
