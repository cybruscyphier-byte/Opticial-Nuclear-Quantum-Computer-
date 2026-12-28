# EXP-048 — Multi-zone QCCD scalability and parallel operations

> **Archive note** · Use the [current installation guide](../../README.md#quick-start) for this combined repository. The original add-on commands and verification counts below are historical.

Computing species: **229Th3+**, nuclear ground/isomer encoding.
This is a discrete-event architecture sensitivity model built on
EXP-037/038 prescribed transport, EXP-045/046 physical channels,
and EXP-047 logical resource estimates. It does not claim a built
chip, measured speed, a calibrated electrode waveform, or fault tolerance.

## Windows PowerShell, project root

```powershell
Expand-Archive -LiteralPath "$HOME\Downloads\EXP-048-add-on.zip" -DestinationPath . -Force
..\.venv\Scripts\python.exe -m pytest tests/test_exp048_qccd_scalability.py -v
..\.venv\Scripts\python.exe -m th229_qccd.exp048_qccd_scalability
```

Alternative: `run_exp048.ps1`. CLI defaults:
`--runs 2000 --depth 4 --seed 229 --output-dir results/EXP-048`.
No new project packages. Requires EXP-045/046/047 and their transitive
dependencies, including EXP-037/038. No earlier modules or tests replaced.

## Architecture and workload

2, 4, 8, 16 and 32 computational data ions (not these numbers of
error-corrected logical qubits). Each has a fixed home in a storage
pod S containing capacity for two individually parked ions. Junction
spine J0--J1--...--J(n/2-1) connects storage pods and up to four
distributed compute zones C, paired cooling zones K and measurement
zones M. Compute and cooling zones hold at most two ions, measurement
zones one. Local coolers and shared programmable gate laser slots/
readout detectors have finite exclusive capacity. The numbers of
transport electrodes, cooling beam paths, memory cells, and concurrent
optical phase references are uncalibrated. The graph is an abstract
linear architecture, not a specified electrode cross section.

Same workload for all layouts: initial H on every ion, four layers
of entangling MS Clifford rotations (neighbor, offset neighbor,
long-range perfect matchings, repeat), final H on every ion and
terminal measurement. Each compute job starts and ends with ions in
their home wells, ensuring deterministic location. A pair arrives
one ion at a time and merges; moves to a cooling zone as a chain if
remote recooling is enabled; returns as a chain; performs MS; splits
and returns individually. Single H uses a compute zone without merge
or cooling. Terminal measurement transports each ion to a measurement
zone and returns the measured ion to its home (not reinitialized).
Index-based logical gate roles are retained; no dedicated reordering
operation or junction motional-mode mixing solver beyond EXP-038
is implemented here.

Calendar reserves all edges AND junction/endpoint nodes of a route
for its entire duration (conservative collision avoidance), and a
compute-zone lease from first departure through final return. Coolers,
lasers and detectors are individually reserved. Greedy earliest
completion among available compute/measurement zones, append-only
resource calendars, no backfilling, global barrier between layers.
This is a feasible schedule under the abstract resource rules, not
an optimal compiler or proof of physically collision-free waveform
control. Resource audit checks non-overlap by resource and ion,
route and lock consistency, logical operation order, zone occupation
capacity, and that measured ions end back in their home wells.
No simultaneous jobs share a compute lease; only disjoint routes
and available resources permit parallelism. Full schedule traces
include reservation intervals (leases do not count as gates).
The schedule does not include a generalized arbitrary circuit
compiler, physical ion loading or rearrangement constraints.

Seven compared policies for each size:
1. Serial: one central compute zone and one laser/detector.
2. Parallel: min(4,n/2) distributed compute, laser and detector resources.
3. Laser-limited: same distributed compute and readout, but one gate laser.
4. Parallel without recooling (diagnostic only).
5. Parallel compute-zone recooling (additional assumed in-zone cooler,
   no K round trip; optical compatibility not proven).
6. Parallel optimized motion: compute-zone recooling and hypothetical
   1% nominal per-edge/junction excitation, 10% merge/split kick.
   Not an experimentally established improvement or engineering design.
7. Parallel hypothetical storage: same remote cooling, active 7S
   erasure removed only while waiting at home. Optimistically omits
   any storage/control transfer, shelving, retrieval or conversion cost;
   still includes nuclear relaxation and field noise. Not demonstrated
   active nuclear memory.

## Transport, cooling and gate models

Duration per edge 20.3 us with additional 20 us per junction;
merge/split 100 us; timings chosen as sensitivities. EXP-045/037
quintic path displacement at the nominal frequency, 200 um
distance, and Th mass sets the mean phonon energy kick per edge.
Treat kicks as incoherent additive mean excitation, NOT exact
coherent displacement accumulation or many-ion mode transformation.
Adds nominal 0.1 quanta per junction and .05 per merge/split;
these are arbitrary assumptions. A chain is represented by individual
thermal means; shared-mode nbar proxy is their mean.
Heating is EXP-046 nominal quanta/s throughout waiting/gate/transport.
A move back from cooling may add more excitation; no free teleport
between zones. Recooling uses n(t) = n_eq + (n_initial-n_eq)*exp(-rate*t)
with n_eq = target + heating/rate and rate=2000/s, t=1 ms. Includes
the assumed contrast .999 and leakage .001 per ion. These are
phenomenological cooling parameters, distinct from ambient temperature
and from logical reset. Recooling does not restore the nuclear
logical state or erase accumulated errors. Actual sympathetic or
direct cooling transitions are not established by this simulator.

H uses EXP-046 X pulse duration/fidelity/loss as explicitly stated
Clifford proxy (4 ms), independent of motion; no microscopic
motional carrier sensitivity. MS recomputes EXP-046 two-ion channel
with the instantaneous pre-gate effective thermal nbar; adds heating
during the gate. Force-loop duration same reference 28.439 ms.
The per-ion thermal proxy neglects coherent correlations between
modes and off-resonant effects. Reports eta_RMS after diffusion and
fraction of MS gates with eta_RMS below .3. This is a conservative
heuristic, not a physical guarantee. Results outside it are flagged
and fidelity predictions therein are extrapolations, not evidence
of a valid gate. In nominal remote cooling, return transport is
enough to violate this screen in the default model. Compare
in-zone/optimized assumptions rather than discarding failed cases.

## Error accumulation and scalability metrics

For each simulated ion, account for idle storage vs active time,
moves, split/merge, cooling, gates and terminal readout. Post-readout
transport counts toward schedule and resources but no logical error;
reported final nbar is at readout. Known transport phase assumed
perfectly corrected; field dephasing uses single-site integrated
EXP-046 covariance. Idle uses amplitude damping coherence and
electronic survival; no correlated noise across waiting intervals.
During gate H/MS inherited conditional fidelity + survival converted
to uniform Pauli errors, losing coherent and nonunital details.
Spectator disturbance uses actual summed overlap fraction of each
gate with concurrent gates, as an independent Z probability
1-exp(-sin(angle/2)^2*overlap_load) per addressed ion.
This is neither a spatially calibrated crosstalk model nor coherent
multi-ion drive simulation. Mean gate-quality fields exclude parallel
disturbance unless explicitly suffixed with parallel proxy.

Two distinct metrics:
* product_Favg_spam_proxy = product of unconditional average
  fidelity proxies over operations and idle intervals, plus symmetric
  SPAM and parallel disturbance factors. Approximate independent
  error budget, NOT true circuit success probability. Store log
  product to avoid underflow. product_survival is product of all
  state-independent retention factors for the pre-readout computation.
* Monte Carlo Clifford Pauli frame propagation (linear memory in n
  per trial), independent uniform conditional Pauli faults and
  leakage abort of whole attempt. H and exp(i*pi*XX/4) symplectic
  propagation; leakage is counted as failure, not propagated through
  other data. Report whole-register identity probability and
  retention; optional SPAM probability that all separate synthetic
  preparation/assignment flips are absent. Readout probabilities
  of a real circuit are NOT computed, no physical shot data.
  A success is identity of residual Pauli frame, not a particular
  bitstring (stabilizer-equivalent Pauli errors could preserve an
  application state). Standard errors describe finite sampling
  only and zero observed successes do not imply zero underlying
  probability. Phase noise and leakage are resampled per event,
  not a persistent experimental trace. No error-correction applied
  to these data workloads.

Report wall-clock proxy, gate completion, peak simultaneous gates,
laser utilization, number of moves, ion transfers, edges/junctions
traversed, summed transport busy time (not critical-path overhead),
storage/active ion-seconds, thermal occupations, mean fidelities,
product and Monte Carlo diagnostics. Serial reference and speedup
use the exact same logical workload; different layouts can require
different transport paths. QEC resource estimates use EXP-047:
7 data + 1 reusable ancilla per logical block, 24 CX and 6 H per
block per syndrome round. All-block-parallel round time is a
hypothetical lower scheduling bound with unlimited routing/resources;
serial-block time is a simple reference, NOT compiled encoded QCCD
wall clock. For 32 logical qubits the estimate is 256 ions;
the 32-data-ion scheduling result is not equivalent to this.
No encoded threshold demonstration or 256-ion hardware claim.

## Files written

- scalability_summary.json: parameters, all cases, metrics, audits.
- scalability_metrics.csv: one row per size and policy.
- gate_motion_and_quality.csv: per-gate motion, slot, fidelity,
  overlap and LD checks.
- parallel_schedule_2/4/8/16/32.json: full default parallel traces.
- qec_resource_estimates.csv: logical block resource scaling.

EXP-049 will integrate digital, analogue, annealing, networking and EPC
handoff/reset/recooling resource accounting. EXP-050 consolidates
the simulator and explicitly identifies remaining experimental and
theoretical validation gaps.
