# EXP-044 — Integrated EPC networking operations

> **Archive note** · Use the [current installation guide](../../README.md#quick-start) for this combined repository. The original add-on commands and verification counts below are historical.

Paul Nwekpa's separate EPC EQCP/EQP/EQCMP architecture: finite remote
entanglement inventory, adaptive purification, direct and relay
routing, authenticated control demonstration, quantum teleportation
and distributed CNOT. Continues EXP-043 rather than replacing the
229Th3+ nuclear computing architecture. See COOLING_RESET_AUDIT_EXP044.md
for the requested thorium cooling / logical reset audit.

## Run (PowerShell, project root)

```powershell
Expand-Archive -LiteralPath "$HOME\Downloads\EXP-044-add-on.zip" -DestinationPath . -Force
..\.venv\Scripts\python.exe -m pytest tests/test_exp044_network_operations.py -v
..\.venv\Scripts\python.exe -m th229_qccd.exp044_network_operations
```

Alternate runner run_exp044.ps1. CLI --trials default 80, --seed
default 229, --output-dir default results/EXP-044. JSON includes
all parameters, per-case summaries, detailed example event trace,
delivery IDs, final inventory and role occupancy; CSV per trial.
No previous files overwritten or new dependencies. Requires
EXP-021/022/024/025/030/043 and their transitive modules.

## Platform and scope

Networking memory is the user's reference two-171Yb+ DFS logical
memory with 138Ba+ sympathetic coolant concept; abstract logical
Bell density parameters only. Default phenomenological T2=37800 s,
T1 relaxation rate 0; assumed reference scenario, not a measured
performance claim. 229Th3+ nuclear computing remains separate.
The network delivers abstract logical quantum operations; no
coherent transducer from Yb to Th, nuclear optical routing,
physical DFS encoder, cooling or gate calibration implemented.
EXP-043's local migration model is not replayed for every bank
operation here. Reserved EQCP roles are modeled as finite capacity,
EQP consumes prepared resources for an abstract task, EQCMP gates
operation commitment through classical authentication proxy.
Local routing from EQCP storage to EQP active memories is ideal;
physical swap overhead, reset, spectator disturbance and
network-to-compute transduction remain open.

## Physical resource generation and swapping

A and B endpoints and midpoint relay R; edge AB length L, AR/RB
each L/2. Direct, relay, hybrid and pre-distributed-only modes.
Synthetic effective single-path attempt true probability
p0*10^(-alpha*length_km/10), default p0=.8, alpha=.2 dB/km,
L=60 km. This is an illustrative loss model, not a calibrated
single- or two-photon optical interface, does not include detector
timing, dark counts, conversion or realistic repeater engineering.
False herald probability conditional on true failure .001; every
accepted false herald is modeled as valid-dimensional maximally
mixed resource (no separate nondestructive presence screen).
Raw true resource Werner fidelity .94, herald-conditioned mixture
recorded before use. Each actual generation attempt costs one
abstract quantum-link attempt; no remote entanglement from
classical communication. Fixed parallel generation slot uses
20 ms overhead plus round trip for full AB distance (conservative
for segment generation); one attempt per enabled edge with vacancy.
Resource generation does not overlap other scheduled operations.

Finite AB capacity 3, AR/RB capacity 2 each. Each stored pair
occupies one memory role at each relevant endpoint; peak A/B/R
<=6 EQCP logical memory roles. No exact implementation of the
original Q1-Q6 individual wiring or EQP transfer hardware; FIFO
not mandated, use age-model quality. Fresh herald available at
end of generation slot. Unique ID, edge, birth/version time,
modeled Bell weights and purification depth. State aging using
EXP-030 Bell-projected memory model; exact pure-dephasing fast
path cross-checked against inherited model. Actual state not
observed: known calibrated prior modeled as estimate and truth,
no hidden-label or estimation uncertainty sampled here.

Relay swapping consumes one distinct AR and RB pair, performs
ideal local Bell measurement at R, and applies classical Pauli
frame at endpoints. Bell-label XOR convolution, assumed
independent .002 Pauli-bit error and .005 depolarization. Swap
duration 10 ms plus midpoint-to-endpoint classical signal.
One output AB resource for two consumed links; cannot duplicate
pairs. Once depleted, new pairs require physical link attempts.
Expiration threshold 5 s since most recent logical resource
creation/update (not absolute physical ion age); quality
discard when saturated and unusable. Inventory equation checked
on every trial. Final inventory snapshot can contain a resource
whose expiration is checked at the next decision boundary.

## Purification

If no AB pair meets requested threshold (default .88 after
delivery time), consider all available AB pairs by known prior
quality, bounded to 3 purification rounds/depth. Compare EXP-030
bit- and phase-recurrence protocols; adaptive rule chooses
positive predicted gain times acceptance probability, greedy
one-step, no global optimality or hardware-calibrated gate
inputs. Reject round consumes both inputs; accepted round
consumes both and produces one new pair, with conditional
Bell weights including misclassified parity and local error.
Default EXP-030 reasoning used only as algorithm; explicit
Yb-reference synthetic Operation rates (.005 bilateral CNOT
error per endpoint, .001 basis error, .005 readout misclassification,
20 ms round), not transplanted as species measurements.
Charge 20 ms plus full AB round-trip for parity comparison.
No Bell-state measurement on the retained pair for quality;
estimated fidelity from model, verification samples covered
in EXP-043. After purification an updated logical label is born.

## EQCMP control / consumption

In-process HMAC-SHA256 demonstration over action, exact resource
IDs and monotonically increasing sequence number. HMAC tag
and sequence checked before consuming resources. Tampered
actions and replayed last accepted messages injected at 5%
each in fault sensitivity; rejections cost a generation slot
and do not consume the pair. Static public-in-source test key,
no external message transport, key exchange, production
security, authentication of optical outcomes, distributed
consensus, fault-resistant controller, PQC or QKD implementation.
Not a secure networking product. No live credentials.
Classical signal times charged in modeled operations. Time
cost on auth rejection is a synthetic proxy.

EQP consumes one AB pair per requested operation; alternate
single-qubit teleportation and two-qubit remote CNOT tasks.
Teleportation expected average fidelity (2*w_I+1)/3 assumes
ideal local Bell measurement and correction and resource errors
only. Remote CNOT uses explicit local CNOT, Z outcome on A-side
ancilla, X feedforward to B-side ancilla, local CNOT on B,
X measurement, Z feedforward to A. Four Kraus operators per
Bell-resource label constructed via independent four-qubit
basis propagation, tested trace preservation and arbitrary
input including entangling output. Average gate fidelity from
Kraus overlap against ideal CNOT, with additional assumed
output depolarization .005. These are not physical pulse
sequences. Teleportation one-way correction and remote CNOT
two-way sequential feedforward delays included, plus 10 ms
local delivery time proxy. No state transfer without classical
message, no free distributed gate. Every operation consumes
exactly one resource; no copying/rollback.

## Default cases and interpretation

80 independently seeded runs each: direct, relay, hybrid,
no purification, authenticated fault sensitivity, only
pre-distributed stock, 500 km long link, 40 km short link.
240 scheduling decisions maximum, request 5 deliveries.
Completion fraction counts fulfilled modeled requests, not
quantum fidelity. Report accepted deliveries, mean wall
duration, attempts, purification and swap inputs, quality
discards and accepted/rejected control, conditional average
Bell/task fidelities, delivery throughput proxy across
all attempts. Resource generation from pre-distributed-only
mode fixed zero; three initial pairs cannot meet five requests.
500 km example typically cannot deliver within finite decision
budget. This is illustrative finite loss/latency accounting,
not a conclusion about all physical repeaters.
See JSON for exact output. Default hybrid completes five jobs
in these samples and consumes actual generated pairs; no
claim of universal routing or purification gain. All optical
parameters, gate errors and timings remain assumed.

EXP-045: matched reference-ion performance comparison.
EXP-049 explicitly includes recooling, nuclear-state reset,
reuse and resource/shelving overhead integration, as described
in accompanying audit. EXP-050 is a simulation release target.
