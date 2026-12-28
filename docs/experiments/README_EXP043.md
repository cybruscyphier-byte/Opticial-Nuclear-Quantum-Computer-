# EXP-043 — EPC networking: two-sided local remote-entanglement migration

> **Archive note** · Use the [current installation guide](../../README.md#quick-start) for this combined repository. The original add-on commands and verification counts below are historical.

Implements Paul Nwekpa's separate EPC V3.0 networking concept:
given one already-established remote Bell pair, migrate both halves
to prepared local memories, preserving quantum correlation and
retiring consumed source roles. Neither migration nor classical
control establishes new remote entanglement. Compare matched
stationary storage, local transfer loss, common and site-specific
frequency noise, and finite local resource generation. No physical
network, optical hardware or laboratory performance claim.

## Run in PowerShell (existing repository root)

```powershell
Expand-Archive -LiteralPath "$HOME\Downloads\EXP-043-add-on.zip" -DestinationPath . -Force
..\.venv\Scripts\python.exe -m pytest tests/test_exp043_network_migration.py -v
..\.venv\Scripts\python.exe -m th229_qccd.exp043_network_migration
```

Or run run_exp043.ps1. CLI --trials (default 200), --seed (229),
--shots (500 synthetic sacrificial pairs per basis), --output-dir
(default results/EXP-043). JSON with parameters, platform details,
metrics, example schedules and certificate estimates; CSV per trial.
Requires EXP-021/022/024/025/026/018 existing dependencies.
Does not overwrite earlier experiments or require new libraries.

## Separate computing and networking memory platforms

The user's proposed reference network memory is a logical qubit in
two 171Yb+ ions with 138Ba+ sympathetic-coolant concept. Model as
one abstract logical qubit; no microscopic DFS Hamiltonian, gate,
ion trap or cooling channel. The user's 10.5-hour (37800 s) coherence
scenario is an assumed logical T2, not independently verified here,
and is not a T1. Reference relaxation rate assumed zero and
pure-dephasing rate 1/37800 s. Also test T2=1600 s as independent
sensitivity assumption, not an asserted measured coherence time.
The local reference interface is synthetic, not a thorium model:
20 ms attempt slot, .8 true herald probability, .001 false
herald probability, .99 local resource Werner fidelity, 10 ms
commit, .002 local depolarization, .001 per Pauli-bit error,
.001 postcommit erasure, half of false heralds modeled as valid
random outputs. Local resource memory uses the same reference
logical memory rate. No measured optical coupling or actual
two-ion DFS transfer has been established.

229Th3+ nuclear ground/isomer alternative uses user-proposed
1740 s T2 hypothesis, inherited nuclear T1=2019.773 s and
nonnegative pure dephasing 1/1740-1/(2*T1).
The alternative's LOCAL resource generation uses actual project
EXP-026/025 theoretical resource prior, raw Bell resource, local
Pauli-bit/depolarization/loss parameters, 55 ms generation slot
and inherited resource-memory rates (not a calibrated storage
interface). Reference-only local parameters are ignored for
thorium; output prints effective linker parameters. The separately
tested thorium computing architecture is unchanged. Comparing
these two exploratory cases is NOT a fair measured species ranking.

## Roles, local handoff and classical plane

EQCP: six logical memory roles reserved per endpoint as in original
design, Q1/Q2 initial resources, Q3/Q4 purification, Q5/Q6 reserve,
two role groups (Q1,Q3,Q5 and Q2,Q4,Q6). This module does NOT run
two-pair purification or route entanglement across those six
roles: next EXP-044 covers resource consumption/replenishment.
EQP: three operational logical memory roles per endpoint by
default, one distributed pair at a time, ring A1-B1 -> A2-B2 ->
A3-B3 -> A1-B1. Two additional abstract local Bell-interface
memory roles per endpoint, one spare local Bell pair at a time,
not counted in EQCP roles. Default logical role budget 6+3+2=11
per endpoint. Not a physical ion count; actual mapping/routing,
Bell measurement ancillas and communication optics uncosted.

EQCMP: abstract classical coordination, no cryptographic
authentication implementation. Default 10000 km separation,
assumed signal speed 2e8 m/s and 1 ms processing overhead.
One precommit round trip (two messages) then one postcommit
one-way completion/abort notification (one message), all
charged to memory time; no remote quantum transmission for
migration. This is an abstract fixed handshake, not a
packet-level reliable distributed transaction or atomic rollback.
The modeled schedule has shared logical coordination information;
actual asynchronous protocol, authentication, acknowledgements,
clock offsets and local herald signal timing remain open.
Initial remote entanglement generation, deployment transport,
loss and time are NOT simulated. Starting state is one previously
available Werner-type pair with F=.95 assumption.

Each cycle holds 600 s, then starts on-demand local preparation
in parallel at both endpoints, one spare pair per endpoint.
Herald label is latent; scheduler sees only birth timestamp,
not true/false label. Reserve only when both are ready and next
roles reset-ready, and resource age at predicted commit start
<=1 s. Expire too-old stock, wait at most 30 preparation/reset
slots per cycle (classical handshake time separately counted).
Local resource age at transfer includes preparation hold, wait,
precommit and commit, then resource consumed exactly once.
Both sides commit after precommit control. False herald may be
valid-dimensional maximally mixed output or flagged, independent
postcommit erasure may flag either. Abort on any flag, no retry
of consumed unknown remote halves. Precommit timeout consumes
neither current half: preserve existing pair subject to elapsed
memory noise, discard unused local resources and stop the planned
migration. Count retained pair separately from target delivery;
a valid-dimensional pair is not necessarily entangled. Reset
starts after successful local commit with assumed .1 s latency,
old roles may be reused only when ready. No actual reset
channel/crosstalk modeled. Local resource generation occurs
only at handoff, not throughout idle storage.

Independent ideal SWAP verification explicitly uses four
qubits ordered A_old,A_new,B_old,B_new, fresh local roles |0>,
permutes within each endpoint, returns old pair |00> and preserves
arbitrary input remote density state in new roles. Also test
local trace-preserving operation leaves far endpoint's marginal
unchanged (no signalling). No remote SWAP, superluminal
communication or new independent remote pair generation.

## Noise and metrics

Remote logical density propagated with independent amplitude
damping / Markov dephasing (EXP-025 exact memory factors).
Optional independent static Gaussian frequency offsets per
endpoint and role persist on role reuse. Optional common
Gaussian offset shared across endpoints and roles, fixed over
trial. Phase accumulates during holds and coordination; no reset
of earlier quantum error. Local transfer represented by local
Pauli channel from aged Bell weights. In independent-static and
common-static diagnostics use ideal interface to isolate noise.
Ideal case assumes error-free local interface and noise-free
logical memory but still charges schedule times.

Report full migration delivery probability, conditional pooled
Bell-state fidelity, negativity, purity, XX/YY/ZZ correlations,
unconditional Bell overlap (failures/unfinished requests score 0),
resource attempts, consumed resources, resets/reuses, classical
messages and mean complete/attempted wall duration separately.
Negativity of the pooled density state is distinct from mean
negativity of individual hidden realizations; report latter only
as diagnostic. A Bell fidelity >0.5 certifies entanglement for
the target witness, lower fidelity does not by itself prove
separability; negativity detects two-qubit NPT entanglement.
Stationary matched comparison uses identical wall time, site-0
offset and no transfer, only among completed migration schedules.
Paired differences and sampling SEM across those trials are
not device parameter uncertainty. Separate stationary hold-only
baseline over all trials holds the initial pair for the full
planned 3600 s with no migration or related overhead.

Statistical witness estimate: exact identity
F=(1+<XX>-<YY>+<ZZ>)/4. Generate independent binary outcomes
from the pooled conditional state, 500 hypothetical *independent
sacrificial copies per basis*, 1500 total, not the original
single pair. Hoeffding union bound lower F_hat - (3/4)
sqrt(2 log(6/alpha)/n) with alpha=.05. This is a synthetic
statistical test under iid assumption; no measured certification,
nor free production of those test copies. Purification, pair
replenishment and distributed gate/teleportation interface
workloads remain EXP-044.

## Default findings, 200 trials/seed 229

- Ideal migration: 100% completion and 100% conditional Bell
  fidelity; six handoffs, return to initial memory roles. One
  remote pair at start/end, zero long-distance quantum photons
  for handoff. Wall time 3601.092 s.
- Yb reference sensitivity: 97% completed requested migrations,
  conditional pooled Bell fidelity ~0.745917, unconditional
  overlap ~0.723539, negativity ~0.245917. Same-time stationary
  conditional fidelity ~0.869040. Synthetic 95%-bound witness
  lower F ~0.63021, above 0.5 for this assumed scenario.
- Independent static offset with ideal interface: pooled
  migrating fidelity ~0.545382 versus matched resident ~0.469333.
  This illustrative reduction of some correlated noise does
  not establish net architecture advantage. Synthetic witness
  lower bound below 0.5 for this sample.
- Common-static and Markov-only perfect-interface cases:
  migration exactly agrees with matched stationary storage,
  no automatic restoration of lost coherence.
- Thorium alternative: modeled full delivery ~96.5%, conditional
  Bell overlap ~0.427097 after six cycles. Pooled negativity
  numerically zero; model does not preserve usable target
  entanglement at that operating point. Not an experimental
  comparison.
- Weak link: frequent precommit timeouts and flagged loss;
  do not retry consumed state.

Next EXP-044: EQCP purification/resource consumption and
replenishment, classical control/routing and distributed
operation interface. EXP-050 simulation release target.
