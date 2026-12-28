# EXP-046 — Correlated environmental noise and uncertainty

> **Archive note** · Use the [current installation guide](../../README.md#quick-start) for this combined repository. The original add-on commands and verification counts below are historical.

Computing species: **229Th3+**. Logical basis is nuclear ground/isomer,
with the active electronic control and hypothetical storage models
from EXP-018/019/045. This is a phenomenological robustness experiment,
not a microscopic susceptibility calculation or hardware measurement.

## Run (Windows PowerShell in project root)

```powershell
Expand-Archive -LiteralPath "$HOME\Downloads\EXP-046-add-on.zip" -DestinationPath . -Force
..\.venv\Scripts\python.exe -m pytest tests/test_exp046_environmental_noise.py -v
..\.venv\Scripts\python.exe -m th229_qccd.exp046_environmental_noise
```

Alternative: `run_exp046.ps1`. CLI optional `--samples 256 --seed 229
--output-dir results/EXP-046`. Requires EXP-045 and its transitive
dependencies EXP-018/021/022/037/039. No new user dependencies.
No previous modules, tests or README are overwritten.

## Physical inputs and model boundaries

The half-life anchor 1400 s (reported bounds 1100–2000 s) is inherited
from EXP-045 and its cited 229Th3+ lifetime study (Nature 2024,
DOI 10.1038/s41586-024-07296-1). Intrinsic T1 = half-life / ln(2).
The additional field/temperature susceptibility model is **invented
for sensitivity analysis**, not a claim that fields change nuclear T1
according to these coefficients:

```
gamma = ln(2)/half_life *
        [1 + a_B*((B_bias/10uT)^2+(B_rms/10uT)^2)
           + a_T*(T_ambient/300K - 1)^2]
```

Mean-square bias/fluctuation proxy only; stochastic relaxation rate
fluctuations, microscopic nuclear/electronic coupling, static Stark
curvature, hyperfine-resolved calibration and temperature dependence
are not known from this simulator. The assumed active 7S loss rates
and scattering are inherited from EXP-045, with a tunable multiplier.
Storage removes active electronic loss only; it does not establish
a physical write/read or rejuvenation procedure.

Ambient device temperature and cooled mode temperature are separate.
Mode temperature determines nbar = 1/(exp(h*f/(k_B*T_mode))-1).
Ambient temperature enters an illustrative heating power law
hdot(T)=hdot(300K)*(T/300K)^alpha; alpha is uncertain, not fitted.
Trap frequency affects the wave packet and pulse time, and the separate
MS detuning parameter represents residual detuning error.
Same prescribed QCCD shuttle and cooling reservoir as EXP-045.
Internal decoherence and leakage during transport are included using
an independent phase-corrected single-ion channel, not electrode or
coolant dynamics; no quantum information is refreshed by recooling.

## Correlation and time dependence

Two equal sites have zero-mean static Gaussian magnetic field,
stationary Ornstein–Uhlenbeck electric and laser reference fluctuations,
and a Markov pure dephasing term. Each source has its own pairwise
spatial correlation rho in [-1,1]. Distinct sources are independent;
no cross-correlation between magnetic/electric noise components.
RMS frequency proxies = abs(sensitivity)*field RMS, in ordinary Hz.
For an ideal Ramsey or Hahn-echo filter function, the integrated
phase covariance (rad^2) is

```
C(t) = sum_j Var(phi_j(t)) * [[1,rho_j],[rho_j,1]]
       + 2*gamma_phi*t*[[1,rho_markov],[rho_markov,1]]
```

EXP-018 exact static/OU filter integrals are reused. Hahn echo ideal
instantaneous pi pulse removes static phase but not OU or Markov
noise. Common-mode phase is explicitly retained for even Bell
coherence |00><11|, with phase sensitivity (1,1); odd Bell
coherence |01><10| has sensitivity (1,-1). Magnitudes include
nuclear relaxation and optionally active electronic erasure.
Perfect common mode cancels dephasing of the odd coherence only,
not amplitude damping nor control/storage conversion errors.
Echo traces report the magnitude of the off-diagonal envelope,
not population after the echo pulse: the independently listed
isomer population is free decay without a pulse.

Repeated idle phase compares one continuous correlated process to
independent resampling per equal 10 ms interval (equivalent to a
linear-variance model at the interval boundaries). Static phase
variance grows as total time squared, white as total time; OU
crosses over. This is an analytical persistent phase comparison,
not randomized benchmarking under a fully correlated driven sequence.

## Operation channels

* Finite X pulse: average constant-detuning Hamiltonian using 9-point
  Gauss-Hermite quadrature, with variance of time-averaged frequency
  during the pulse. Include deterministic pulse-area error and bias.
  Apply Markov dephasing, amplitude damping and active loss afterward.
  Not exact driven OU dynamics or full multilevel EB Lindblad simulation.
* MS gate: reuse EXP-045 one-mode Gaussian spin-motion channel with
  heating, trap frequency, two-tone electronic/scattering erasure and
  residual MS detuning. Add the PSD Gaussian correlated phase channel
  after the gate, deterministic magnetic bias and residual ZZ interaction.
  Independent amplitude damping is inherited. Phase noise during force,
  off-resonant spectator modes and microscopic coupling not solved.
* Simultaneous X: independent local X channels plus residual ZZ and
  one-sided dephasing contrast, a spectator/readout-disturbance proxy.
  Does NOT model common field noise during the simultaneous pulses or
  a physical measurement instrument.
* Trace-nonincreasing channels exclude leaked states; unconditional
  average gate fidelity counts leakage as failure. Report logical
  survival and conditional fidelity separately. No postselection
  advantage is claimed.
* MS thermal validity indicator eta_RMS < 0.3 after diffusion is a
  conservative heuristic; not a guarantee of model validity.
  Out-of-screen predictions remain visible but should not be interpreted
  as calibrated performance. Both all-sample and screen-passing
  summaries are available.

## Uncertainty, reproducibility, stress

26 input ranges are stored in BOUNDS in the module and in the output
JSON. These include reported half-life endpoints, illustrative ambient
and mode temperatures, field RMS/susceptibility, correlations,
correlation times, Markov rate, additional relaxation weights, heating,
trap frequency, detuning, pulse-area error, crosstalk and control loss.
Each is sampled independently in a stratified Latin hypercube with
uniform marginals, except derived quantities share temperature,
mass, and field inputs through the model. These are deliberately
chosen numerical ranges, NOT calibrated distributions, probability
intervals or equally plausible hardware settings.

Report empirical minimum, 5th/50th/95th percentiles, maximum, mean
and sample indices for all metrics. The same draws underlie every
metric. These are sensitivity quantiles, not experimental confidence
intervals. Spearman rank correlations are screening associations,
not causal attributions or global variance decomposition. Endpoint
one-at-a-time sweeps hold other inputs nominal. Named quiet and
stress cases and spatial-correlation controls supplement the random
sample; the named stress case and minimum observed value are not
certified worst-case bounds. Yield (X >= 0.95, MS >= 0.90 plus LD
screen) is an illustrative joint threshold fraction, not a physical
yield prediction. It is deliberately not used as a pass/fail software
test. All settings, RNG seed and samples are recorded.

Outputs in results/EXP-046:
- environment_summary.json: nominal/settings, case metrics, ranges,
  sensitivity quantiles, model-screen fraction, thresholds, seed.
- uncertainty_samples.csv: all inputs and responses, one row per draw.
- rank_sensitivity.csv: Spearman correlations.
- one_at_a_time.csv: two endpoints of each input.
- long_duration_coherence.csv: active/hypothetical storage, ideal
  Ramsey/echo coherence through 7200 s and free decay population.
- persistent_phase.csv: phase covariance with continuous/resampled noise.

## Next

EXP-047: logical gates, syndrome cycles and comparison of physical and
logical error under leakage and noise. EXP-048: scalable multi-zone
QCCD scheduling and parallel gates. EXP-049: integrated workloads,
EPC resources, cooling and state reset. EXP-050: consolidated
verification and explicit unresolved physical risks. This experiment
does not establish hardware coherence time, fault tolerance, a
species advantage, or any experimental calibration.
