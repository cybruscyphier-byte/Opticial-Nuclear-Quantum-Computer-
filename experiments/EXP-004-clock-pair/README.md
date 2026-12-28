# EXP-004 — Candidate stretched-state hyperfine pair and Zeeman symmetry

## Objective
Identify a literature-proposed hyperfine-state pair in the 5f 2F5/2 electronic ground level and quantify the first-order Zeeman symmetry of its two stretched-state branches.

## Candidate states
Ground branch:
`229gTh3+ |5f 2F5/2, I=5/2; F=5, mF=+/-5>`

Isomer branch:
`229mTh3+ |5f 2F5/2, I=3/2; F=4, mF=+/-4>`

Campbell et al. (2012) proposed transitions between these stretched states. Averaging the opposite-sign branches forms a “virtual clock transition”. The branches are distinct transitions; neither branch individually is first-order field-insensitive.

## Hyperfine offset
Using project values:
- Ground `5f 2F5/2`: A=82.0(2) MHz, B=2270.3(1.8) MHz (measured; Zitzer et al. 2025).
- Isomer `5f 2F5/2`: A and B are ratio-transferred estimates from measured 6d ratios (not direct 5f measurements).

The line offset relative to nuclear hyperfine centres is:
`delta_nu_hfs = E_hfs(isomer,F=4)/h - E_hfs(ground,F=5)/h`.

## First-order Zeeman approximation
Campbell et al. (2012) estimated opposite differential slopes of about `+/- 4 kHz/mT` for the two clock branches:
`delta_nu_plus = +k B`
`delta_nu_minus = -k B`

For equal field at both alternating probes:
`(delta_nu_plus + delta_nu_minus)/2 = 0`.

If the field differs between the two measurements:
`delta_nu_average = k*(B_plus - B_minus)/2`.

The coefficient is a theoretical estimate from the clock proposal, not a newly measured parameter.

## Run
From repository root:
```powershell
..\.venv\Scripts\python.exe -m th229_qccd.exp004_clock_pair
..\.venv\Scripts\python.exe -m pytest -q
```

## Outputs
- `results/EXP-004/candidate_pair_summary.json`
- `results/EXP-004/zeeman_branch_sweep.csv`
- `results/EXP-004/zeeman_branch_sweep.png`

## Limits
This experiment does not calculate the nuclear M1 matrix element, Rabi frequency, laser coupling, state readout, gate fidelity, or QCCD compatibility. The virtual clock average is a metrological construct; a computational-qubit control protocol still must decide how the two branches are prepared, addressed, measured and used.
