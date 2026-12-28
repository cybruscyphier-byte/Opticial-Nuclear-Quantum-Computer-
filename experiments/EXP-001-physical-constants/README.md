# EXP-001 — Physical constants and unit checks

## Objective
Reproduce the nuclear transition frequency and wavelength from a literature transition energy, and convert the reported isomer half-life into a decay constant and mean lifetime.

## Equations
`nu = E / h`  
`lambda = c / nu = h*c/E`  
`omega = 2*pi*nu`  
`Gamma = ln(2) / t_half`  
`tau_mean = 1/Gamma = t_half/ln(2)`

## Important interpretation
The half-life and mean lifetime describe isomer population decay under the conditions of the cited measurement. They do not alone determine the coherence time T2 of a chosen qubit transition.

## Inputs
The energy and half-life are literature inputs, not newly measured values. Their source and uncertainty are recorded in `data/reference/physical_parameters.csv`.

## Outputs
Run `python -m src.th229_qccd.exp001_constants`. Results are written to `results/EXP-001/derived_parameters.json`.
