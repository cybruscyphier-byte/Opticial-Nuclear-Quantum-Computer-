# EXP-005 — Nuclear-transition drive and Rabi dynamics

## Objective
Model coherent population transfer between the selected effective nuclear-ground and nuclear-isomer states under a resonant or detuned drive.

## Literature anchor
Campbell et al., *Physical Review Letters* 108, 120802 (2012), arXiv:1110.2490, state that assuming a lower estimate of `0.2 mu_N` for the clock-transition matrix element, a continuous-wave laser intensity of `10 mW/cm^2` would induce a clock Rabi frequency of approximately `1 Hz`.

This is a theoretical estimate, not a measured Rabi frequency. This code explicitly interprets the quoted `1 Hz` as cyclic frequency `f_R = Omega/(2*pi)`. The angular Rabi frequency is therefore `Omega=2*pi*f_R`. This convention must be revisited if a source-specific convention or improved transition matrix element becomes available.

## Effective basis
- `|0>` = selected 229gTh3+ nuclear-ground-state component.
- `|1>` = selected 229mTh3+ nuclear-isomer component.

The chosen clock-candidate stretched-state pair is discussed in EXP-004. The drive model here is an effective two-level model; it does not calculate the full nuclear reduced matrix element or polarization-specific angular factors.

## Hamiltonian
In the rotating frame:
\[
H_{\mathrm{rot}}/\hbar = \frac{\Omega}{2}\sigma_x + \frac{\Delta}{2}\sigma_z,
\]
where `Omega=2*pi*f_R` and `Delta=2*pi*delta`, with `f_R` and detuning `delta` in cycles per second.

For an initial ground state and no decoherence:
\[
P_1(t) =
\frac{f_R^2}{f_R^2+\delta^2}
\sin^2\left(\pi t\sqrt{f_R^2+\delta^2}\right).
\]

On resonance:
\[
P_1(t)=\sin^2(\pi f_R t), \qquad t_\pi=\frac{1}{2f_R}.
\]

## Intensity sensitivity
For fixed transition moment and polarization, Rabi frequency scales as the square root of intensity:
`f_R(I)=f_ref*sqrt(I/I_ref)`.
The code uses `f_ref=1 Hz` at `I_ref=10 mW/cm^2` as the Campbell 2012 theoretical anchor. The 1, 10 and 100 mW/cm² values are scaled sensitivity scenarios, not measured operating points.

## Decay
The QuTiP model includes the isomer-to-ground amplitude-damping channel, using `T1 = t_half/ln(2)` from the 1400 s central isomer half-life. Pure dephasing is omitted in this first driven-control experiment to isolate Rabi dynamics; EXP-003 treats phenomenological dephasing separately.

## Run
From the repository root:
```powershell
..\.venv\Scripts\python.exe -m th229_qccd.exp005_rabi
..\.venv\Scripts\python.exe -m pytest -q
```

## Outputs
- `results/EXP-005/rabi_summary.json`
- `results/EXP-005/rabi_traces.csv`
- `results/EXP-005/rabi_oscillations.png`

## Limitations
This does not establish a measured Rabi rate, determine a hyperfine-resolved M1 matrix element, optimize probe polarization, simulate the laser spectrum, calculate motional sidebands, estimate gate fidelity, or establish QCCD compatibility.
