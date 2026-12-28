# Thorium-229 nuclear qubits in a QCCD

**Can moving a quantum state between trapped ions preserve a computation longer than leaving it on one carrier?**

This Python research simulator studies that question for the nuclear ground and isomer states of triply charged thorium-229 (²²⁹Th³⁺). It connects models of nuclear control and ion motion to a quantum charge-coupled device (QCCD), where ions move between storage, computation and measurement zones.

[Quick start](#quick-start) · [Architecture](#architecture) · [Results](#results) · [Experiment map](#experiment-map) · [Open questions](#open-questions)

> **Reference run** · 50 experiments completed · 2,928 tests passed · 25 consistency checks passed.
>
> The nominal models show substantial loss during control and handoff. Hardware operation, logical error suppression and an advantage for rolling transfer remain unproven.

<!-- VIDEO: When the narrated walkthrough is available, insert a linked preview here. Keep the text quick start accessible without video. -->

## Quick start

Use Python 3.12 or later. The reference run used Python 3.12.16 on Linux. Run the commands from the directory containing [pyproject.toml](pyproject.toml). The first example calculates the nuclear reference parameters. The second compares rolling transfer with stationary storage in an integrated two-ion workload.

**Windows · PowerShell**

```powershell
py -3 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe -m th229_qccd.exp001_constants
.\.venv\Scripts\python.exe -m th229_qccd.exp049_integrated_workflows
```

**Linux · macOS**

```bash
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -m th229_qccd.exp001_constants
.venv/bin/python -m th229_qccd.exp049_integrated_workflows
```

If you already installed the project, use that environment's interpreter. For an environment one directory above the project, the PowerShell path is `..\.venv\Scripts\python.exe`.

Open [the workflow trials](results/EXP-049/workflow_trials.csv) and compare `epc_direct` with `stationary_direct`. The [JSON summary](results/EXP-049/integrated_workflow_summary.json) records configurations and an example event trace for each scenario.

### Verify the run

Run these from the same project directory. On Windows, replace `.venv/bin/python` with `.\.venv\Scripts\python.exe`.

```bash
.venv/bin/python -m pytest -q
.venv/bin/python -m th229_qccd.exp050_release_audit
```

The tests exercise the software. EXP-050 reads saved outputs and writes a [human-readable audit](results/EXP-050/release_audit.md), [machine-readable report](results/EXP-050/release_audit.json) and [eight CSV tables](results/EXP-050/). It does **not** rerun earlier experiments. Rerunning a module replaces its generated files, so preserve any baseline you want to compare.

## Architecture

### Nuclear encoding and control

The logical basis uses the nuclear ground state $|0\rangle$ and the low-energy isomer $|1\rangle$ of ²²⁹Th³⁺. Electronic and hyperfine quantum numbers specify how a particular model addresses those states. EXP-004 examines stretched sublevels in the 5f manifold. EXP-009–014 investigate a separate two-colour electron-bridge pathway through 7S and 7P electronic levels. The model leaves the physical mapping between the control and storage manifolds open.

The project uses a transition energy of approximately **8.356 eV**, equivalent to **148.38 nm**. The measured ion half-life of 1,400 s gives an exponential population lifetime of approximately 2,020 s. During control, a qubit can lose phase coherence or leave the computational subspace much sooner. The 29-minute coherence time in the original EPC proposal remains a design assumption.

### Entangled Processor Chip

Paul Nwekpa's **Entangled Processor Chip (EPC)** proposal divides a computation into segments. A prepared memory receives the current quantum state, including its correlations with the rest of the register. The vacated carrier can then be reset and reused.

```mermaid
flowchart LR
    A["Carrier A<br/>Run segment 1"] --> T{"Commit<br/>handoff"}
    R["Prepared B<br/>Bell resources"] --> T
    T -->|Success| B["Carrier B<br/>Run segment 2"]
    T -->|Failed after commit| F["Record loss"]
    T -.-> M["Retire A<br/>Reset and cool"]
    M --> P["Ready pool"]
    P -.->|Next handoff| R
```

A committed handoff consumes the source state. A failed transfer after that point cannot be undone by restoring a saved copy. **Motional cooling** lowers vibrational excitation. **Nuclear reset** prepares a known state and destroys the old information. A successful handoff carries existing state errors forward.

The networking studies use a separate reference memory based on ¹⁷¹Yb⁺. The integrated model makes the hypothetical thorium-to-network interface explicit and includes a case where that interface is unavailable.

## Results

### Where the two-ion gate loses fidelity

In [EXP-046](results/EXP-046/environment_summary.json), the nominal Mølmer–Sørensen gate lasts **28.44 ms**. The model retains **51.21%** of the population in the computational subspace. Its conditional fidelity is **88.82%**, giving **45.48%** unconditional fidelity. Improving the quality of surviving states alone cannot recover the lost population.

| Nominal model quantity | Result | Interpretation |
| --- | ---: | --- |
| Active Ramsey / Hahn echo decay time | 0.166 / 0.427 s | Time to 1/e of initial contrast |
| Single-qubit X gate | 97.31% | Unconditional average fidelity |
| Two-qubit Mølmer–Sørensen gate | 45.48% | Unconditional average fidelity |
| Phase-corrected transport | 99.68% | One prescribed movement and cooling model |
| Encoded / time-matched uncoded joint failure | 100% / 100% | EXP-047 nominal sample, three rounds |
| 32-ion parallel speedup | 1.67× | EXP-048 simulated schedule time ratio |

In the nominal 32-ion schedule, **none** of the entangling operations passed the model's Lamb–Dicke validity check. The timing comparison remains useful, but gate-quality estimates in that regime need a more complete motional model.

### Does rolling handoff help?

[EXP-049](src/th229_qccd/exp049_integrated_workflows.py) alternates digital–analogue and annealing jobs. Each scenario uses 24 trials of four jobs with starting seed 229. The stationary comparison runs the same logical sequence without local transfers.

| Scenario | Jobs completed | Mean survival | Mean unconditional fidelity |
| --- | ---: | ---: | ---: |
| Stationary, direct cooling | 92.71% | 5.73% | 3.33% |
| Rolling EPC, direct cooling | 83.33% | 2.74% | 1.48% |
| Rolling EPC, sympathetic cooling model | 84.38% | 3.40% | 1.82% |
| Ideal EPC control | 100% | 100% | 100% |

**The stationary case performed better under these assumptions.** Completion tracks whether the protocol reached readout. Survival tracks population remaining in the logical subspace. Unconditional fidelity measures overlap with the ideal output and assigns zero to aborted jobs. The ideal case checks that error-free transfer reproduces the target state.

See [uncertainty estimates](results/EXP-050/uncertainty.csv) for simulation sampling errors and assumed parameter ranges. The [matched ⁴⁰Ca⁺ comparison](results/EXP-050/performance_comparison.csv) separates equal-duration and illustrative native-speed scenarios. The two species have yet to be compared in a matched hardware experiment.

## Experiment map

| Experiments | Research question | Start with |
| --- | --- | --- |
| 001–007 | How do energy, hyperfine structure, damping and motion set the initial conditions? | [Constants](src/th229_qccd/exp001_constants.py) · [Cooling](src/th229_qccd/exp007_cooling.py) |
| 008–015 | How do beam geometry, polarization, two-photon drive and spontaneous emission affect control? | [Resonance](src/th229_qccd/exp010_resonance.py) · [Branching](src/th229_qccd/exp014_branching.py) |
| 016–022 | How accurately can a state be prepared, stored, measured and entangled? | [Readout](src/th229_qccd/exp016_spam.py) · [Entanglement](src/th229_qccd/exp022_entanglement.py) |
| 023–030 | What do emission, reception, heralding and purification cost? | [Teleportation](src/th229_qccd/exp025_teleportation.py) · [Resource bank](src/th229_qccd/exp026_resource_bank.py) |
| 031–036 | How do code choice, repeated syndrome extraction and scheduling affect retention? | [Flag ancillas](src/th229_qccd/exp034_flag_ancilla.py) |
| 037–040 | How do shuttling, splitting, merging and rolling handoff affect a circuit? | [Junction transport](src/th229_qccd/exp038_chain_junction.py) · [Benchmarking](src/th229_qccd/exp039_advanced_rb.py) |
| 041–044 | Can the same architecture support analogue dynamics, annealing and networking? | [Analogue](src/th229_qccd/exp041_analog.py) · [Annealing](src/th229_qccd/exp042_annealing.py) · [Network](src/th229_qccd/exp044_network_operations.py) |
| 045–050 | Which assumptions dominate the comparison, and what remains unverified? | [Error correction](src/th229_qccd/exp047_logical_qec.py) · [Scaling](src/th229_qccd/exp048_qccd_scalability.py) · [Audit](src/th229_qccd/exp050_release_audit.py) |

Each experiment has a Python module in [src/th229_qccd](src/th229_qccd/) and a corresponding file in [tests](tests/). The [experiment inventory](results/EXP-050/experiment_inventory.csv) lists the 49 inputs to the final audit. It recognizes 42 summaries. EXP-001 writes [derived_parameters.json](results/EXP-001/derived_parameters.json), while EXP-008–013 report their results in the terminal.

## Open questions

The [verification checklist](results/EXP-050/checklist_coverage.csv) covers all 12 original sections and four additional workstreams. EXP-050 classifies **8 of 27 grouped requirements as modeled and 19 as partial**. All 25 consistency checks passed. Of the seven [illustrative performance targets](results/EXP-050/readiness_checks.csv), only phase-corrected transport met its target.

1. **Reduce two-ion loss.** At fixed gate duration, the [loss budget](results/EXP-050/leakage_budget.csv) requires about a 67-fold reduction in the assumed independent per-ion loss rate to reach 99% survival. Phase and motion errors would still affect fidelity.
2. **Test recooling where gates occur.** EXP-048 already compares in-zone and remote cooling. Isolate the return-trip heating, then check the predicted benefit with a model that resolves the motion.
3. **Repeat the encoded comparison.** Include syndrome measurement, idle time, leakage, replacement and recovery. The baseline shows no logical error suppression.
4. **Validate the interfaces.** The [experimental validation plan](results/EXP-050/hardware_validation_plan.csv) identifies the measurements needed for nuclear preparation, optical control, storage, transfer, readout and networking.

## Sources and attribution

- [Yamaguchi et al., *Nature* (2024)](https://doi.org/10.1038/s41586-024-07296-1) — isomer half-life in isolated ²²⁹Th³⁺.
- [Zhang et al., *Nature* (2024)](https://doi.org/10.1038/s41586-024-07839-6) — transition-frequency reference measured in a crystal host. The computing model uses trapped ions.
- [Zaheer et al., *Physical Review A* (2025)](https://doi.org/10.1103/PhysRevA.111.012601) — proposed two-photon spectroscopy and control estimates.
- [Yu, Li and She, *Chinese Physics B* (2026)](https://doi.org/10.1088/1674-1056/ae0016) — predicted electron-bridge transition frequencies.

**EPC architecture concept** · Paul Nwekpa  
**Software** · [Citation metadata](CITATION.cff) · [License](LICENSE)

When citing a result, include the Git commit, experiment ID, scenario, seed and relevant output file. This keeps a simulated result traceable to its assumptions.
