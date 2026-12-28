# Th-229³⁺ QCCD Nuclear-Qubit Research

**Repository:** `thorium229-qccd-nuclear-qubit`  
**Version:** 0.1.1  
**Status:** Research scaffold; EXP-001 parameter calculation runs.

## Research question

Can a nuclear-state qubit based on triply ionized thorium-229 be modelled and evaluated for possible integration into a trapped-ion Quantum Charge-Coupled Device (QCCD) architecture? This repository distinguishes literature measurements, model assumptions, derived values, and future simulation results. It does not assume QCCD integration or computational superiority has been demonstrated.

## Physical system

The nuclear clock transition connects the `229gTh` ground state (nuclear spin `I_g = 5/2`) and `229mTh` isomeric state (`I_m = 3/2`). A computational qubit requires a specifically selected pair of hyperfine-Zeeman sublevels. That pair and its effective Hamiltonian must be defined before treating the system as a complete two-level qubit.

## Repository layout

```text
README.md
pyproject.toml              # installable Python package + pytest configuration
requirements.txt
docs/                       # research plan and Windows setup
data/reference/              # literature-derived inputs with provenance
data/raw/                    # immutable raw measurements
data/processed/              # processed datasets
experiments/                 # experiment protocols and assumptions
notebooks/                   # reproducible notebooks
src/th229_qccd/              # source package
tests/                       # automated tests
results/                     # derived outputs, not raw data
references/                  # bibliography
```

## Experiment sequence

| ID | Experiment | Status |
|---|---|---|
| EXP-001 | Physical constants and unit checks | Calculation runs; tests included |
| EXP-002 | Nuclear and hyperfine level structure | Planned |
| EXP-003 | Coherence and decoherence model | Planned |
| EXP-004 | Single-qubit control model | Planned |
| EXP-005 | Two-qubit interaction feasibility | Planned |
| EXP-006 | Motional dynamics | Planned |
| EXP-007 | QCCD transport compatibility | Planned |
| EXP-008 | Randomized benchmarking model | Planned |
| EXP-009 | Scaling and architecture-level evaluation | Planned |

## Windows setup (PowerShell)

Use the virtual environment's Python executable directly. This avoids the PowerShell script-activation policy entirely. From the repository root:

```powershell
py -3.13 -m venv .venv
.venv\Scripts\python.exe -m pip install --upgrade pip
.venv\Scripts\python.exe -m pip install -r requirements.txt
.venv\Scripts\python.exe -m th229_qccd.exp001_constants
.venv\Scripts\python.exe -m pytest -q
```

If `py` is unavailable, replace the first command with `python -m venv .venv`. If the virtual environment already exists, do not recreate it; use its `.venv\Scripts\python.exe`.

Optional activation for the current PowerShell window only:

```powershell
Set-ExecutionPolicy -Scope Process -ExecutionPolicy Bypass
.\.venv\Scripts\Activate.ps1
```

The process-scoped setting disappears when that PowerShell window closes. Do not weaken the machine-wide execution policy just for this project.

See [`docs/WINDOWS_SETUP.md`](docs/WINDOWS_SETUP.md) for troubleshooting and Git setup.

## Linux/macOS setup

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
pip install -r requirements.txt
python -m th229_qccd.exp001_constants
python -m pytest -q
```

## Run from JupyterLab

```powershell
.venv\Scripts\python.exe -m jupyter lab
```

## Reproducibility rules

1. Keep raw measurements separate and never overwrite them.
2. Record units, uncertainty, provenance, and access date for every parameter.
3. Label values as measured, literature-derived, calculated, or assumed.
4. Do not equate nuclear-isomer population half-life with the qubit `T1` or `T2`.
5. Compare against a specified reference under matched assumptions.
6. Do not claim superiority from a single metric.

## First experiment

`EXP-001` derives frequency, angular frequency, wavelength, population decay rate, and mean population lifetime from documented input values. It does not simulate qubit coherence or demonstrate qubit operation.

## Scope and limitations

This repository is a theoretical/computational scaffold, not a validated laboratory procedure, trap-electrode design, or experimental control sequence. QCCD integration remains a hypothesis to test.
