# Reproducing the reference run

The consolidated tree contains the original 50 experiment modules and 50 corresponding pytest files. Its results directory includes a run of every module at the default settings. The command line, software tests and physics checks answer different questions.

| Verification | Evidence | Limit |
| --- | --- | --- |
| Package installation | A fresh Linux Python 3.12 virtual environment installed the project from requirements.txt. pip check reported no broken requirements. | Other operating systems and Python versions may use different dependency versions. |
| Tests | [pytest transcript](reference-tests.txt) | A passing assertion checks the encoded behavior. It cannot calibrate an assumed rate or verify physical hardware. |
| Simulation | [Experiment index](EXPERIMENTS.md) | Some experiments share assumed parameters or inherited channels. These are not 50 independent confirmations. |
| Result audit | [EXP-050 JSON](../results/EXP-050/release_audit.json) | Checks selected inequalities, schedules and traces. It does not verify every number. |

## Rebuild the evidence

Use a clean copy of the repository. Preserve the supplied results before regenerating them. The run writes to the same filenames and stops if a module exits with an error. All commands below use the repository root as the working directory.

### PowerShell

```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt -c docs/reference-versions.txt
.\.venv\Scripts\python.exe -m pip check
.\.venv\Scripts\python.exe -m pytest -q
.\.venv\Scripts\python.exe reproduce.py
.\.venv\Scripts\python.exe -m th229_qccd.exp050_release_audit --strict
```

### Linux or macOS

```bash
python3.12 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt -c docs/reference-versions.txt
.venv/bin/python -m pip check
.venv/bin/python -m pytest -q
.venv/bin/python reproduce.py
.venv/bin/python -m th229_qccd.exp050_release_audit --strict
```

The optional constraints record the direct dependencies in the clean verification environment. They are intended for Python 3.12 and do not pin every transitive dependency or native math library. The runner selects a headless plotting backend and requests a single OpenBLAS and OpenMP thread per process. It runs each module in a separate interpreter. Runtime and last-digit rounding can vary by machine.

## Reading the inventory

- EXP-001 stores [derived parameters](../results/EXP-001/derived_parameters.json). Its filename falls outside the summary convention.
- EXP-002–007 and EXP-014–049 produce 42 summaries in the expected format.
- The runner saves the terminal output from EXP-008–013 to the corresponding results folders as `console.txt`.
- EXP-050 reports 49 previous source/test pairs, eight core summaries and 42 parsed summaries. Its own source and tests are outside the input inventory.
- The audit reports software consistency independently of the chosen performance targets. The terms *modeled* and *partial* describe scope. Both allow unfavorable outcomes.

For byte comparisons, keep a copy of the original release_audit.json outside the output folder. Supply its path to `--baseline` on a subsequent audit and inspect `baseline_changes` in the resulting JSON. Line endings and dependency versions can change hashes even when the physical conclusions agree.

## Assembly notes

The baseline package and early add-ons were combined with the EXP-003 population fix followed by its direction fix, the QuTiP-compatible EXP-007, EXP-010 corrected v2 and EXP-013 corrected. The remaining source and test files came from the corresponding EXP-014–050 add-ons. The consolidation leaves their numerical implementations and tests intact.

The original notes for EXP-001–007 are in [experiments](../experiments/). Later notes appear under [docs/experiments](experiments/). The [history folder](history/) records older research plans, installation assumptions and corrections. Historical notes may mention a partial checkout, individual ZIP installations and launchers. The consolidated runner replaces the individual PowerShell launchers. The current test count is recorded above. The combined documentation uses the proposal's original name, Entangled Processor Chip, throughout the new overview. The citation file uses collective software credit and the package version. The supplied license text has been preserved.

The results are simulated data. Published anchors, assumed noise coefficients, and outputs of a model have different evidential weight. In particular, the measured nuclear population lifetime does not establish the attainable gate error, active coherence time or network interface efficiency.
