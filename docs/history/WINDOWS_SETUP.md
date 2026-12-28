# Windows setup and troubleshooting

## Issue: PowerShell says scripts are disabled

This blocks `Activate.ps1`; it does not mean the virtual environment is broken. Easiest solution: do not activate it. Invoke the venv interpreter explicitly:

```powershell
.venv\Scripts\python.exe -m pip install --upgrade pip
.venv\Scripts\python.exe -m pip install -r requirements.txt
.venv\Scripts\python.exe -m pytest -q
```

Optional activation for only the current PowerShell process:

```powershell
Set-ExecutionPolicy -Scope Process -ExecutionPolicy Bypass
.\.venv\Scripts\Activate.ps1
```

## Issue: packages appear installed globally

If activation failed and you then ran `python -m pip` or `pip`, those commands may have used system Python. Verify the environment interpreter and pip:

```powershell
.venv\Scripts\python.exe -c "import sys; print(sys.executable)"
.venv\Scripts\python.exe -m pip --version
```

Both paths should point inside this repository's `.venv` directory. Install dependencies using that exact interpreter.

## Issue: pytest cannot import `src`

The code uses a standard Python `src` layout. The import name is `th229_qccd`, not `src.th229_qccd`. This repository's `pyproject.toml` configures pytest to add `src` to the import path. Use:

```powershell
.venv\Scripts\python.exe -m pip install -e .[dev]
.venv\Scripts\python.exe -m pytest -q
```

Using `python -m pytest` also ensures the selected interpreter runs pytest.

## Issue: `git` is not recognized

Git is not installed or is not on PATH. Install Git for Windows (https://git-scm.com/download/win), or install GitHub Desktop (https://desktop.github.com/). After installation, close and reopen PowerShell, then run:

```powershell
git --version
```

If using Windows Package Manager, this command may be available:

```powershell
winget install --id Git.Git -e --source winget
```

## Publish to GitHub

First create the GitHub repository. If you intend to push this local project as the initial commit, create the remote repository empty (do not pre-add a README, licence, or .gitignore). Then, from this project folder, run each command separately:

```powershell
git init
git add .
git commit -m "Initialise Th-229 QCCD research scaffold"
git branch -M main
git remote add origin https://github.com/cybruscyphier-byte/thorium229-qccd-nuclear-qubit.git
git push -u origin main
```

If Git says the remote already has commits, stop and reconcile the histories rather than force-pushing.
