"""Run the 50 experiment entry points in sequence from the repository root."""
from pathlib import Path
import os
import subprocess
import sys

ROOT = Path(__file__).resolve().parent

def main():
    modules = sorted((ROOT / "src" / "th229_qccd").glob("exp[0-9][0-9][0-9]_*.py"))
    expected = [f"exp{n:03d}" for n in range(1, 51)]
    if [m.stem.split("_", 1)[0] for m in modules] != expected:
        raise SystemExit("Expected exactly one module per experiment, EXP-001 through EXP-050.")
    env = dict(os.environ, MPLBACKEND="Agg", PYTHONUTF8="1", OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
    env["PYTHONPATH"] = str(ROOT / "src") + os.pathsep + env.get("PYTHONPATH", "")
    for module in modules:
        name = f"th229_qccd.{module.stem}"
        print(f"Running {name}", flush=True)
        options = {"cwd": ROOT, "env": env, "check": True}
        if 8 <= int(module.stem[3:6]) <= 13:
            folder = ROOT / "results" / module.stem[:6].upper().replace("EXP", "EXP-")
            folder.mkdir(parents=True, exist_ok=True)
            result = subprocess.run([sys.executable, "-m", name], **options,
                                    stdout=subprocess.PIPE, encoding="utf-8")
            (folder / "console.txt").write_text(result.stdout, encoding="utf-8")
            print(result.stdout)
        else:
            subprocess.run([sys.executable, "-m", name], **options)
    print("All 50 entry points completed. See results/EXP-050/release_audit.md.")

if __name__ == "__main__":
    main()
