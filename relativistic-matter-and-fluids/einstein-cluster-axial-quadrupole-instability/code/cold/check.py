"""Replay the symbolic derivation and require five specified failures."""
import os
from pathlib import Path
import subprocess
import sys

home = Path(__file__).resolve().parent
env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
           VECLIB_MAXIMUM_THREADS="1")


def run(*extra):
    return subprocess.run([sys.executable, "-B", str(home/"derive.py"), *extra],
                          capture_output=True, text=True, env=env)


baseline = run()
if baseline.returncode or not baseline.stdout.endswith("ok exterior Regge-Wheeler equation\n"):
    raise SystemExit(baseline.stdout+baseline.stderr)
print(baseline.stdout, end="")
for label, expected in {
    "curl": "(1) xA Einstein, arbitrary H",
    "jet": "(2) radial momentum",
    "moment": "(3) angular Poisson bracket, both copies of L",
    "flux": "(4) mixed equation",
    "det": "(5) determinant",
}.items():
    probe = run("--mutate", label)
    failure = f"ValueError: {expected} failed, residual = "
    if probe.returncode == 0 or failure not in probe.stderr:
        raise SystemExit(f"unexpected control result for {label}\n{probe.stdout}{probe.stderr}")
    print("rejected", label, probe.stderr.split(failure)[-1].strip())

