#!/usr/bin/env python3
"""Replay algebra and numerical regressions. Optional interval and source checks run offline."""
import argparse
import os
from pathlib import Path
import subprocess
import sys

if not __debug__ or sys.flags.optimize:
    raise SystemExit("Run without -O or -OO. Assertions are required.")

ROOT = Path(__file__).resolve().parent
os.environ.update(dict.fromkeys(("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS",
    "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS",
    "BLIS_NUM_THREADS", "RAYON_NUM_THREADS"),"1"))
os.environ.update(PYTHONDONTWRITEBYTECODE="1", PYTHONHASHSEED="0")

def run(script, *args):
    print(f"\n--- {script} {' '.join(args)}".rstrip(), flush=True)
    subprocess.run([sys.executable,"-B",script,*args], cwd=ROOT, check=True)

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cover", action="store_true", help="regenerate the three Arb charts at both precisions")
    parser.add_argument("--native", action="store_true", help="use a C++20 compiler and FLINT headers for independent cell and stress checks")
    parser.add_argument("--lean-tables", action="store_true", help="compare integer and octree data in the sibling lean/KdsAll sources")
    args = parser.parse_args()
    import flint, mpmath, sympy
    print("Python",sys.version.split()[0],"SymPy",sympy.__version__,
          "python-flint",flint.__version__,"mpmath",mpmath.__version__,flush=True)
    run("modes/alternative.py")
    run("modes/event.py")
    run("modes/reexpand.py", *(["--lean-tables"] if args.lean_tables else []))
    if args.lean_tables:
        run("modes/tables.py")
    for stem in ("identities","currents","bridge_check","forms_check","resonance","tetrad"):
        run("modes/"+stem+".py")
    for stem in ("check","dual_number_kernel_check","static_jets","stationary_check","bounds_check"):
        run("kernel/"+stem+".py")
    run("anchors.py")
    run("cover/replay.py",*(["--cover"] if args.cover else []),*(["--native"] if args.native else []))
    print("PASS requested calculations. Analytic steps and Lean proof replay are separate.")

if __name__ == "__main__":
    main()
