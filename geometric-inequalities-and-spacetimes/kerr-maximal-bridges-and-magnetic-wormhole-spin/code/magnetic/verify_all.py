"""Reproduce the two calculation modules and check their assertion guards."""
if not __debug__:
    raise RuntimeError("Assertions are required. Remove -O / PYTHONOPTIMIZE.")
from pathlib import Path
import subprocess
import sys
import sympy
import numpy
import scipy
import axial_l1_solve
import order_chi2_binding


def main():
    print("Python",sys.version.split()[0],"SymPy",sympy.__version__,
          "NumPy",numpy.__version__,"SciPy",scipy.__version__)
    for name in (__file__,axial_l1_solve.__file__,order_chi2_binding.__file__):
        run = subprocess.run([sys.executable,"-B","-O",str(Path(name).resolve())],
                             capture_output=True,text=True,timeout=10)
        assert run.returncode!=0 and "Assertions are required" in run.stderr
    axial_l1_solve.main()
    order_chi2_binding.main()
    print("All checks passed for the stated models.")


if __name__ == "__main__":
    main()
