"""Replay all exact tensor identities with one local Python interpreter."""
import os
for name in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[name] = "1"

from pathlib import Path
import runpy
import sys
if sys.flags.optimize:
    raise RuntimeError("unoptimized Python required")
sys.dont_write_bytecode = True
for stem in ("jets","principal","normal","geometry","carter","charts"):
    runpy.run_path(str(Path(__file__).with_name(stem+".py")))
print("PASS kernel algebra")
