import sys
from pathlib import Path
if not __debug__:
    raise RuntimeError("Run without -O. Assertions are required.")
ROOT = Path(__file__).resolve().parent
from flint import arb, acb, acb_mat, arb_mat, acb_series, acb_poly, ctx
