"""Use python-flint installed in the active environment."""
import flint
assert flint.__version__ == '0.9.0'
flint.ctx.prec = 448
