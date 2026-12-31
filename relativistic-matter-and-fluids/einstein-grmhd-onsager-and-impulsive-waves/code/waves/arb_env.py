import flint
if flint.__version__ != '0.9.0':
    raise RuntimeError('Install python-flint 0.9.0 for the recorded enclosures')
flint.ctx.prec=400
flint.ctx.threads=1
arb=flint.arb
