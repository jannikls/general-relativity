import sys
if not __debug__: raise RuntimeError('Optimized mode forbidden')
sys.dont_write_bytecode=True
from balls import B,ctx,flint
if __name__=='__main__':
    case=sys.argv[1]
    if case=='radiation':
        import radiation as r
        sol=r.background(r.y,142,'1e-74')
        assert all(v.rad()<B('1e-120') for v in sol)
        r.spectrum(sol)
        r.spectrum(sol,True)
    elif case=='node':
        import node
        node.certify([B(s).mid() for s in node.seed])
    elif case=='visibility':
        import visibility
        visibility.certify([B(s).mid() for s in visibility.seed])
    elif case=='stars':
        import stars
        stars.certify()
    else: raise ValueError(case)
    print(case,'PASS',ctx.prec,'bits','python-flint',flint.__version__)
