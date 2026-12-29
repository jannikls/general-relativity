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
        trial=[B(v)+B(0,'1e-119') for v in open('fluid/centre.txt')]
        assert len(trial)==3 and all(a.contains_interior(b) for a,b in zip(trial,sol))
        print('export input inclusion PASS',flush=True)
