import sys
if sys.flags.optimize:
    raise SystemExit("Verification requires unoptimized Python. Refusing -O and -OO.")
from modes import mode
import numpy as np
def scan(N):
    for name,Q,s in [('soft',np.r_[np.arange(44,0,-1)/4000,.0001,.00004],.412),
                     ('critical',np.linspace(1/3,.60,65),-.3676+3.62777j)]:
        guess=None; prior=None
        ds=0
        for q in Q:
            new,x,grid=mode(q,s+ds,N,guess if prior is None else 2*guess-prior)
            ds,s=new-s,new
            prior,guess=guess,grid[0][2]
            k,l,c,m,p=x[:5*(N+1)].reshape(5,-1)[:,-1]
            yield name,q,s.real,s.imag,abs(k+q*c-np.sqrt(q)*p),abs(k+q*c+np.sqrt(q)*p)
if __name__=='__main__':
    import sys
    for a in scan(int(sys.argv[1]) if len(sys.argv)>1 else 44):print(*a,flush=True)
