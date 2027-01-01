if not __debug__: raise SystemExit("Disable optimized Python before verification")
import sys,numpy as np
def tailw(xi,W1,lo=.42,P=(5,7,9,11),L=(5,7)):
    X=xi[-1]/(1-0) ; W=W1.copy(); X=XE(xi,W1); k=np.nonzero(xi>lo*X)[0]; z=xi[k]/X; B=np.array([z**-float(p) for p in P]+[z**-float(p)*np.log(z) for p in L]).T; I=np.array([X/(p-1) for p in P]+[X/(p-1)**2 for p in L]); w=z**3; W[k]+=I@np.linalg.pinv(B*w[:,None],rcond=1e-13)*w; return W
def XE(xi,W1): return W1.sum()      # panels start at 0 so the weights sum to the end point
def null(S): M=np.array([S**0,S,S*S]); return np.linalg.svd(M/np.abs(M).max(1,keepdims=True))[2][3:]
def rows(d,t=True): return np.einsum('lnm,n->lm',d['F'],tailw(d['xi'],d['W1']) if t else d['W1'])/np.pi
if __name__=='__main__':
    a,b=np.load(sys.argv[1]),np.load(sys.argv[2]); C=null(a['MU']**2)
    for t in (True,): D=np.abs((rows(a,t)-rows(b,t))@C.T).max(1); print(sys.argv[1:],'xi',' '.join('%.0e'%q for q in D[::2]),'| band',' '.join('%.0e'%q for q in np.abs((a['T2']-b['T2'])@C.T).max(1)[::4]))
