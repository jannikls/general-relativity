from blind_gmg import *
from scipy.linalg import eigvals
def pencil(n,c,ell):
    par=params(n,c)
    A,P,T=[matrix(par,s,ell) for s in (0,1,-1)]
    B=(P-T)/2
    C=(P+T)/2-A
    # only three columns of blocks need s times field (K,f,g)
    ix=np.nonzero(np.any(np.abs(C)>1e-10,axis=0))[0]
    I=np.eye(len(A))[ix]
    z=np.zeros((len(ix),len(ix)))
    return np.block([[A,np.zeros_like(I.T)],[np.zeros_like(I),np.eye(len(ix))]]),np.block([[-B,-C[:,ix]],[I,z]])
def scan(n,c,l):
    A,B=pencil(n,c,l)
    e=eigvals(A,B)
    roots=e[(e.real>=-.5)&(e.real<=3)&(e.imag>=0)&(e.imag<=10)]
    return roots[roots.imag.argsort()]
if __name__=='__main__':
    import sys
    for l in map(int,sys.argv[1:]):
        for n in [32,40,48,56,64,80]:
            print('ell',l,n,scan(n,9,l),flush=True)
