import numpy as np
def lev(c,N=110):
    l=np.arange(2,N+4,dtype=float);b=4/(l*(l+1));a=np.zeros(N+2);a[1:]=((l[1:]**2-4)/(l[1:]*np.sqrt(4*l[1:]**2-1)))
    X=np.diag(b)+np.diag(a[1:],1)+np.diag(a[1:],-1);Q=np.diag(l*(l+1)+c*c-4*c)-4*c*X-c*c*(X@X);Q=Q[:N,:N];w,v=np.linalg.eigh(Q);S=(v*np.sqrt((2*l[:N]+1)/2)[:,None]).sum(0);return w,S*S
