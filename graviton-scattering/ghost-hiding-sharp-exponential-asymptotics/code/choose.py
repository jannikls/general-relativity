"""Heuristic mesh design only. Rounded parameters are rechecked by Arb."""
import numpy as np
from scipy.optimize import minimize
for c in [2,3,5,10,20]:
 for q in [1,2,4]:
    g=q/4
    if (c*c*g)**g*(1-g)**(1-g) <= 1+1e-8:
        print(c,q,3000000,0,'unit')
        continue
    m=12*c
    j=np.arange(1,m+1,dtype=float)
    def score(p,show=False):
        h,shift=p
        if h<=0 or h>12 or shift<=-1 or shift>=1:return 1e4
        t=h/c*(j-shift)
        if c*np.sinh(t[0])<1:return 1e3+(1-c*np.sinh(t[0]))*10
        a=np.cosh(t); z=(c*np.sinh(t))**2
        B=2*np.log(1/np.tanh(t/2)).sum()
        M=np.abs(a[None,:]-a[::2,None])
        np.fill_diagonal(M[:,::2],1)
        V=(a[None,:]+a[::2,None])/M
        np.fill_diagonal(V[:,::2],1)
        r=np.log(V).sum(axis=1)+np.log(2*a[::2]**2/(a[::2]**2-1))-g*np.log(z[::2])
        loss=np.exp(r-B).sum()
        if loss>=0.5:return 10+np.log(loss)
        return -np.log((1+np.cosh(B)-np.exp(r).sum())/2)
    res=min([minimize(score,p,method='Nelder-Mead',options={'maxiter':160}) for p in ([1.65,0],[2.5,0.2],[3,0.6],[5,0.7],[8,0.85])],key=lambda r:r.fun)
    h,r=res.x
    print(c,q,round(h*1000000),round(r*1000000),np.exp(-res.fun),c*np.sinh(h/c*(1-r)))
