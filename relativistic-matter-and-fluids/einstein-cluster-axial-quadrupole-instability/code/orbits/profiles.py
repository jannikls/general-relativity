"""Reconstruct the signed invariant curl of the five positive eigenvectors."""
import settings, warm
import numpy as np
from numpy.polynomial import legendre as leg
from scipy.linalg import eigh
from scipy.optimize import brentq
star=warm.Star(.01,h=.00125)
m=warm.Response(star,nb=140,dR=.01,ns=6,J=5,nxi=64)
r=np.linspace(2.6,5.1,1001)
x=(2*r-m.r1-m.r2)/(m.r2-m.r1)
columns=[r]
for i,(a,b) in enumerate([(2.75,3.2),(2.2,2.75),(1.6,2.2),(1,1.6),(.4,1)]):
    z=brentq(lambda z:eigh(m.pencil(z),eigvals_only=True)[-1-i],a/1000,b/1000,xtol=2e-14)
    K=m.pencil(z)
    e,v=eigh(K)
    coeff=v[:,-1-i]
    residual=np.linalg.norm(np.einsum('ij,j->i',K,coeff))/np.linalg.norm(K)
    assert residual<1e-10
    curl=star.kk(r)*leg.legval(x,leg.legder(coeff[:m.nb]))*2/(m.r2-m.r1)-z*leg.legval(x,coeff[m.nb:])
    imax=np.argmax(abs(curl))
    columns.append(curl/curl[imax])
    print(i+1,z,residual,r[imax])
np.savetxt('profiles.csv',np.array(columns).T,header='r,curl1,curl2,curl3,curl4,curl5',delimiter=',')
