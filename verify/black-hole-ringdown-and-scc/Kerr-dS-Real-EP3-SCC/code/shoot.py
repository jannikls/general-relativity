"""Non-rigorous independent raw BL shooting, no determinant/gauge routines imported."""
if not __debug__: raise RuntimeError("no optimization")
import numpy as np
from numpy.polynomial import Polynomial as Poly
from scipy.integrate import solve_ivp
from scipy.optimize import newton
def shoot(x,c,f,b,s,L,m=0,par=0):
    # reconstruct from Vieta independently
    roots=[1.,x,c,-1-x-c]
    U=Poly.fromroots(roots)
    h=2/(np.sqrt(U.coef[2]**2-4*f*U.coef[0])-U.coef[2])
    a=np.sqrt(-h*f*U.coef[0])
    D=-h*U
    kc=-D.deriv()(c)/(2*(c*c+a*a))
    w=-1j*s*kc
    def side(o,d,target,angular):
        y=Poly([o,d])
        if angular:
            A=(1-y*y)*(1+h*a*a*y*y)
            K=1j*(a*w*(1-y*y)-m*(1+h*a*a))
            V=L-b*h*a*a*y*y
        else:
            A=-h
            for r in roots:A=A*(y-r)
            K=w*(y*y+a*a)-a*m*(1+h*a*a)
            V=-L-b*h*y*y
        A.coef[0]=0
        p=abs(m)/2 if angular else -1j*K(0)/A.deriv()(0)
        E=(A*A).coef
        G=(A*A.deriv()).coef
        H=(K*K+A*V).coef
        def term(j,k):
            return j*(j-1)*E[k+2]+j*G[k+1]+H[k]
        coef=[1.+0j]
        for n in range(1,43):
            coef.append(-sum(term(p+n-k,k)*coef[n-k] for k in range(1,min(6,n)+1))/term(p+n,0))
        start=.14*(1 if angular else min(1-x,c-1) if o==1 else c-1)
        v=Poly(coef)
        init=[v(start),v.deriv()(start)+p*v(start)/start]
        def fun(z,Y):
            return (Y[1],-(A.deriv()(z)*Y[1]+(V(z)+K(z)**2/A(z))*Y[0])/A(z))
        out=solve_ivp(fun,(start,target),init,method='DOP853',rtol=4e-14,atol=2e-15)
        assert out.success
        return out.y[:,-1]*[1,d]
    ang=side(1,-1,1,True)
    R=side(1,1,(c-1)/2,False)
    S=side(c,-1,(c-1)/2,False)
    return ang[0 if par else 1]/np.linalg.norm(ang),(R[0]*S[1]-R[1]*S[0])/(np.linalg.norm(R)*np.linalg.norm(S))
if __name__=='__main__':
    for x,f,b,s,L in [(.692133992719436,1.,.454134488521452,.831497117577553,.006069950547224264),(.7378529151949307,.5,.5147472665576145,.781932325520991,.003903473891620074)]:
        print('f, angular and radial normalized residual',f,*shoot(x,2.,f,b,s,L))
        assert max(map(abs,shoot(x,2.,f,b,s,L)))<2e-10
        def reduced(ds):
            def ev(l):return np.array(shoot(x,2.,f,b,s+ds,l)).real
            l=newton(lambda l:ev(l)[0],L,tol=2e-13)
            return ev(l)[1]
        for h in (.002,.001):
            t=np.arange(-4,5)
            coeff=np.polynomial.polynomial.polyfit(t,[reduced(h*i) for i in t],8)[:4]/h**np.arange(4)
            print('step',h,'Taylor coefficients',coeff)
            assert np.all(abs(coeff[:3])<[1e-10,1e-7,1e-4]) and abs(coeff[3])>1
    import csv
    for filename in ['modes.csv','tracks.csv']:
      for row in csv.DictReader(open(filename)):
        m,l=int(row['m']),int(row['ell_seed'])
        def pair(key):return complex(float(row['Re_'+key]),float(row['Im_'+key]))
        errs=shoot(float(row['x']),float(row['c']),1.,float(row['b']),pair('s'),pair('L'),m,(l-abs(m))%2)
        print(row.get('case',filename),row['label'],l,m,*map(abs,errs))
        assert max(map(abs,errs))<1e-7
