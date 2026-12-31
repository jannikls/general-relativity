"""Independent TOV in log enthalpy, first mass peak and radial Rayleigh-Ritz spectrum."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import roots_legendre
from scipy.optimize import minimize_scalar
from scipy.linalg import eigvalsh
from numpy.polynomial.chebyshev import chebvander,chebder,chebval
from check import interval

class Background:
    def __init__(self,n,p):
        # q=1-sqrt(h/h_c), h = integral dP/(epsilon+P).
        self.n=n
        self.sig=p
        self.l=np.log1p(p)
        self.hc=(n+1)*self.l
        self.r2prime=4*self.hc/(p+1/3)
        def rhs(q,Z):
            r2,mr=Z
            t=1-q
            s=np.expm1(self.l*t*t)
            rho=(s/p)**n
            dl=2*self.hc*t*(1-2*mr)/(mr+r2*rho*s)
            return [2*r2*dl,(r2*rho-mr)*dl]
        x=1.e-12
        a=self.r2prime*x
        sol=solve_ivp(rhs,[x,1],[a,a/3],rtol=1.3e-13,atol=2e-16,method='DOP853',dense_output=True)
        assert sol.success
        self.z=sol.sol
        self.r2,self.c=self.z(1.)
        self.R=np.sqrt(self.r2/(4*np.pi*p**n))
        self.mass=self.c*self.R
    def profile(self,q):
        r2,c=self.z(q)
        s=np.expm1(self.l*(1-q)**2)
        a=r2*(s/self.sig)**self.n
        b=s*a
        f=1-2*c
        N=(c+b)/f
        E=np.sqrt(1-2*self.c)*np.exp(-self.hc*(1-q)**2)
        return r2/self.r2,c,a,b,E,N,(1+1/self.n)*s,2*self.hc*(1-q)/N
    def ritz(self,k,m):
        x,w=roots_legendre(m)
        u,c,a,b,E,N,cs2,jac=self.profile(((x+1)/2)**2)
        red=1-2*c
        # trial zeta = r³ T_j(2 (r/R)²-1)
        T=chebvander(2*u-1,k-1)
        L=3*T+4*u[:,None]*chebval(2*u-1,chebder(np.eye(k))).T
        fac=w*(x+1)/2*jac*np.sqrt(u)*(a+b)*E**3/np.sqrt(red)
        def gram(A,g): return (A.T*g)@A
        lhs=gram(L,fac*cs2)-gram(T,fac*(N*N+4*N-2*b/red))
        mass=gram(T,fac*u/(red*E**2))
        return eigvalsh(lhs,mass,subset_by_index=[0,1])/self.c

if __name__=='__main__':
    rows=[line.split() for line in open('certificates.txt')]
    print('K=1. Lowest two radial eigenvalues in omega^2 R^3/M. Difference = change of lowest from (12,200) to (22,400).')
    for i in range(1,6):
        n=i/2
        sig=np.geomspace(.008,2,70)
        mass=np.array([Background(n,s).mass for s in sig])
        j=np.where((mass[1:-1]>mass[2:]) & (mass[1:-1]>mass[:-2]))[0][0]+1
        peak=minimize_scalar(lambda s:-Background(n,s).mass,bounds=(sig[j-1],sig[j+1]),method='bounded',options={'xatol':2e-11})
        print('n',n,'first_peak',format(peak.x,'.11g'),'mass',format(-peak.fun,'.11g'),'cs2',peak.x*(1+1/n))
        for kind,index,s,*rest in rows:
            if int(index)!=i: continue
            p=float(sum(interval(rest[0]))/2) if kind=='match' else int(s)/100
            star=Background(n,p)
            assert abs(star.c-float(interval(rest[-5])[0]))<5e-11
            om0=star.ritz(12,200)[0]
            om,om1=star.ritz(22,400)
            eps=1e-4*p
            slope=(Background(n,p+eps).mass-Background(n,p-eps).mass)/(2*eps)
            print('%s %s %.1f sigma=%.12f cs2=%.9f C=%.10f M=%.9f dM/dsig=%+.8g eig0=%+.10g eig1=%+.8g delta=%.3g %s'%
                (kind,s,n,p,p*(1+1/n),star.c,star.mass,slope,om,om1,abs(om-om0),'UNSTABLE' if om<0 else 'positive'))
            assert om1>0 and abs(om-om0)<.01*abs(om)
            assert (om<0)==(p>peak.x)
