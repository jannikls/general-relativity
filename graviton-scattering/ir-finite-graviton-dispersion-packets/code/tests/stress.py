"""Independent analytic spot tests."""
from independent import Q,m,h,jacobi,comb
import sympy as sp
from mpmath import mp
mp.dps=85
# Compare polar Fourier integrals via angular quadrature (complex harmonics)
# with a radial Bessel series using beta-function coefficients.
a=mp.mpf('0.5')
e=mp.mpf(1)/16
beta=mp.mpf(7)
phi0=mp.mpf('0.23')
for order in [-4,0,1,2,4,8]:
    n=abs(order)
    def angular(p):
        return sum(mp.exp(mp.j*(beta*p*mp.cos(phi-phi0)-order*phi))
                   for phi in angles)/len(angles)
    # Gauss-Legendre on each smooth interval, Fourier trapezoid on azimuth.
    angles=[2*mp.pi*i/104 for i in range(104)]
    nodes,weights=mp.gauss_quadrature(58,'legendre')
    integral=mp.mpc(0)
    for l,r in [(0,a*e)]+[(a*e*2**i,a*e*2**(i+1)) for i in range(4)]:
        for x,w in zip(nodes,weights):
            p=l+(r-l)*(x+1)/2
            v=(1-p/a)**4 - max(0,1-p/(a*e))**4
            integral+=w*(r-l)/2*v*angular(p)/p
    series=mp.log(1/e) if n==0 else mp.mpf(0)
    for i in range(int(n==0),90):
        v=2*i+n
        series+=(-1)**i*(beta*a/2)**v*(1-e**v)*mp.beta(v,5)/mp.factorial(i)/mp.factorial(i+n)
    if order<0:series*=(-1)**n
    if n==0:assert abs(series-mp.log(1/e))<=beta**2/4*a*a/30*(1-e*e)
    delta=abs(integral-mp.j**order*mp.exp(-mp.j*order*phi0)*series)
    assert delta<mp.mpf('1e-68')
    print('angular order',order,'absolute disagreement',mp.nstr(delta,5))
# Expand Euler-angle d^J_HH via sums of powers of sin and cos.
count=0
for H in (0,4):
    for J in range(H,65,1 if H else 2):
        N=J*(J+1)-H*(H+1)
        cs=jacobi(J,H)
        assert cs[0]==1 and (cs+[0])[1]==-N
        # Compare unreduced rotation formula at rational z, also check trace sums.
        for z in [Q(1,2**18),Q(1,20),Q(1,4)]:
            d=sum((-1)**i*comb(J+H,i)*comb(J-H,i)*z**i*(1-z)**(J-i) for i in range(J-H+1))
            assert d==(1-z)**H*sum(v*z**i for i,v in enumerate(cs))
            assert 0<=1-d<=(N+H)*z
            count+=1
        ell=J*(J+1)
        # From Q'' and B4, B5, B6 derive the null from eliminating two contacts.
        # B4[z²] = g6+g6', B5[z] = g6-g6', B6[0]/2 = g6.
        b4zz=2*(cs+[0,0])[2]-N+1
        b5z=(1 if H==0 else -1)*(1-N)
        assert 2*(b4zz+b5z-2)==(ell*(ell-6) if H==0 else ell*ell-50*ell+596)
        for width in [h,h/16]:
            for lam in (0,1):
                act=sum(c*(m(i,width)-lam*m(i+1,width)/2) for i,c in enumerate(cs))
                assert act>0
print('rotation and Casimir checks',count,'null identities at every tested spin passed')
for H in (0,4):
    for width in (h,h/16):
        for lam in (0,1):
            partial=sum((2*j+1)*sum(c*(m(i,width)-lam*m(i+1,width)/2)
                        for i,c in enumerate(jacobi(j,H))) for j in range(H,65,1 if H else 2))
            limit=Q(1,2 if H else 4)
            assert 0<partial<limit
            print('trace H h lambda',H,width,lam,'J<=64 fraction',float(partial/limit))
# Strip analytic light terms from each MHV series along a generic ray.
z,t,s,Z=sp.symbols('z t s Z',nonzero=True)
u=-s-t
F=1/(s*t*u*z**3)+2*Z
for j in range(3):
    left=F*(1-s*u*z*z/(1+t*z))**j-1/(s*t*u*z**3)+j/(t*z)
    if j==2:left+=1/(1+t*z)-s*u*z/t
    poly=sp.series(left,z,0,1).removeO()
    assert sp.cancel(poly-2*Z-[0,1,3][j])==0
    print('regular string constant',j,sp.cancel(poly))
print('PASS stress checks. Angular quadrature is diagnostic only.')
