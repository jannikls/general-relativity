"""Non-interval cross-check. Pole matching and complex radial shooting.
Takes no angular, radial or numerical files from the packages as inputs."""
import mpmath as mp
import sympy as sy
import reconstruct as syflux
from itertools import count
Bfunc=sy.lambdify(syflux.gens,(syflux.X,syflux.Y,syflux.Z,syflux.T),'mpmath')
def run(digits,N,height):
    mp.mp.dps=digits
    m=2
    a,Q=map(mp.mpf,('0.9','0.4'))
    q=Q**2
    D=1-q
    s=mp.sqrt(D-a*a)
    rp=1+s
    w=mp.mpf('.95')*a*m/(rp**2+a*a)
    t=2*q*w/D
    b=t/Q
    C=3/(2*Q)
    A=a*(w+t)
    B=a*b
    # h f_t = R(t) f, h=t(2-t), t=1-sigma*cos(theta).
    # Starting powers +1 at north, -1 at south, m=2.
    def pole(L,sigma):
        v=sigma
        u=C-L+B*sigma
        y=C+L+B*sigma
        f,g=(1,-y/8) if sigma==1 else (0,1)
        p0=q0=q1=0
        P,T=f,g
        for n in range(1,4*digits):
            j=n+v
            first=(j-1)*f-sigma*(A*(2*f-p0)+u*(2*g-q0)-sigma*B*(2*q0-q1))
            second=(j+3)*g+B*f+sigma*A*(2*g-q0)
            p0,q1,q0=f,q0,g
            f=first/(2*j-sigma*m)
            g=(second-sigma*y*f)/(2*j+4+sigma*m)
            P+=f
            T+=g
        return P,T
    def seam(L):
        p,q1=pole(L,1)
        r,h=pole(L,-1)
        return p*h-r*q1
    L=mp.findroot(seam,(mp.mpf('3.4'),mp.mpf('3.7')),tol=mp.power(10,8-digits))
    print("precision",digits,"order",N,"height",height,"angular",mp.nstr(L,digits-5),"seam",mp.nstr(seam(L),6),flush=True)
    # Integrate directly in (w,w#), no WKB normalization. The endpoint
    # in the upper half plane selects a direction, not a unit amplitude.
    def coeff(r):
        x=r-1
        d=x*x-s*s
        v=w*(r*r+a*a)-a*m
        u=b*(r-q)
        return d,2*x,u+1j*(C-L),u+1j*(C+L),-4*x+2j*(v+t*d),-4+4j*(r*w+t*x),2j*(t+w)
    def step(r,h,Y,initial=False):
        d,e,f,g,k,j,i=coeff(r)
        p,q1=Y
        if initial: q1=-g*p/k
        P,T=p,q1
        p0=q0=q2=0
        for n in range(1,N+1):
            z=h*(f*q1+b*h*q0)/n
            if initial:
                z1=(g*z+h*(b*p+(j-n+1)*q1+i*h*q0))/(n*e-k)
            else:
                z1=h*(g*p+(k-e*(n-1))*q1+h*(b*p0+(j-n+2)*q0+i*h*q2))/(n*d)
            P+=z
            T+=z1
            p0,p=p,z
            q2,q0,q1=q0,q1,z1
        return (P,T)
    r=rp+s/3
    H=step(rp,r-rp,(1,0),True)
    while r<3:
        h=min(3-r,(r-rp)/4)
        H=step(r,h,H)
        r+=h
    r=mp.mpc(3,height)
    O=(1,0)
    while r.imag>0:
        h=-1j*min(r.imag,abs(r-rp)/4,mp.mpf(4))
        O=step(r,h,O)
        r+=h
        O=tuple(y/max(map(abs,O)) for y in O)
    d,_,_,_,_,_,_=coeff(3)
    v=w*(9+a*a)-a*m
    X,Y,Z,T=Bfunc(2,d,v,t,b*(3-q),1/(2*Q),L)
    def flux(y):
        f,g=y[0],d*y[1]
        return X*abs(f)**2+T*abs(g)**2+2*mp.re((Y+1j*Z)*f*mp.conj(g))
    FH,FO=flux(H),flux(O)
    vp=w*(rp**2+a*a)-a*m
    defect=abs(FH+8*vp*(vp**2+s*s))
    gram=(Y**2+Z**2-X*T)*d*d*abs(H[0]*O[1]-H[1]*O[0])**2
    gain=FH*FO/gram
    print('horizon mismatch',mp.nstr(defect,8),'gain',mp.nstr(gain,digits-8),flush=True)
    return L,gain
first=run(95,170,125)
second=run(132,238,180)
goal=mp.mpf('0.3160553225663965834302212599062760618894627983916097068')
print('drifts',*[mp.nstr(abs(x-y),6) for x,y in zip(first,second)])
print('distance to printed center',mp.nstr(abs(second[1]-goal),9))
if max(abs(x-y) for x,y in zip(first,second))>mp.mpf('1e-70') or abs(second[1]-goal)>mp.mpf('2.30e-56'):
    raise ArithmeticError('cross-check disagrees')
print('PASS independent convergence check, non-interval')
