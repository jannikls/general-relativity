"""One-sided grid losses for spins from .80 through .86. See GRID.md."""
from fractions import Fraction as Q
from math import floor, ceil, isqrt
from tails import Interval as I, ex, log_lower, edge
def grid_first(i):return [26,26,26,44,47,49,51,52,53,54]

def losses(i):
    assert 80<=i<=86
    a=Q(i,100)**2
    D=1-a
    unit=10**14
    d0=Q(isqrt(floor(D*unit**2)),unit)
    d=I(d0,d0+Q(1,unit))
    assert d.lo**2<=D<=d.hi**2 and d.lo>Q('.51') and d.hi<Q('.601')
    pi=I('3.1415926',Q(22,7))
    S=((1-d)/(pi*D)).hi
    H,K=(2*pi*(1/d-1)).lo,(2*pi*(1/d+1)).lo
    q=Q('.45')
    W=Q('4.5')
    N=Q('10.5')
    p=Q('.18')
    assert H>Q('4.18') and (N-1)*q<W<N*q
    assert 2*(1+2*a*q*q+1/N**2)<3 and 2*(1+2*a*p*p+1/Q('3.5')**2)<3
    assert 1+a*p*p<Q('1.02')**2 and ex(2)>3
    assert grid_first(i)==[26,26,26,44,47,49,51,52,53,54]
    eps=edge(26)
    # Charge the difference of the continued currents directly.
    # This leaves only O(w) in I, adequate here.
    assert 4*pi.hi/d.lo<25 and a+(4+a)**2/a<36
    def A(r):return r*r+a
    def h(r):return r*r/A(r)**2
    for l,r in [(Q('1.62'),Q(2)),(Q(2),Q(4))]:
        dl=A(l)-2*l
        assert dl>0 and 2*l*(l*l-a)*dl>A(r)**4*eps**2
        assert (r-l)*A(r)/dl<180 and (r-l)/A(r)>Q('.08')
        assert h(l)-h(r)>Q('.05')
    ir=Q(0)
    for l,B in enumerate((41,10,4)):
        L=l*(l+1)
        assert B*(Q('.05')+Q('.08')*L-180*eps**2)>2
        nu=(1+D/3)/(1-D/3) if l==2 else 1
        W0=a*(2*l+1)
        norm=2*nu**2*(B*B/A(2)+16*A(2)/W0**2)
        J=36*pi.hi*norm*ex(4*pi.hi*nu*36*eps**2/W0,True)
        ir+=S*16*(J*eps**3/3+25*B*eps**2)/(2*H*K)
    
    beta=1/q**2+a
    assert beta<Q('5.7')
    uv=S*4*(beta+a+1/W**2)*W**3/((ex(2*H*W)-1)*(2*H-3/W))
    # On the upper arc y>0, the dispersion factor stays in the right half-plane.
    for j in range(-60,60):
        x=I(Q(j,100),Q(j+1,100))
        y2=D-x**2
        if y2.hi<0:continue
        y2=I(max(0,y2.lo),y2.hi)
        ar=2*(1+x+x**2-D)
        r2=ar**2+4*y2*(1+x)**2
        real=8*y2*(1-D+d*x+d)*(D+d*x+d-1)
        assert ar.lo>0 and beta*real.hi<r2.lo**2/2
        assert 2*(1+x.lo)*ar.lo>beta*max(0,x.hi)
    def geo(u):
        m=(u-D/u)/2
        r=1+(u+D/u)/2
        v=(r*r+a)/m
        return m,r,v,(r-1)/(2*m)-r/v
    def arc(u):
        m=geo(u)[0]
        return pi.hi*((2-D/2)**2+u**2+u**4/16+(D/u)**2+(D/u)**4/16)/m**2,pi.hi*D/(4*m*m)
    def moment(n,k,j):
        return n**j/ex(n*k)/(1-(1+1/n)**j/ex(k))
    def band(n,s,t,x,u,one=False):
        x,u=Q(x),Q(u)
        left,_,A,g=geo(x)
        _,_,B,h=geo(u*u/x)
        M=max(A,B)
        assert g>0>h and 0<=s<t<=p
        b2=1-(M*t)**2-D/(4*(left*n)**2)
        b=Q(isqrt(floor(b2*10**24)),10**12)
        length=log_lower(u/x)
        assert b*length*n>1 and b*b<=b2
        G,J=arc(u)
        k=2*b*length-G*t*t
        pref=2*M*(4+9*Q('1.02')**2/(b*b))
        if s:
            k+=(H+K)*s
            cost=4*t*t*moment(n,k,4)/((1-1/ex(2*H*s*n))*(1-1/ex(2*K*s*n)))
        else:
            cost=(n*n/ex(n*k) if one else moment(n,k,2))/(H*K)
        assert cost>0
        return S*3*pref*(t-s)*cost*ex(J/n,True)
    lo=[('1.03',20),('.91',12),('.88',9),('.82','6.4'),('.79','5.6'),('.82',5),('.85','4.8')]
    hi=[('.76','5.6'),('.88','4.6'),('1.06',4),('1.18','3.8'),('1.36','3.6'),('1.57','3.4'),('1.72','3.4'),('2.05','3.4'),('2.38','3.2')]
    low=sum(band(l+Q(1,2),0,edge(grid_first(i)[l])/(l+Q(1,2)),x,u,True)
            for l,(x,u) in enumerate(lo,3))
    high=sum(band(N,Q(j,50),Q(j+1,50),x,u) for j,(x,u) in enumerate(hi))
    _,_,m0,g0=geo(Q('.75'))
    _,_,m,g=geo(Q(3))
    assert 1/p**2+a+3/(N*p)**2<m0*m0/2
    # Tortoise length via a Riemann upper sum, using the single minimum of m.
    z=[Q('.75')+Q(9*j,4*90) for j in range(91)]
    travel=sum(max(geo(x)[2],geo(y)[2])*(y-x)/x for x,y in zip(z,z[1:]))
    f2=(3/(p*N)+2*travel)**2/m
    e2=(abs(g)*(3/(p*N)+2*travel)+2*m)**2/m
    energy=(e2/N**2+(1+a*q*q)*f2)/2
    G,J=arc(Q(3))
    mid=Q(0)
    assert ex(2*H*N*p)>Q(50,3)
    for j in range(18,45):
        s,t=Q(j,100),Q(j+1,100)
        k=min((H+K-G*y)*y for y in (s,t))
        mid+=S*3*energy*ex(J/N,True)*(t-s)*(t/Q('.47'))**2*moment(N,k,6)
    return ir,low,high,mid,uv

def verify():
    for i in range(80,87):
        costs=losses(i)
        print(i,'losses in 1e-12 F',*[ceil(x*10**12) for x in costs])
        assert all(x>0 for x in costs) and sum(costs)<Q('1e-7')
    return Q('1e-7')

if __name__=='__main__':verify()
