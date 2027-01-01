"""Exact spherical asymptotic expansion through R^-5 in all metric components.
Arithmetic in Q[y][v]/(v^6) with v=1/R and y=cos(Theta)."""
if not __debug__:
    raise SystemExit("Certification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
from flint import fmpq_poly as P, fmpq as Q
N=6
class Jet:
    def __init__(self,a):
        self.c=(a+[P()]*N)[:N] if isinstance(a,list) else [P([a])]+[P()]*(N-1)
    def __add__(self,b):
        return Jet([a+c for a,c in zip(self.c,jet(b).c)])
    __radd__=__add__
    def __neg__(self): return Jet([-a for a in self.c])
    def __sub__(self,b): return self+-jet(b)
    def __rsub__(self,b): return jet(b)+-self
    def __mul__(self,b):
        z=jet(b).c
        return Jet([sum(self.c[i]*z[k-i] for i in range(k+1)) for k in range(N)])
    __rmul__=__mul__
    def __pow__(self,p):
        v=Jet(1)
        for _ in range(p): v=v*self
        return v
    def __truediv__(self,b):
        z=jet(b)
        assert z.c[0]==1
        return self*sum((1-z)**i for i in range(N))
    def __rtruediv__(self,b): return jet(b)/self
    def sqrt(self):
        assert self.c[0]==1
        k=Q(1)
        r=Jet(1)
        for i in range(1,N):
            k*=Q(3-2*i,2*i)
            r+=k*(self-1)**i
        assert (r*r-self).c==Jet(0).c
        return r
    def D(self): return Jet([i*a for i,a in enumerate(self.c)])  # v d/dv
    def Y(self): return Jet([a.derivative() for a in self.c])
    def divide_sine_sq(self):
        s=P([1,0,-1])
        out=[]
        for a in self.c:
            assert a%s == 0
            out.append(a//s)
        return Jet(out)
def jet(a): return a if isinstance(a,Jet) else Jet(a)
y=Jet([P([0,1])])
v=Jet([P(),P([1])])
for delta in [Q(0),-Q(16,5)]:
    print('origin z =',delta)
    Y=y+v*delta
    T=1+2*y*v*delta+(delta**2+4)*v**2
    lam=((T+(T*T-16*v*v*Y**2).sqrt())*Q(1,2)).sqrt()
    c=Y/lam
    h=lam**2-4*v**2
    sine=1-y*y
    assert (h*(1-c*c)-sine).c==Jet(0).c
    x=lam-v
    t=1-c
    Delta=x*(x+2*v)
    F=Delta+4*v*v*t*(2-t)
    A=F+10*v*(x+4*v*(2-t))
    V=A+20*v*v*(2-t)
    Z=13*F+210*v*x-600*v*v*t+2160*v*v
    E=A*Z-12*V*V
    H=E.sqrt()/F
    L=lam-lam.D()
    W=F/Delta
    d=c.D().divide_sine_sq()*h
    rows={'tt':-1/H,'tp':x*v*v/(h*E.sqrt()), # g_tphi / (-2 J R sin^2 Theta)
          'rr':H*(W*L*L+F*c.D()*d),
          'rt':H*(W*L*lam.Y()-F*d*c.Y()),
          'ttheta':H*(sine*W*lam.Y()**2+F*h*c.Y()**2),
          'pp':H*Delta/h-4*3900*v**4*x**2*sine/(H*F**2*h**2)}
    for k,j in rows.items():
        print(k,'degrees',*[a.degree() for a in j.c])
        for i,a in enumerate(j.c[1:],1):
            assert a.degree() <= i-1-int(k in ('tp','rt')), (i,k,a)
    # P_l leading coefficient binomial(2l,l)/2^l and P_l'/l leading coefficient coincide.
    from math import comb
    masses=[rows['tt'].c[l+1][l]*Q(2**l,2*comb(2*l,l)) for l in range(5)]
    currents=[rows['tp'].c[l+1][l-1]*Q(2**l,comb(2*l,l)) for l in range(1,5)]
    print('M_0..M_4',masses,'S_1..S_4 / J',currents)
    print('tt',rows['tt'].c)
    print('tp',rows['tp'].c)
    if delta:
        assert masses==[25,0,-156,-Q(4992,5),-Q(135408,25)]
        assert currents[:3]==[1,Q(32,5),Q(868,25)]
        print('kappa',-masses[2]*25/3900,'S3/Kerr',currents[2]*(-Q(625,3900)))
print('PASS spherical degree tests and moments')
