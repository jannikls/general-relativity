"""Generate independent frame 2-jets in (turn radius, signed root parameter, theta, azimuth).
Only the proposed fields and Lagrangians enter here. No vacuum equations are used.
"""
from functools import lru_cache
from flint import arb as A, arb_series as S, acb, acb_series, ctx
ctx.prec, ctx.threads, ctx.cap = 448, 1, 4

def require(test, msg):
    if not test:
        raise ArithmeticError(msg)

def nearzero(t, tol="1e-68"):
    require(t.contains(0) and abs(t)<A(tol), f'nonzero or wide enclosure {t}')

def num(x, n=10):
    return A(x).mid().str(n, radius=False)

def action(name,t):
    # For all four cases, derivative data are obtained by formal differentiation.
    if name=='Q': return t-t*t/2000
    if name=='A': return 2*t+t*t/3-5*t*t*t/7
    if name=='B': return -3*t+t*t/5+t*t*t/11
    if name=='E': return t.exp()-1
    raise KeyError(name)

def fprime(name,t):
    # Differentiate at the centre, then compose. Allow one extra term.
    series=isinstance(t,S)
    x=t[0] if series else t
    with ctx.workprec(448):
        old=ctx.cap
        try:
            ctx.cap=old+1
            jet=action(name,S([x,1])).derivative()
        finally:
            ctx.cap=old
    if not series: return jet[0]
    h=S([0]+[t[i] for i in range(1,t.prec)],prec=t.prec)
    return sum((jet[i]*h**i for i in range(1,t.prec)),S([jet[0]]))

def profiles(name,p):
    phi=fprime(name,-p)
    U=-p*phi-action(name,-p)
    M=(fprime(name,A(0))/phi)**2
    d=(p-U/phi)/12
    return phi,U,M,d

def H(name,p,R):
    phi,U,M,d=profiles(name,p)
    return 2*M-p*R**3/6+d*d*R**5

def turn(name,R):
    # Refine an approximate root, then certify it locally by signs and monotonicity.
    t=12/R**3
    for _ in range(16):
        h=H(name,S([t,1]),R)
        t=(t-h[0]/h[1]).mid()
    eps=t*A('1e-123')
    lo,hi=t-eps,t+eps
    require(H(name,lo,R)>0 and H(name,hi,R)<0,'turn not bracketed')
    p0=lo.union(hi)
    slope=H(name,S([p0,1]),R)[1]
    require(slope<0,'turn not simple')
    # Solve implicit Taylor equations by a triangular recurrence.
    p=S([p0]); Rj=S([R,1])
    for n in (1,2,3):
        p[n]=-H(name,p,Rj)[n]/slope
    for n in range(4): nearzero(H(name,p,Rj)[n])
    require(p[1]<0,'wrong orientation')
    return p

def wparts(v,k,m,n):
    x=(1-v)**2
    a=1+x+x*x
    b=a+x**3+x**4
    return k*(1-v)**12,(2-v)*(m*a-n*b)

def integral(k,m,n,end):
    """Integral of w_u/u from 0 to end, including two R derivatives."""
    if end.is_zero(): return S([0])
    def cs(j): return acb_series([j[i] for i in range(3)],prec=3)
    K,M,N=map(cs,(k,m,n))
    def component(u, analytic):
        v=u*u
        x=(1-v)**2
        a=1+x+x*x
        b=a+x**3+x**4
        D=(M*a-N*b)*(2-v)
        if not (D[0].real>0): return acb('nan')
        dx=2*(v-1)
        da=dx*(1+2*x)
        db=da+dx*x**2*(3+4*x)
        Dv=(M*da-N*db)*(2-v)-(M*a-N*b)
        if (D*D*D.sqrt())[0].contains(0): return acb("nan")
        out=K*(1-v)**11*(-24*D-3*(1-v)*Dv)/(D*D*D.sqrt())
        return out[i]
    coeff=[]
    for i in range(3):
        val=acb.integral(component,0,end,rel_tol=A("1e-103"),abs_tol=A("1e-103"))
        require(val.imag.contains(0) and val.real.rad()<A('1e-90')*(1+abs(val.real)),f'integral {val}')
        coeff.append(val.real)
    return S(coeff,prec=3)

class Leaf:
    def __init__(self,name,radius):
        self.name=name
        self.R=A(radius)
        R=S([self.R,1])
        self.p=p=turn(name,self.R)
        self.phi,self.U,self.M,self.d=profiles(name,p)
        # Directly differentiate d*phi vs the profile label.
        Y=(self.d*self.phi).derivative()/p.derivative()/self.phi
        self.m=p*R**3/6
        self.n=self.d**2*R**5
        self.k=4*self.d*Y*R**6*R.sqrt()
        self.b=1/(1000*p*(4/p).log()**2)
        self.intcache={}
        self.E=self.b+self.I(A(1))
        require(self.E[0]*p[0] < -self.R.sqrt()/8,'finite part sign')
        require(self.n[0]/(2*self.M[0])<A('1.1'),'inaccessible radial root')
        self.residue()
    def residue(self):
        R=S([self.R,1])
        c=-self.d*R**3
        W,D=wparts(S([0]),self.k,self.m,self.n)
        w=W/(D*D.sqrt())
        res=c/(R*D).sqrt()-(1+c/R)*self.p.derivative()*w
        for i in range(3): nearzero(res[i])
    def I(self,z):
        key=abs(z).repr()
        if key not in self.intcache:
            self.intcache[key]=integral(self.k,self.m,self.n,abs(z))
        return -self.intcache[key] if z<0 else self.intcache[key]
    def null(self):
        x=(12*self.M[0]/(self.p[0]*self.R**3)).root(3)
        return (1-x.sqrt()).sqrt()
    def frame(self,z0,a,b,wrong=False):
        # Directional series R=R0+a*h, z=z0+b*h.
        h=S([0,1])
        R=self.R+a*h
        z=z0+b*h
        def pull(j): return j(a*h) if a else S([j[0]])
        P=pull(self.p.derivative())
        d,k,m,n=map(pull,(self.d,self.k,self.m,self.n))
        def data(v):
            W,D=wparts(v,k,m,n)
            return W/(D*D.sqrt()),D
        v=z*z
        x=(1-v)**2
        r=R*x
        rz=-4*R*(1-v)*z
        c=-d*r**3
        f=1+c/r
        w,D=data(v)
        L=(r*D).sqrt()
        # B=-w(z^2)/z + E + integral_0^z w'(u)/u du.
        # Expand the variable endpoint by FTC, holding R fixed for that derivative.
        vg=S([z0*z0,1])
        wg,Dg=wparts(vg,self.k[0],self.m[0],self.n[0])
        wg=wg/(Dg*Dg.sqrt())
        u=z0**2
        xx=(1-u)**2
        dx=2*(u-1)
        aa=1+xx+xx**2
        bb=aa+xx**3+xx**4
        D0=(m*aa-n*bb)*(2-u)
        da=dx*(1+2*xx)
        db=da+dx*xx**2*(3+4*xx)
        Dv=(m*da-n*db)*(2-u)-(m*aa-n*bb)
        G=k*(1-u)**11*(-24*D0-3*(1-u)*Dv)/(D0**2*D0.sqrt())
        nearzero(G[0]-2*wg[1])
        reg=pull((-self.E if wrong else self.E)+self.I(z0))+b*h*G+4*wg[2]*z0*(b*h)**2
        numerator=c*x/L-f*P*w
        if z0.is_zero():
            # The numerator at v=0 vanishes identically in R (checked to order 2).
            # Its first v-derivative suffices because v=z^2.
            c0=-d*R**3
            f0=1+c0/R
            odd=z*(c0/(R*D0).sqrt()*(-7-Dv/(2*D0))
                   -P*(-4*c0/R*w+f0*G/2))
        else:
            odd=numerator/z
        e0R=f*P*reg+odd
        e0z=-4*R*(1-v)*c/L
        e1R=x+L/r*P*(z*reg-w)
        return e0R,e0z,e1R,rz,r

def front(name,s,radius):
    """The actual switched chart on a finite cylinder. Integrate along ρ=r u²."""
    if s<=0:
        def frozen(a,b):
            r=S([radius,b])
            return S([1]),S([0]),-(2/r).sqrt(),S([1]),r
        return frozen
    p=4*(-1/(1000*S([s,1]))).exp()
    phi,U,M,d=profiles(name,p)
    pp=p.derivative()
    # Form P'(s)*dY directly, retaining both R and s derivatives under the integral.
    k=d*(d*phi).derivative()/phi
    cache={}
    def radial(a,b):
        if (a,b) in cache: return cache[a,b]
        def pull(j): return j if a else S([j[0]])
        pr,dr,Mr,kr=map(pull,(p,d,M,k))
        r=S([radius,b])
        def cs(j): return acb_series([j[i] for i in range(3)],prec=3)
        fct,rr,mm,nn=map(cs,(2*kr*r**6*r.sqrt(),pr*r**3/6,2*Mr,dr**2*r**5))
        def component(u,analytic):
            h=mm-rr*u**6+nn*u**10
            if not (h[0].real>0): return acb('nan')
            den=h*h.sqrt()
            if den[0].contains(0): return acb('nan')
            return (fct*u**12/den)[i]
        coeff=[]
        for i in range(3):
            val=acb.integral(component,0,1,rel_tol=A("1e-105"),abs_tol=A("1e-105"))
            require(val.imag.contains(0) and val.real.rad()<A('1e-89'),'front quadrature')
            coeff.append(val.real)
        lapse=1+S(coeff,prec=3)
        c=-dr*r**3
        J=-(r*H(name,pr,r)).sqrt()
        cache[a,b]=((1+c/r)*lapse,c/J,J/r*lapse,S([1]),r)
        return cache[a,b]
    return radial
